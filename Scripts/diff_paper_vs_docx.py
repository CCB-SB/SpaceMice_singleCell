#!/usr/bin/env python3
"""Mark, in red, what changed in the generated manuscript relative to the
version submitted as Word.

    python3 -I Scripts/diff_paper_vs_docx.py \
        manuscript_final_with_endnote_Revision-1.docx \
        PaperDraft/paper.md \
        PaperDraft/paper_changes_vs_Revision-1.html

The output is a standalone HTML rendering of `paper.md` in which new or
reworded text is red; the wording it replaced is kept as struck-through grey
text, hidden behind a checkbox so the manuscript stays readable. Open it in a
browser, or select-all and paste into Word if a .docx markup is needed.

Why not edit the manuscript in place: `paper.md` is a pipeline output and
`paper.qmd` is its source, so colour markup in either would be overwritten by
the next render or would travel into every future build.

How the comparison works. Paragraphs are aligned to each other first
(Needleman-Wunsch over a bag-of-words similarity), then the words inside each
aligned pair are diffed. The alignment step is what makes the result readable:
whole sections were added, dropped and rewritten between the two versions, and
a flat word diff over the full text smears those into noise. The alignment is
monotonic, so text that *moved* between sections is reported as a deletion in
its old place and an addition in its new one rather than as a match.

Only the running text is compared. The author list and affiliations are skipped
(paper.md carries none), as is everything from the bibliography onwards, and on
the markdown side the generated "Where the numbers come from" appendix.

No third-party packages: a .docx is a zip of XML, and the manuscript uses no
Word tables, so stdlib zipfile/ElementTree is enough.
"""
import difflib
import html
import re
import sys
import unicodedata
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

DOCX_START = "Title"
DOCX_STOP = "Bibliography"
DOCX_SKIP_FROM = "Authors"
DOCX_SKIP_TO = "Abstract"
MD_STOP = "\n# Figure legends"

ALIGN_THRESHOLD = 0.35

TYPOGRAPHIC = {
    "‘": "'", "’": "'", "“": '"', "”": '"',
    "–": "-", "—": "-", "−": "-",
    " ": " ", " ": " ", " ": " ",
    "×": "x",
}

def normalise(text):
    """Fold typographic variants, so a changed dash style is not read as an edit."""
    for raw, plain in TYPOGRAPHIC.items():
        text = text.replace(raw, plain)
    text = unicodedata.normalize("NFKC", text)
    return re.sub(r"\s+", " ", text).strip()

MD_MARKERS = re.compile(r"(\*\*|\*|`|_)")

def word_key(word):
    """Comparison key for one word: markdown markers and edge punctuation off."""
    return MD_MARKERS.sub("", normalise(word)).strip(".,;:()[]")

def split_words(text):
    """Split into (word, trailing-whitespace) pairs, keeping the original text."""
    return re.findall(r"(\S+)(\s*)", text)

def docx_paragraphs(path):
    """Paragraph texts of a .docx, insertions accepted and deletions dropped."""
    root = ET.fromstring(zipfile.ZipFile(path).read("word/document.xml"))
    body = root.find(f"{W}body")
    paragraphs = []
    for p in body.iter(f"{W}p"):
        parts = []
        for node in p.iter():
            if node.tag == f"{W}t":
                parts.append(node.text or "")
            elif node.tag == f"{W}tab":
                parts.append("\t")
            elif node.tag == f"{W}br":
                parts.append(" ")
        text = "".join(parts).strip()
        if text:
            paragraphs.append(text)
    return paragraphs

def trim_docx(paragraphs):
    def find(value, default):
        return next((k for k, p in enumerate(paragraphs) if p == value), default)

    paragraphs = paragraphs[find(DOCX_START, 0):find(DOCX_STOP, len(paragraphs))]
    a, b = find(DOCX_SKIP_FROM, -1), find(DOCX_SKIP_TO, -1)
    if 0 <= a < b:
        paragraphs = paragraphs[:a] + paragraphs[b:]
    return paragraphs

def markdown_blocks(path):
    """Blank-line-separated blocks of the manuscript, tagged by kind."""
    raw = open(path).read()
    cut = raw.find(MD_STOP)
    if cut > 0:
        raw = raw[:cut]
    blocks = []
    for block in raw.split("\n\n"):
        block = block.strip("\n")
        if not block.strip():
            continue
        first = block.split("\n", 1)[0]
        if first.startswith("#"):
            kind = "heading"
        elif first.lstrip().startswith("|"):
            kind = "table"
        else:
            kind = "para"
        blocks.append((kind, block))
    if blocks and blocks[0][0] == "heading":
        blocks = blocks[1:]
    return blocks

def word_bag(text):
    return Counter(k for k in (word_key(w) for w, _ in split_words(text)) if k)

def similarity(bag_a, bag_b):
    """Bag-of-words overlap. Cheap enough to score every paragraph pair."""
    if not bag_a or not bag_b:
        return 0.0
    shared = sum((bag_a & bag_b).values())
    return 2.0 * shared / (sum(bag_a.values()) + sum(bag_b.values()))

def align(old_paragraphs, new_blocks, threshold=ALIGN_THRESHOLD):
    """Needleman-Wunsch over paragraphs. Returns (old_index|None, new_index|None)."""
    bags_old = [word_bag(p) for p in old_paragraphs]
    bags_new = [word_bag(text) for _, text in new_blocks]
    n, m = len(bags_old), len(bags_new)

    score = [[0.0] * (m + 1) for _ in range(n + 1)]
    back = [[None] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        back[i][0] = "up"
    for j in range(1, m + 1):
        back[0][j] = "left"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + similarity(bags_old[i - 1], bags_new[j - 1]) - threshold
            up, left = score[i - 1][j], score[i][j - 1]
            best = max(diag, up, left)
            score[i][j] = best
            back[i][j] = "diag" if best == diag else ("up" if best == up else "left")

    pairs, i, j = [], n, m
    while i > 0 or j > 0:
        move = back[i][j]
        if move == "diag":
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif move == "up":
            pairs.append((i - 1, None))
            i -= 1
        else:
            pairs.append((None, j - 1))
            j -= 1
    pairs.reverse()
    return pairs

def md_inline(text):
    """The small subset of inline markdown this manuscript uses."""
    text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<em>\1</em>", text)
    return re.sub(r"`([^`]+)`", r"<code>\1</code>", text)

def diff_words(old_text, new_text):
    """Word diff of one paragraph pair; returns HTML for the new paragraph.

    Each changed word is wrapped separately rather than as a run, so that a
    highlight can never straddle a markdown marker pair (``**bold**``) and
    leave the emphasis unbalanced when the inline markdown is converted.
    """
    old_pairs = [(html.escape(w), s) for w, s in split_words(normalise(old_text))]
    new_pairs = [(html.escape(w), s) for w, s in split_words(new_text)]
    old_keys = [word_key(w) for w, _ in old_pairs]
    new_keys = [word_key(w) for w, _ in new_pairs]

    out = []
    matcher = difflib.SequenceMatcher(None, old_keys, new_keys, autojunk=False)
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            out.extend(w + s for w, s in new_pairs[j1:j2])
            continue
        if tag in ("replace", "delete"):
            gone = "".join(w + s for w, s in old_pairs[i1:i2]).strip()
            if gone:
                out.append(f'<del class="was">{gone}</del> ')
        if tag in ("replace", "insert"):
            out.extend(f'<span class="chg">{w}</span>{s}' for w, s in new_pairs[j1:j2])
    return md_inline("".join(out))

def render_table(block):
    out = ["<table>"]
    header_done = False
    for row in block.split("\n"):
        row = row.strip()
        if not row.startswith("|"):
            continue
        cells = [c.strip() for c in row.strip("|").split("|")]
        if set("".join(cells)) <= set("-: "):
            header_done = True
            continue
        tag = "td" if header_done else "th"
        out.append("<tr>" + "".join(
            f"<{tag}>{md_inline(html.escape(c))}</{tag}>" for c in cells) + "</tr>")
    out.append("</table>")
    return "\n".join(out)

PAGE_HEAD = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Revised manuscript — changes against Revision-1 (.docx)</title>
<style>
 body{max-width:46em;margin:2em auto;padding:0 1.5em;
      font:16px/1.65 Georgia,"Times New Roman",serif;color:#111}
 h1{font-size:1.5em} h2{font-size:1.25em;margin-top:2em} h3{font-size:1.08em}
 h1,h2,h3,h4{font-family:Helvetica,Arial,sans-serif;line-height:1.3}
 .chg{color:#c00}
 del.was{color:#999;text-decoration:line-through}
 body.hide-del del.was{display:none}
 .newblock{border-left:3px solid #c00;padding-left:.9em;margin-left:-1.2em}
 .goneblock{border-left:3px solid #ccc;padding-left:.9em;margin-left:-1.2em;
            color:#999;text-decoration:line-through}
 body.hide-del .goneblock{display:none}
 table{border-collapse:collapse;width:100%;margin:1em 0;
       font:12px/1.4 Helvetica,Arial,sans-serif}
 th,td{border:1px solid #ccc;padding:3px 6px;text-align:left}
 th{background:#f2f2f2}
 code{font:0.9em Menlo,Consolas,monospace;background:#f5f5f5;padding:0 2px}
 #bar{position:sticky;top:0;background:#fff;border-bottom:1px solid #ddd;
      padding:.7em 0;margin-bottom:1.6em;
      font:13px/1.5 Helvetica,Arial,sans-serif;color:#444}
 #bar b{color:#c00}
 @media print{#bar{display:none}}
</style></head><body class="hide-del">
<div id="bar">
 <b>Red</b> = new or reworded since
 <code>manuscript_final_with_endnote_Revision-1.docx</code>.
 &nbsp;<label><input type="checkbox" id="toggle"> show replaced / deleted wording</label>
 <br><span id="stat"></span>
</div>
<script>
document.getElementById('toggle').addEventListener('change', function(){
  document.body.classList.toggle('hide-del', !this.checked);
});
</script>
"""

def main(docx_path, md_path, out_path):
    old = trim_docx(docx_paragraphs(docx_path))
    new = markdown_blocks(md_path)

    body, counts = [], Counter()
    for old_i, new_j in align(old, new):
        if new_j is None:
            counts["dropped"] += 1
            body.append(f'<p class="goneblock">{html.escape(old[old_i])}</p>')
            continue

        kind, text = new[new_j]
        old_text = old[old_i] if old_i is not None else None

        if kind == "table":
            counts["new" if old_text is None else "reworded"] += 1
            wrapper = ' class="newblock"' if old_text is None else ""
            body.append(f"<div{wrapper}>{render_table(text)}</div>")
            continue

        if kind == "heading":
            level = min(len(text) - len(text.lstrip("#")), 6)
            inner = text.lstrip("# ").strip()
            if old_text is None:
                counts["new"] += 1
                body.append(f'<h{level}><span class="chg">'
                            f'{md_inline(html.escape(inner))}</span></h{level}>')
            else:
                counts["reworded"] += 1
                body.append(f"<h{level}>{diff_words(old_text, inner)}</h{level}>")
            continue

        flat = " ".join(line.strip() for line in text.split("\n"))
        if old_text is None:
            counts["new"] += 1
            body.append(f'<p class="newblock"><span class="chg">'
                        f'{md_inline(html.escape(flat))}</span></p>')
        else:
            fragment = diff_words(old_text, flat)
            counts["reworded" if 'class="chg"' in fragment else "unchanged"] += 1
            body.append(f"<p>{fragment}</p>")

    stat = (f'{counts["new"]} new blocks &middot; {counts["reworded"]} reworded '
            f'&middot; {counts["unchanged"]} unchanged &middot; '
            f'{counts["dropped"]} dropped from the submitted version')
    with open(out_path, "w") as fh:
        fh.write(PAGE_HEAD)
        fh.write(f'<script>document.getElementById("stat").innerHTML={stat!r};</script>\n')
        fh.write("\n".join(body))
        fh.write("\n</body></html>\n")
    print(stat.replace("&middot;", "|"), file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:4])
