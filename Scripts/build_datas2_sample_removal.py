#!/usr/bin/env python3
"""Convert the manually curated sample-removal sheet into Data S2 (CSV).

Data S2 was written by hand as an .xlsx while every other Data S file is a CSV,
and it lived outside SupplementaryTables/, which is why the supplementary
numbering had a gap at S2. This script normalises it in place of a second manual
edit, so the published table and the curated source cannot drift apart.

The sheet carries two columns: a sample ID and a free-text reason. Reviewer 1
(round 2, major 5) asked for a table showing "which tissues and samples were
collected, which failed QC, which entered each analysis". That needs the tissue
and the processing stage as columns rather than buried in a sample string and a
sentence, so both are derived here.

Nothing about the curated content is changed: the reason strings are copied
verbatim and the row count must stay at 55.

Input :  Plots_For_Paper/Plots_old_for_reference/DataS2_SampleRemoval.xlsx
Output:  SupplementaryTables/DataS2_SampleRemoval.csv

Run from the project root:
    python3 -I Scripts/build_datas2_sample_removal.py
"""

import csv
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

SRC = "Plots_For_Paper/Plots_old_for_reference/DataS2_SampleRemoval.xlsx"
DST = "SupplementaryTables/DataS2_SampleRemoval.csv"

EXPECTED_ROWS = 55

NS_URL = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS = {"m": NS_URL}
TAG = "{%s}" % NS_URL

STAGE_BY_REASON = {
    "Before sequencing: Well had a hole in it": "before sequencing",
    "Before sequencing: Lost during sample/library prep": "before sequencing",
    "Failed during Mapping, cellranger only found 1435 reads": "mapping",
    "Removed during preprocessing (< 50 cells after SoupX and Filtering)":
        "preprocessing QC",
    "Removed because of unclear Sample Assignment": "sample assignment",
}

SAMPLE_RE = re.compile(
    r"^(?P<tissue>.+?)[-_](?P<group>HC|LAR)_(?P<batch>\d+_\d+)"
    r"-Mouse_(?P<mouse>\d+)-Pool_(?P<pool>\d+)$"
)

def read_sheet(path):
    """Return the sheet as a list of {column letter: value} dicts."""
    with zipfile.ZipFile(path) as z:
        shared = [
            "".join(t.text or "" for t in si.iter(TAG + "t"))
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS)
        ]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))

    rows = []
    for row in sheet.iter(TAG + "row"):
        cells = {}
        for c in row.findall("m:c", NS):
            column = re.match(r"[A-Z]+", c.get("r")).group()
            value_el = c.find("m:v", NS)
            if value_el is None:
                value = ""
            elif c.get("t") == "s":
                value = shared[int(value_el.text)]
            else:
                value = value_el.text
            cells[column] = value
        rows.append(cells)
    return rows

def age_at_launch(mouse_number):
    """Age group in months at launch, from the mouse number within a pool.

    Verified to hold for all 177 retained samples in
    Analysis/cell_counts_per_sample.csv: odd mouse numbers are the young arm
    (3 months at launch, labelled 4 in the internal data, which records age at
    dissection) and even numbers the mature arm (8 months at launch, 9 internally).

    This is a property of how the pools were laid out, not a measurement, so it
    is deliberately NOT applied to the samples whose labelling is in question --
    see main().
    """
    return 3 if mouse_number % 2 == 1 else 8

def main():
    if not os.path.exists(SRC):
        sys.exit("missing input: %s" % SRC)

    rows = read_sheet(SRC)
    body = [r for r in rows[1:] if (r.get("A") or "").strip()]

    out = []
    unparsed = []
    for r in body:
        sample = (r.get("A") or "").strip()
        reason = (r.get("B") or "").strip()

        stage = STAGE_BY_REASON.get(reason)
        if stage is None:
            sys.exit("unmapped exclusion reason, add it to STAGE_BY_REASON: %r" % reason)

        m = SAMPLE_RE.match(sample)
        if not m:
            unparsed.append(sample)
            out.append({
                "sample": sample, "tissue": "", "group": "", "mouse": "",
                "pool": "", "age_at_launch_months": "", "stage": stage,
                "exclusion_reason": reason,
            })
            continue

        mouse = int(m.group("mouse"))

        label_is_trusted = stage != "sample assignment"

        out.append({
            "sample": sample,
            "tissue": m.group("tissue"),
            "group": m.group("group"),
            "mouse": mouse,
            "pool": m.group("pool"),
            "age_at_launch_months": age_at_launch(mouse) if label_is_trusted else "",
            "stage": stage,
            "exclusion_reason": reason,
        })

    if len(out) != EXPECTED_ROWS:
        sys.exit("expected %d rows, got %d -- the curated sheet changed, check it "
                 "before overwriting Data S2" % (EXPECTED_ROWS, len(out)))

    os.makedirs(os.path.dirname(DST), exist_ok=True)
    fields = ["sample", "tissue", "group", "mouse", "pool",
              "age_at_launch_months", "stage", "exclusion_reason"]
    with open(DST, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out)

    print("wrote %s (%d samples)" % (DST, len(out)))
    if unparsed:
        print("  WARNING: %d sample ID(s) did not match the expected pattern; "
              "tissue/group left blank:" % len(unparsed))
        for s in unparsed:
            print("    %s" % s)

    print("\nby stage:")
    for stage in ["before sequencing", "mapping", "preprocessing QC", "sample assignment"]:
        n = sum(1 for r in out if r["stage"] == stage)
        if n:
            print("  %-20s %3d" % (stage, n))

    print("\nby tissue:")
    tissues = {}
    for r in out:
        tissues[r["tissue"] or "(unparsed)"] = tissues.get(r["tissue"] or "(unparsed)", 0) + 1
    for t in sorted(tissues):
        print("  %-24s %3d" % (t, tissues[t]))

if __name__ == "__main__":
    main()
