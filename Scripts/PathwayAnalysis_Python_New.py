#!/usr/bin/env python3

import collections
import os, sys, time
import pandas as pd
import numpy as np
from pathlib import Path
from typing import Optional
from concurrent.futures import ProcessPoolExecutor, as_completed

_ALL_TISSUES = ["BAT","Blood","Bone","Diaphragm","Eye","GAT","Heart_Atria","Heart_Ventricles",
                "Large_Intestine","Limb_Muscle","Lung","Marrow","MAT","Myeloid_Cerebellum",
                "Myeloid_Forebrain","Myeloid_Hippocampus","Non-myeloid_Hippocampus",
                "Non-myeloid_Cerebellum","Non-myeloid_Forebrain","Pancreas","SCAT",
                "Skeletal_Stem_Cells","Liver"]
Tissues = [os.getenv("GSEA_TISSUE")] if os.getenv("GSEA_TISSUE") else _ALL_TISSUES

MAPPING_CSV = None

TRIM_N      = int(os.getenv("GSEA_TRIM_N",    "800"))
PERMUT      = int(os.getenv("GSEA_PERMUT",   "1000"))
THREADS     = int(os.getenv("GSEA_THREADS",  "2"))
WORKERS     = int(os.getenv("GSEA_WORKERS",  "8"))
MIN_SIZE    = int(os.getenv("GSEA_MIN_SIZE", "10"))
MAX_SIZE    = int(os.getenv("GSEA_MAX_SIZE", "500"))
RANK_METHOD = os.getenv("GSEA_RANK_METHOD",  "signed_p")
DEG_METHOD  = os.getenv("GSEA_DEG_METHOD",   "wilcox")
CELLTYPE_COL = os.getenv("GSEA_CELLTYPE_COLUMN", "CellOntology_Name")
GENE_SETS   = os.getenv("GSEA_GENE_SETS", "go")
DIRECTION   = os.getenv("GSEA_DIRECTION", "all")

GMT_FILES = {
    "go":       "m5.go.v2026.1.Mm.symbols.gmt",
    "msigdb":   "m2.all.v2026.1.Mm.symbols.gmt",
    "hallmark": "mh.all.v2026.1.Mm.symbols.gmt",
}

try:
    import gseapy as gp
except Exception:
    sys.stderr.write("ERROR: gseapy not found\n")
    raise

def check_rank_distribution(scores):
    unique = np.unique(scores)
    dup_frac = 1 - (len(unique) / len(scores))
    
    print(f"[CHECK] Unique ranks: {len(unique)}/{len(scores)} ({(1-dup_frac)*100:.2f}%)")
    
    if dup_frac > 0.5:
        print(f"[WARN] High duplication in ranking: {dup_frac*100:.2f}%")
    
    return dup_frac

def compute_rank_score(s: pd.DataFrame) -> pd.Series:
    p_adj = s["p_val_adj"].clip(lower=1e-300)
    p_val = s["p_val"].clip(lower=1e-300)
    logfc = s["avg_log2FC"]
    logfc_norm = logfc / (np.std(logfc) + 1e-8)

    if RANK_METHOD == "genetrail":
        return (logfc / np.std(logfc)) * (-np.log10(p_val))

    elif RANK_METHOD == "pval":
        return -np.log10(p_val) + 0.001 * logfc_norm

    elif RANK_METHOD == "logfc":
        return logfc

    elif RANK_METHOD == "signed_p":
        return np.sign(logfc) * (-np.log10(p_val))

    elif RANK_METHOD == "stat":
        if "stat" not in s.columns:
            raise ValueError(
                "RANK_METHOD='stat' requires a 'stat' column, which only the "
                "pseudobulk (limma-voom) DEG tables provide. Re-run the DEG "
                "step if the tables predate that column.")
        if s["stat"].isna().all():
            raise ValueError(
                "RANK_METHOD='stat': the 'stat' column is all NA. resDS() "
                "returned no moderated statistic; see the DEG rule's log.")
        return s["stat"]

    else:
        raise ValueError(f"Unknown RANK_METHOD: {RANK_METHOD}")

def prerank_one(sub: pd.DataFrame, gene_col: str, gene_sets: dict) -> Optional[pd.DataFrame]:

    cols = [gene_col, "avg_log2FC", "p_val", "p_val_adj"]
    if "stat" in sub.columns:
        cols.append("stat")
    s = sub.drop_duplicates(gene_col)[cols].copy()
    
    s = s.loc[
        (s["p_val"] < 0.99) & (s["avg_log2FC"].abs() > 1e-6)
    ].copy()

    if len(s) < 10:
        return None

    s["rank_score"] = compute_rank_score(s)
    
    rank = s["rank_score"].values
    
    print(s["p_val_adj"].nunique(), "unique p_adj")
    print(s["avg_log2FC"].nunique(), "unique logFC")
    print(s["rank_score"].nunique(), "unique rank scores")
    print(s["rank_score"].describe())
    print(s["rank_score"].min())
    print(s["rank_score"].abs().min())
    
    unique = np.unique(rank)
    dup_frac = 1 - (len(unique) / len(rank))

    if dup_frac > 0.95:
        print(f"[SKIP] Degenerate ranking ({dup_frac*100:.2f}% duplicates)")
        return None
    print(s["rank_score"])
    

    s = s.replace([np.inf, -np.inf], np.nan).dropna(subset=["rank_score"])

    s = s.sort_values("rank_score", ascending=False)

    if TRIM_N > 0 and len(s) > TRIM_N:
        s = pd.concat([s.head(TRIM_N//2), s.tail(TRIM_N//2)])

    rnk = pd.Series(s["rank_score"].values, index=s[gene_col].values, name="score")

    try:
        pre = gp.prerank(
            rnk=rnk,
            gene_sets=gene_sets,
            min_size=MIN_SIZE,
            max_size=MAX_SIZE,
            permutation_num=PERMUT,
            threads=THREADS,
            seed=42,
            no_plot=True,
            outdir=None,
            verbose=False,
        )
    except LookupError as e:
        print(f"[WARN] No overlap: {e}")
        return None

    res = pre.res2d.copy()
    if res is None or res.empty:
        return None

    res.columns = [c.lower() for c in res.columns]

    if "nes" not in res.columns:
        res["nes"] = res.get("es", np.nan)

    res["direction"] = np.where(res["nes"].fillna(0) >= 0, "up", "down")

    return res

GroupFailure = collections.namedtuple("GroupFailure", "celltype comparison message")

def process_group(args):
    celltype, comparison, sub, gene_col, gene_sets = args
    try:
        print(f"Trying {celltype} | {comparison}")
        res = prerank_one(sub, gene_col, gene_sets)
        if res is not None:
            res.insert(0, "comparison", comparison)
            res.insert(0, "celltype", celltype)
            res.insert(0, "gene_set_database", GENE_SETS)
        return res
    except Exception as e:
        print(f"[ERROR] {celltype} | {comparison}: {e}")
        return GroupFailure(celltype, comparison, str(e))

def main():

    for tissue in Tissues:

        infile  = f"Results/{tissue}/DEGs/de_{DEG_METHOD}_for_{CELLTYPE_COL}.csv"
        outfile = f"Results/{tissue}/Pathways/pathways_{DEG_METHOD}_for_{CELLTYPE_COL}_preranked_{RANK_METHOD}_{GENE_SETS}_{DIRECTION}.csv"

        print(f"[INFO] {tissue}")
        Path(Path(outfile).parent).mkdir(parents=True, exist_ok=True)

        df = pd.read_csv(infile, low_memory=False)

        def _canonical_subset(value):
            if pd.isna(value) or str(value).strip() == "":
                return "POOLED"
            text = str(value).strip()
            try:
                number = float(text)
            except ValueError:
                return text
            return str(int(number)) if number.is_integer() else text

        df["comparison"] = (df["contrast"].astype(str) + "__"
                            + df["subset_group"].map(_canonical_subset))

        required = {"gene","avg_log2FC","p_val_adj","p_val","celltype","comparison"}
        if not required.issubset(df.columns):
            raise ValueError(f"Missing columns: {required - set(df.columns)}")

        df = df.dropna(subset=["avg_log2FC","p_val","p_val_adj"]).copy()

        if DIRECTION == "up":
            df = df[df["avg_log2FC"] > 0].copy()
            print(f"[INFO] Direction filter: keeping {len(df)} upregulated genes")
        elif DIRECTION == "down":
            df = df[df["avg_log2FC"] < 0].copy()
            print(f"[INFO] Direction filter: keeping {len(df)} downregulated genes")

        gene_col = "gene"

        df[gene_col] = df[gene_col].astype(str)

        gmt_file = GMT_FILES.get(GENE_SETS)
        if gmt_file is None:
            raise ValueError(f"Unknown GENE_SETS value: {GENE_SETS}. Choose from: {list(GMT_FILES.keys())}")
        if not os.path.exists(gmt_file):
            raise FileNotFoundError(f"GMT file not found: {gmt_file}")
        print(f"[INFO] Loading gene sets ({GENE_SETS}): {gmt_file}")
        gene_sets = gp.read_gmt(gmt_file)

        groups = df.groupby(["celltype","comparison"], sort=False)

        tasks = [
            (ct, comp, sub.copy(), gene_col, gene_sets)
            for (ct, comp), sub in groups
        ]

        header_written = False

        failures = []

        def write(res):
            nonlocal header_written
            if isinstance(res, GroupFailure):
                failures.append(res)
                return
            if res is None or res.empty:
                return
            res.to_csv(outfile, mode="a" if header_written else "w",
                       header=not header_written, index=False)
            header_written = True

        print(f"[INFO] Running {len(tasks)} groups (rank={RANK_METHOD})")

        with ProcessPoolExecutor(max_workers=WORKERS) as ex:
            for i, res in enumerate(ex.map(process_group, tasks), 1):
                write(res)
                if i % 10 == 0:
                    print(f"[{i}/{len(tasks)}] done")

        label = (f"{tissue} / rank={RANK_METHOD} / sets={GENE_SETS} "
                 f"/ dir={DIRECTION}")

        if tasks and len(failures) == len(tasks):
            for f in failures:
                print(f"[FATAL]   {f.celltype} | {f.comparison}: {f.message}")
            sys.exit(f"[FATAL] {label}: all {len(tasks)} groups failed, "
                     f"refusing to write a 'No results' table. "
                     f"First error: {failures[0].message}")

        if failures:
            print(f"[WARN] {label}: {len(failures)}/{len(tasks)} groups failed "
                  f"and are absent from the output:")
            for f in failures:
                print(f"[WARN]   {f.celltype} | {f.comparison}: {f.message}")

        if not tasks:
            print(f"[WARN] {label}: no celltype x comparison groups to test "
                  f"(check the DIRECTION filter and the DEG table).")

        if not header_written:
            pd.DataFrame({"message":["No results"]}).to_csv(outfile, index=False)

        print(f"[INFO] Done → {outfile} "
              f"({len(tasks) - len(failures)}/{len(tasks)} groups ran)")

if __name__ == "__main__":
    main()
