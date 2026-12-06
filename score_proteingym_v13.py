#!/usr/bin/env python3
"""
Local Side-Chain Packing (BurB62) Benchmark on ProteinGym v1.3 (217/217 DMS assays).
Author: Andres Sebastian Pirolo (ORCID: 0009-0004-3899-1222)
License: PolyForm Noncommercial License 1.0.0 (source-available, free for noncommercial use).
Commercial licensing / academic courtesy contact: andrespirolo@gmail.com
"""
import argparse, os, time, zipfile, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
BLOSUM62_RAW = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
B62 = {(AA_ORDER[i], AA_ORDER[j]): BLOSUM62_RAW[i][j] for i in range(20) for j in range(20)}

def parse_pdb_chunk(pdb_path):
    ca, cb, plddt = {}, {}, {}
    with open(pdb_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            atom = line[12:16].strip()
            if atom not in ("CA", "CB"):
                continue
            resseq = int(line[22:26].strip())
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            if atom == "CA":
                ca[resseq] = xyz
                plddt[resseq] = float(line[60:66].strip())
            elif atom == "CB":
                cb[resseq] = xyz
    return ca, cb, plddt

def build_wcn_cb(pdb_spec, range_spec, pdb_map, cutoff=12.0):
    pdb_names = [p.strip() for p in str(pdb_spec).split("|")]
    ranges = [r.strip() for r in str(range_spec).split("|")] if pd.notna(range_spec) else ["1-999999"] * len(pdb_names)
    if len(ranges) != len(pdb_names):
        ranges = ["1-999999"] * len(pdb_names)
    wcn_map, plddt_map = {}, {}
    for pname, rspec in zip(pdb_names, ranges):
        if pname not in pdb_map:
            continue
        start_res = int(rspec.split("-")[0])
        ca, cb, plddt = parse_pdb_chunk(pdb_map[pname])
        if not ca:
            continue
        shift = (start_res - 1) if (min(ca.keys()) == 1 and start_res > 1) else 0
        resids = sorted(ca.keys())
        cb_arr = np.array([cb.get(r, ca[r]) for r in resids])
        diff = cb_arr[:, None, :] - cb_arr[None, :, :]
        d2 = (diff ** 2).sum(axis=-1)
        np.fill_diagonal(d2, np.inf)
        w = np.where(d2 <= cutoff * cutoff, 1.0 / d2, 0.0).sum(axis=1) if np.isfinite(cutoff) else (1.0 / d2).sum(axis=1)
        for rid, wv in zip(resids, w):
            pos = rid + shift
            if pos not in plddt_map or plddt[rid] >= plddt_map[pos]:
                wcn_map[pos] = float(wv)
                plddt_map[pos] = float(plddt[rid])
    return wcn_map, plddt_map

def official_pg_agg(df, col):
    sub = df[["UniProt_ID", "category", col]].dropna()
    by_uni = sub.groupby(["category", "UniProt_ID"])[col].mean().reset_index()
    by_cat = by_uni.groupby("category")[col].mean()
    return float(by_cat.mean()), by_cat

def main():
    ap = argparse.ArgumentParser(description="Score ProteinGym v1.3 with BurB62 local C-beta packing.")
    ap.add_argument("--work_dir", default="./proteingym_work", help="Directory for ProteinGym v1.3 data.")
    ap.add_argument("--cutoff", type=float, default=12.0, help="C-beta contact cutoff in Angstroms (default: 12.0).")
    ap.add_argument("--offset", type=float, default=6.0, help="BLOSUM62 shift offset c (default: 6.0; plateau [5, 8]).")
    ap.add_argument("--out_csv", default="proteingym_v13_burb62_results.csv", help="Output per-assay CSV.")
    args = ap.parse_args()

    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    base_url = "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3"
    ref_url  = "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv"

    def dl(url, dst):
        if not dst.exists():
            print(f"Downloading {dst.name}...")
            subprocess.run(["curl", "-fL", "-s", "-o", str(dst), url], check=True)

    dl(ref_url, work / "DMS_substitutions.csv")
    dl(f"{base_url}/DMS_ProteinGym_substitutions.zip", work / "DMS_ProteinGym_substitutions.zip")
    dl(f"{base_url}/ProteinGym_AF2_structures.zip", work / "ProteinGym_AF2_structures.zip")

    subs_dir = work / "substitutions"
    af2_dir  = work / "af2_structures"
    if not subs_dir.exists():
        with zipfile.ZipFile(work / "DMS_ProteinGym_substitutions.zip") as z: z.extractall(subs_dir)
    if not af2_dir.exists():
        with zipfile.ZipFile(work / "ProteinGym_AF2_structures.zip") as z: z.extractall(af2_dir)

    ref_df = pd.read_csv(work / "DMS_substitutions.csv")
    csv_map = {p.name: p for p in subs_dir.rglob("*.csv")}
    pdb_map = {p.name: p for p in af2_dir.rglob("*.pdb")}

    t0 = time.time()
    cache, rows, total_muts = {}, [], 0
    for _, meta in ref_df.iterrows():
        ck = (str(meta["pdb_file"]), str(meta.get("pdb_range", np.nan)))
        if ck not in cache:
            cache[ck] = build_wcn_cb(meta["pdb_file"], meta.get("pdb_range", np.nan), pdb_map, args.cutoff)
        wcn_map, _ = cache[ck]
        df = pd.read_csv(csv_map[meta["DMS_filename"]], usecols=["mutant", "DMS_score"]).dropna()
        ys, ss = [], []
        for m_str, y in zip(df["mutant"].values, df["DMS_score"].values):
            sc, ok = 0.0, True
            for tok in str(m_str).split(":"):
                wt, mt = tok[0], tok[-1]
                try: pos = int(tok[1:-1])
                except ValueError: ok = False; break
                if pos not in wcn_map or (wt, mt) not in B62:
                    ok = False; break
                sc += wcn_map[pos] * (B62[(wt, mt)] - args.offset)
            if ok:
                ys.append(y); ss.append(sc)
        total_muts += len(ys)
        rho = float(spearmanr(ss, ys).statistic)
        rows.append({
            "DMS_id": meta["DMS_id"],
            "UniProt_ID": meta["UniProt_ID"],
            "category": meta["coarse_selection_type"],
            "n_mut": len(ys),
            "BurB62_rho": rho,
        })

    out = pd.DataFrame(rows)
    out.to_csv(args.out_csv, index=False)
    off, by_cat = official_pg_agg(out, "BurB62_rho")
    print(f"[DONE] {len(out)}/217 assays, {total_muts:,} variants in {time.time()-t0:.1f}s")
    print(f"RawMean={out['BurB62_rho'].mean():+.4f} | Official_PG={off:+.4f}")
    print(by_cat.to_string())

if __name__ == "__main__":
    main()
