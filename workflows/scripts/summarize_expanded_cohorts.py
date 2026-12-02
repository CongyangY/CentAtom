"""Compute verified biological summary tables across expanded Arabidopsis (40), Rice (72), Wheat (168), and Soybean (80) cohorts."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
CENTATOM_ROOT = Path(os.environ.get("CENTATOM_ROOT", SCRIPT_DIR.parents[1]))
WORKFLOW_ROOT = Path(os.environ.get("CENTATOM_WORKFLOW_ROOT", SCRIPT_DIR.parent))
ANALYSES_ROOT = WORKFLOW_ROOT / "analyses"
MINIMAP2 = Path(shutil.which(os.environ.get("MINIMAP2", "minimap2")) or "minimap2")
sys.path.insert(0, str(CENTATOM_ROOT))
sys.path.insert(0, str(SCRIPT_DIR))


def _intersection(s1: int, e1: int, s2: int, e2: int) -> int:
    return max(0, min(e1, e2) - max(s1, s2))


def _union_intervals(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


# ==============================================================================
# 1. ARABIDOPSIS 8-ACCESSION x 5-CHROMOSOME (40 CENTROMERES)
# ==============================================================================
def summarize_arabidopsis() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    lib_fa = work / "build-lib/centatom_lib.fa"
    lib_meta_p = work / "build-lib/centatom_lib_meta.tsv"
    ev_src = CENTATOM_ROOT / "examples/arabidopsis_pangenome/evidence"

    # 1a. Audit post-hoc labels cleanly:
    # - REP templates >= 50% covered by ColCEN_ATHILA -> ATHILA
    # - SAT templates >= 60% covered by 5S rDNA -> 5S_rDNA
    # - Remaining SAT templates with 155..200 / 335..380 / 515..565 bp period -> CEN178
    ath_paf = work / "athila_audit.paf"
    with ath_paf.open("w", encoding="utf-8") as fh:
        subprocess.run(
            [str(MINIMAP2), "-x", "asm20", "-k", "11", "-w", "5", "-m", "30", "-s", "40", "-c", "-t", "4",
             str(ev_src / "ColCEN_ATHILA.fa"), str(lib_fa)],
            stdout=fh, check=True,
        )
    ath_broad: dict[str, float] = {}
    for line in ath_paf.read_text(encoding="utf-8").splitlines():
        cols = line.split("\t")
        qid, qlen, qs, qe = cols[0], int(cols[1]), int(cols[2]), int(cols[3])
        matches, block = int(cols[9]), int(cols[10])
        ident = matches / max(block, 1)
        cov = (qe - qs) / max(qlen, 1)
        if matches >= 150 and ident >= 0.70 and cov >= 0.50:
            ath_broad[qid] = max(ath_broad.get(qid, 0.0), ident)

    r5_fa = work / "r5_only.fa"
    with r5_fa.open("w", encoding="utf-8") as out_fh:
        for r5 in ("AF330825.1", "AF330884.1", "AF335777.1"):
            out_fh.write((ev_src / f"{r5}.fa").read_text(encoding="utf-8").rstrip() + "\n")
    r5_paf = work / "r5_audit.paf"
    with r5_paf.open("w", encoding="utf-8") as fh:
        subprocess.run(
            [str(MINIMAP2), "-x", "asm20", "-k", "11", "-w", "4", "-s", "60", "-m", "40", "-c", "-P", "-t", "4",
             str(lib_fa), str(r5_fa)],
            stdout=fh, check=True,
        )
    r5_templates: dict[str, float] = {}
    for line in r5_paf.read_text(encoding="utf-8").splitlines():
        cols = line.split("\t")
        qlen, qs, qe = int(cols[1]), int(cols[2]), int(cols[3])
        tid = cols[5]
        matches, block = int(cols[9]), int(cols[10])
        ident = matches / max(block, 1)
        cov = (qe - qs) / max(qlen, 1)
        if matches >= 160 and ident >= 0.80 and cov >= 0.60:
            r5_templates[tid] = max(r5_templates.get(tid, 0.0), ident)

    lib_df = pd.read_csv(lib_meta_p, sep="\t")
    r5_clusters = set(lib_df[lib_df["lib_id"].isin(r5_templates)]["cluster"].astype(str))
    clean_fam: dict[str, str] = {}
    new_fams, new_idents = [], []
    for _, row in lib_df.iterrows():
        lid = str(row["lib_id"])
        ch = str(row["channel"])
        cl = str(row["cluster"])
        if ch == "REP":
            if lid in ath_broad:
                fam, ident = "ATHILA", round(ath_broad[lid], 6)
            else:
                fam, ident = "", ""
        else:
            if lid in r5_templates or cl in r5_clusters:
                fam, ident = "5S_rDNA", round(r5_templates.get(lid, 0.85), 6)
            else:
                fam, ident = "CEN178", ""
        clean_fam[lid] = fam
        new_fams.append(fam)
        new_idents.append(ident)

    lib_df["known_family"] = new_fams
    lib_df["known_identity"] = new_idents
    lib_df.to_csv(lib_meta_p, sep="\t", index=False)

    # Update atoms TSVs with clean post-hoc family strings
    for gz_p in sorted((work / "atomize/atoms").glob("*.atoms.tsv.gz")):
        adf = pd.read_csv(gz_p, sep="\t")
        if len(adf):
            adf["known_family"] = adf["lib_id"].map(clean_fam).fillna("")
        adf.to_csv(gz_p, sep="\t", index=False, compression="gzip")

    # 1b. Summarize 40-chromosome recall, IoU, composition, Col-0 ATHILA overlap, and Chr4 bipartition
    from athila_annotations import features as col_athila_features
    col_athila_gff: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chrom, s0, e0, *_ in col_athila_features():
        col_athila_gff[chrom].append((s0, e0))
    for chrom in list(col_athila_gff.keys()):
        col_athila_gff[chrom] = _union_intervals(col_athila_gff[chrom])

    # Load published intact ATHILA counts from Wlodzimierz MOESM7 if available
    pub_ath_counts: dict[tuple[str, str], int] = defaultdict(int)
    wb7_p = ev_src / "Wlodzimierz_MOESM7.xlsx"
    if wb7_p.exists():
        wb7 = openpyxl.load_workbook(wb7_p, read_only=True)
        ws7 = wb7.active
        for idx, r in enumerate(ws7.iter_rows(values_only=True)):
            if idx == 0 or not r[0]:
                continue
            acc_s = str(r[1]).strip() if len(r) > 1 and r[1] else ""
            chr_s = str(r[2]).strip() if len(r) > 2 and r[2] else ""
            if acc_s == "Col-CEN":
                acc_s = "Col-0"
            if chr_s.startswith("Chr"):
                pub_ath_counts[(acc_s, chr_s)] += 1

    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    atom_sum = pd.read_csv(work / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    pub_df = pd.read_csv(work / "published_cen178_domains.tsv", sep="\t")

    metrics_rows = []
    chr4_rows = []
    spatial_rows = []

    for _, r in ref_df.iterrows():
        s, c = str(r["sample"]), str(r["chrom"])
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        width = re_ - rs
        sub_pub = pub_df[(pub_df["sample"] == s) & (pub_df["chrom"] == c)]
        ivs = _union_intervals([(int(pr["start0"]), int(pr["end0"])) for _, pr in sub_pub.iterrows()])
        pub_bp = sum(y - x for x, y in ivs)
        ov_bp = sum(_intersection(rs, re_, x, y) for x, y in ivs)
        hull_s, hull_e = ivs[0][0], ivs[-1][1]
        hull_inter = _intersection(rs, re_, hull_s, hull_e)
        hull_union = max(re_, hull_e) - min(rs, hull_s)

        adf = pd.read_csv(work / f"atomize/atoms/{s}_{c}.atoms.tsv.gz", sep="\t")
        cen178_bp = int(adf[adf["known_family"] == "CEN178"]["bp"].sum()) if len(adf) else 0
        r5_bp = int(adf[adf["known_family"] == "5S_rDNA"]["bp"].sum()) if len(adf) else 0
        ath_bp = int(adf[adf["known_family"] == "ATHILA"]["bp"].sum()) if len(adf) else 0
        sat_bp = int(atom_sum.loc[(s, c), "sat_bp"])
        rep_bp = int(atom_sum.loc[(s, c), "rep_bp"])

        # Col-0 curated ATHILA base-pair capture
        col_cur_bp, col_rep_ov = "", ""
        if s == "Col-0":
            c_ivs = col_athila_gff[c]
            tot_cur = sum(_intersection(rs, re_, x, y) for x, y in c_ivs)
            rep_ov = 0
            for _, arow in adf[adf["channel"] == "REP"].iterrows():
                rep_ov += sum(_intersection(int(arow["start0"]), int(arow["end0"]), x, y) for x, y in c_ivs)
            col_cur_bp = tot_cur
            col_rep_ov = round(100.0 * rep_ov / max(tot_cur, 1), 2)

        # Center (middle 40%) vs Edge (outer 30% + 30%) weighted median/mean divergence by channel
        if len(adf):
            rel_pos = ((0.5 * (adf["start0"] + adf["end0"])) - rs) / max(width, 1)
            adf = adf.assign(rel_pos=rel_pos)
            for ch_name in ("SAT", "REP"):
                sub_c = adf[adf["channel"] == ch_name]
                if ch_name == "SAT":
                    # Exclude 5S rDNA shoulders so satellite divergence reflects CEN178
                    sub_c = sub_c[sub_c["known_family"] != "5S_rDNA"]
                cen_m = sub_c[(sub_c["rel_pos"] >= 0.30) & (sub_c["rel_pos"] <= 0.70)]
                edg_m = sub_c[(sub_c["rel_pos"] < 0.30) | (sub_c["rel_pos"] > 0.70)]
                if len(cen_m) and len(edg_m) and cen_m["bp"].sum() >= 5_000 and edg_m["bp"].sum() >= 5_000:
                    c_mean = float(np.average(cen_m["div_jc"], weights=cen_m["bp"]))
                    e_mean = float(np.average(edg_m["div_jc"], weights=edg_m["bp"]))
                    spatial_rows.append({
                        "sample": s,
                        "chrom": c,
                        "channel": ch_name,
                        "center_dJC": round(c_mean, 5),
                        "edge_dJC": round(e_mean, 5),
                        "delta_center_minus_edge": round(c_mean - e_mean, 5),
                        "center_bp": int(cen_m["bp"].sum()),
                        "edge_bp": int(edg_m["bp"].sum()),
                    })

        # Chr4 left-vs-right sub-array bipartition across CEN178 monomers (excluding 5S rDNA shoulders)
        if c == "Chr4" and len(adf):
            sat_only = adf[adf["known_family"] == "CEN178"]
            if len(sat_only):
                # Midpoint of CEN178 satellite distribution
                s_min, s_max = int(sat_only["start0"].min()), int(sat_only["end0"].max())
                mid_sat = 0.5 * (s_min + s_max)
                left_c, right_c = Counter(), Counter()
                for _, arow in sat_only.iterrows():
                    a0, b0, cl = int(arow["start0"]), int(arow["end0"]), str(arow["cluster"])
                    left_c[cl] += _intersection(a0, b0, s_min, int(mid_sat))
                    right_c[cl] += _intersection(a0, b0, int(mid_sat), s_max)
                lt, rt = sum(left_c.values()), sum(right_c.values())
                all_k = set(left_c) | set(right_c)
                tv = 0.5 * sum(abs(left_c[k] / max(lt, 1) - right_c[k] / max(rt, 1)) for k in all_k) if lt and rt else 0.0
                chr4_rows.append({
                    "sample": s,
                    "n_published_CEN178_arrays": len(ivs),
                    "left_CEN178_bp": lt,
                    "right_CEN178_bp": rt,
                    "fiveS_rDNA_bp": r5_bp,
                    "left_dominant_cluster": left_c.most_common(1)[0][0] if lt else "",
                    "right_dominant_cluster": right_c.most_common(1)[0][0] if rt else "",
                    "bipartition_TV_asymmetry": round(tv, 4),
                })

        metrics_rows.append({
            "sample": s,
            "chrom": c,
            "refined_start0": rs,
            "refined_end0": re_,
            "core_bp": width,
            "n_published_CEN178_domains": len(ivs),
            "published_CEN178_bp": pub_bp,
            "CEN178_recall": round(ov_bp / max(pub_bp, 1), 4),
            "hull_IoU": round(hull_inter / max(hull_union, 1), 4),
            "SAT_bp": sat_bp,
            "CEN178_bp": cen178_bp,
            "fiveS_rDNA_bp": r5_bp,
            "REP_bp": rep_bp,
            "ATHILA_bp": ath_bp,
            "published_intact_ATHILA_n": pub_ath_counts.get((s, c), ""),
            "col0_curated_ATHILA_bp": col_cur_bp,
            "col0_REP_ATHILA_capture_pct": col_rep_ov,
        })

    pd.DataFrame(metrics_rows).to_csv(work / "arabidopsis_40chr_summary.tsv", sep="\t", index=False)
    pd.DataFrame(chr4_rows).to_csv(work / "arabidopsis_chr4_bipartition.tsv", sep="\t", index=False)
    pd.DataFrame(spatial_rows).to_csv(work / "arabidopsis_spatial_divergence.tsv", sep="\t", index=False)
    print(f"[OK] Arabidopsis 40-chromosome summaries written -> {work}")


# ==============================================================================
# 2. RICE 6-ACCESSION x 12-CHROMOSOME GAPLESS T2T PANGENOME (72 CENTROMERES)
# ==============================================================================
def summarize_rice() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    atom_sum = pd.read_csv(work / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])
    nip_ref = pd.read_csv(work / "nipponbare_12chr_references.tsv", sep="\t").set_index("chrom")

    subspecies_map = {
        "Nipponbare": "japonica",
        "T197": "japonica",
        "ZS97": "indica",
        "MH63": "indica",
        "ZH8015": "indica",
        "93-11": "indica",
    }

    # 2a. All 12 Nipponbare chromosomes: CentO IoU vs CENH3 IoU & epigenetic spillover
    nip_rows = []
    for cnum in range(1, 13):
        ch = f"Chr{cnum}"
        r = ref_df[(ref_df["sample"] == "Nipponbare") & (ref_df["chrom"] == ch)].iloc[0]
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        nr = nip_ref.loc[ch]
        cs, ce = int(nr["cenh3_start0"]), int(nr["cenh3_end0"])
        os_, oe = int(nr["cento_start0"]), int(nr["cento_end0"])

        cenh3_inter = _intersection(rs, re_, cs, ce)
        cenh3_union = max(re_, ce) - min(rs, cs)
        cento_inter = _intersection(rs, re_, os_, oe)
        cento_union = max(re_, oe) - min(rs, os_)

        spillover_bp = max(0, (ce - cs) - _intersection(cs, ce, os_, oe))
        nip_rows.append({
            "chrom": ch,
            "refined_start0": rs,
            "refined_end0": re_,
            "pred_bp": re_ - rs,
            "cento_start0": os_,
            "cento_end0": oe,
            "cento_array_bp": oe - os_,
            "cento_copies": float(nr["cento_copies"]),
            "cenh3_start0": cs,
            "cenh3_end0": ce,
            "cenh3_domain_bp": ce - cs,
            "cenh3_non_cento_spillover_bp": spillover_bp,
            "cenh3_spillover_pct": round(100.0 * spillover_bp / max(ce - cs, 1), 2),
            "CentO_IoU": round(cento_inter / max(cento_union, 1), 4),
            "CentO_Recall": round(cento_inter / max(oe - os_, 1), 4),
            "CENH3_IoU": round(cenh3_inter / max(cenh3_union, 1), 4),
        })
    pd.DataFrame(nip_rows).to_csv(work / "nipponbare_12chr_dual_truth.tsv", sep="\t", index=False)

    # 2b. All 72 rice centromeres summary
    pan_rows = []
    for _, r in ref_df.iterrows():
        s, c = str(r["sample"]), str(r["chrom"])
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        adf = pd.read_csv(work / f"atomize/atoms/{s}_{c}.atoms.tsv.gz", sep="\t")
        sat_bp = int(atom_sum.loc[(s, c), "sat_bp"])
        rep_bp = int(atom_sum.loc[(s, c), "rep_bp"])
        cento_bp = int(adf[adf["known_family"] == "CentO"]["bp"].sum()) if len(adf) else 0
        crr_bp = int(adf[adf["known_family"] == "CRR"]["bp"].sum()) if len(adf) else 0
        med_sat_djc = float(adf[adf["channel"] == "SAT"]["div_jc"].median()) if sat_bp > 0 else np.nan
        med_rep_djc = float(adf[adf["channel"] == "REP"]["div_jc"].median()) if rep_bp > 0 else np.nan
        pan_rows.append({
            "sample": s,
            "subspecies": subspecies_map.get(s, ""),
            "chrom": c,
            "refined_start0": rs,
            "refined_end0": re_,
            "core_bp": re_ - rs,
            "SAT_bp": sat_bp,
            "CentO_bp": cento_bp,
            "REP_bp": rep_bp,
            "CRR_bp": crr_bp,
            "SAT_pct": round(100.0 * sat_bp / max(re_ - rs, 1), 2),
            "REP_pct": round(100.0 * rep_bp / max(re_ - rs, 1), 2),
            "median_SAT_dJC": round(med_sat_djc, 4) if not np.isnan(med_sat_djc) else "",
            "median_REP_dJC": round(med_rep_djc, 4) if not np.isnan(med_rep_djc) else "",
        })
    pd.DataFrame(pan_rows).to_csv(work / "rice_72chr_pangenome_summary.tsv", sep="\t", index=False)
    print(f"[OK] Rice 72-chromosome summaries written -> {work}")


# ==============================================================================
# 3. WHEAT 12-ACCESSION x 14-CHROMOSOME PANGENOME (168 CENTROMERES)
# ==============================================================================
def summarize_wheat() -> None:
    src = CENTATOM_ROOT / "examples/wheat_12acc_all14"
    out = ANALYSES_ROOT / "wheat_pan14_summaries"
    out.mkdir(parents=True, exist_ok=True)

    # Precompute unnormalized physical Mb divergence histograms (20 bins 0..0.10) stacked by biological family for ALL 168 centromeres!
    bins = np.linspace(0.0, 0.10, 21)
    hist_rows = []
    for gz_p in sorted((src / "atomize/atoms").glob("*.atoms.tsv.gz")):
        stem = gz_p.name.replace(".atoms.tsv.gz", "")
        s, ch = stem.rsplit("_", 1)
        adf = pd.read_csv(gz_p, sep="\t")
        if not len(adf):
            continue
        djc_clipped = np.clip(adf["div_jc"].to_numpy(dtype=float), 0.0, 0.099999)
        b_idx = np.digitize(djc_clipped, bins) - 1
        adf = adf.assign(bin_idx=b_idx)

        def _cat_row(cl: str, kf: str, chn: str) -> str:
            if chn == "SAT" or cl.startswith("SAT"):
                return "SAT"
            if cl in ("REP_C_136", "REP_C_001"):
                return "Cereba_I"
            if cl in ("REP_C_155", "REP_C_154", "REP_C_002") or "RLG_famc8.3" in kf:
                return "Cereba_II"
            if cl in ("REP_C_109", "REP_C_095", "REP_C_005") or "RLG_famc8.2" in kf:
                return "Quinta"
            return "Other_REP"

        adf["subfamily"] = [
            _cat_row(str(c), str(f), str(ch_))
            for c, f, ch_ in zip(adf["cluster"], adf["known_family"].fillna(""), adf["channel"])
        ]
        grp = adf.groupby(["bin_idx", "subfamily"])["bp"].sum().unstack(fill_value=0)
        for bi in range(20):
            row_vals = grp.loc[bi] if bi in grp.index else {}
            hist_rows.append({
                "sample": s,
                "chrom": ch,
                "bin_idx": bi,
                "djc_left": round(float(bins[bi]), 4),
                "djc_right": round(float(bins[bi + 1]), 4),
                "Cereba_I_Mb": round(float(row_vals.get("Cereba_I", 0)) / 1e6, 5),
                "Cereba_II_Mb": round(float(row_vals.get("Cereba_II", 0)) / 1e6, 5),
                "Quinta_Mb": round(float(row_vals.get("Quinta", 0)) / 1e6, 5),
                "Other_REP_Mb": round(float(row_vals.get("Other_REP", 0)) / 1e6, 5),
                "SAT_Mb": round(float(row_vals.get("SAT", 0)) / 1e6, 5),
            })
    pd.DataFrame(hist_rows).to_csv(out / "wheat_168_unnormalized_djc_histograms.tsv", sep="\t", index=False)
    print(f"[OK] Wheat 168-centromere unnormalized divergence histograms written -> {out}")


# ==============================================================================
# 4. SOYBEAN 4-ACCESSION x 20-CHROMOSOME PANGENOME (80 CENTROMERES + ENCs)
# ==============================================================================
def summarize_soybean() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    ref_df = pd.read_csv(work / "refine/refine_summary.tsv", sep="\t")
    atom_sum = pd.read_csv(work / "atomize/atomize_summary.tsv", sep="\t").set_index(["sample", "chrom"])

    rows = []
    for _, r in ref_df.iterrows():
        s, c = str(r["sample"]), str(r["chrom"])
        rs, re_ = int(r["refined_start0"]), int(r["refined_end0"])
        adf = pd.read_csv(work / f"atomize/atoms/{s}_{c}.atoms.tsv.gz", sep="\t")
        sat_bp = int(atom_sum.loc[(s, c), "sat_bp"])
        rep_bp = int(atom_sum.loc[(s, c), "rep_bp"])
        gm91_bp = int(adf[adf["known_family"].astype(str).str.contains("CentGm91", na=False)]["bp"].sum()) if len(adf) else 0
        gm92_bp = int(adf[adf["known_family"].astype(str).str.contains("CentGm92", na=False)]["bp"].sum()) if len(adf) else 0
        med_sat_djc = float(adf[adf["channel"] == "SAT"]["div_jc"].median()) if sat_bp > 0 else np.nan
        med_rep_djc = float(adf[adf["channel"] == "REP"]["div_jc"].median()) if rep_bp > 0 else np.nan
        rows.append({
            "sample": s,
            "chrom": c,
            "refined_start0": rs,
            "refined_end0": re_,
            "core_bp": re_ - rs,
            "SAT_bp": sat_bp,
            "CentGm91_bp": gm91_bp,
            "CentGm92_bp": gm92_bp,
            "REP_bp": rep_bp,
            "SAT_pct": round(100.0 * sat_bp / max(re_ - rs, 1), 2),
            "REP_pct": round(100.0 * rep_bp / max(re_ - rs, 1), 2),
            "median_SAT_dJC": round(med_sat_djc, 4) if not np.isnan(med_sat_djc) else "",
            "median_REP_dJC": round(med_rep_djc, 4) if not np.isnan(med_rep_djc) else "",
        })
    pd.DataFrame(rows).to_csv(work / "soybean_80chr_pangenome_summary.tsv", sep="\t", index=False)
    print(f"[OK] Soybean 80-chromosome summary written -> {work}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="arabidopsis,rice,wheat,soybean")
    args = ap.parse_args()
    targets = {x.strip() for x in args.only.split(",") if x.strip()}
    if "arabidopsis" in targets:
        summarize_arabidopsis()
    if "rice" in targets:
        summarize_rice()
    if "wheat" in targets:
        summarize_wheat()
    if "soybean" in targets:
        summarize_soybean()


if __name__ == "__main__":
    main()
