"""Prepare chromosome manifests and run CentAtom v0.7 across expanded Arabidopsis (40), Rice (72), and Soybean (80) cohorts."""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

os.environ.setdefault("MPLCONFIGDIR", "/tmp/centatom_mpl_cache")

SCRIPT_DIR = Path(__file__).resolve().parent
CENTATOM_ROOT = Path(os.environ.get("CENTATOM_ROOT", SCRIPT_DIR.parents[1]))
WORKFLOW_ROOT = Path(os.environ.get("CENTATOM_WORKFLOW_ROOT", SCRIPT_DIR.parent))
ANALYSES_ROOT = WORKFLOW_ROOT / "analyses"
MINIMAP2 = Path(shutil.which(os.environ.get("MINIMAP2", "minimap2")) or "minimap2")
PYTHON_BIN = Path(sys.executable)
COLCEN_FASTA = Path(os.environ.get("COLCEN_FASTA", ANALYSES_ROOT / "arabidopsis_pan5" / "raw_genomes" / "Col-0.fna.gz"))


def _extract_chromosomes(
    fna_gz: Path,
    sample: str,
    out_chrom_dir: Path,
    expected_n: int,
    min_len_bp: int,
    pad_zero: bool = False,
) -> list[dict[str, str]]:
    """Stream a compressed genome FASTA once, identify nuclear chromosomes, and write per-chromosome FASTAs."""
    out_chrom_dir.mkdir(parents=True, exist_ok=True)
    existing = sorted(out_chrom_dir.glob(f"{sample}_Chr*.fa"))
    if len(existing) == expected_n and all(p.stat().st_size > min_len_bp for p in existing):
        rows = []
        for p in existing:
            chrom = p.stem.split("_", 1)[1]
            with p.open("r", encoding="utf-8") as fh:
                hdr = fh.readline().strip()[1:].split()[0]
            rows.append({
                "sample": sample,
                "chrom": chrom,
                "fasta_path": str(p),
                "record": hdr,
            })
        return rows

    raw_records: list[tuple[str, str, str]] = []
    header_full = ""
    chunks: list[str] = []
    opener = gzip.open if fna_gz.name.endswith(".gz") else open
    with opener(fna_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if header_full:
                    seq = "".join(chunks).upper()
                    if len(seq) >= min_len_bp:
                        raw_records.append((header_full.split()[0], header_full, seq))
                header_full = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.strip())
        if header_full:
            seq = "".join(chunks).upper()
            if len(seq) >= min_len_bp:
                raw_records.append((header_full.split()[0], header_full, seq))

    # Filter out organelles / unplaced if any slipped past min_len_bp
    filtered = []
    for rec_id, desc, seq in raw_records:
        low = desc.lower()
        if any(bad in low for bad in ("mitochondr", "chloroplast", "plastid", "unplaced", "unlocalized")):
            continue
        filtered.append((rec_id, desc, seq))

    def _parse_chr_num(rec_id: str, desc: str, idx: int) -> int:
        # Match explicit chromosome number in ID or description
        for pat in (
            r"(?:^|[._|])chr0*(\d{1,2})(?:$|[._|\s])",
            r"chromosome[:\s]+0*(\d{1,2})\b",
            r"\bchr0*(\d{1,2})\b",
        ):
            m = re.search(pat, desc, flags=re.IGNORECASE)
            if m:
                val = int(m.group(1))
                if 1 <= val <= expected_n:
                    return val
        return idx + 1

    mapped: dict[int, tuple[str, str]] = {}
    for idx, (rec_id, desc, seq) in enumerate(filtered):
        cnum = _parse_chr_num(rec_id, desc, idx)
        if cnum not in mapped or len(seq) > len(mapped[cnum][1]):
            mapped[cnum] = (rec_id, seq)

    if len(mapped) != expected_n:
        raise RuntimeError(
            f"{sample} ({fna_gz.name}): expected {expected_n} chromosomes >= {min_len_bp} bp, got {sorted(mapped.keys())} from {len(filtered)} long records"
        )

    manifest_rows = []
    for cnum in range(1, expected_n + 1):
        rec_id, seq = mapped[cnum]
        chrom = f"Chr{cnum:02d}" if pad_zero else f"Chr{cnum}"
        out_fa = out_chrom_dir / f"{sample}_{chrom}.fa"
        with out_fa.open("w", encoding="utf-8") as out_fh:
            out_fh.write(f">{chrom}\n")
            for pos in range(0, len(seq), 80):
                out_fh.write(seq[pos:pos + 80] + "\n")
        manifest_rows.append({
            "sample": sample,
            "chrom": chrom,
            "fasta_path": str(out_fa),
            "record": chrom,
        })
    print(f"[Extracted] {sample:12s} -> {expected_n} chromosomes", flush=True)
    return manifest_rows


def _write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def _run_centatom(cmd_args: list[str]) -> None:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(CENTATOM_ROOT)
    env["MPLCONFIGDIR"] = "/tmp/centatom_mpl_cache"
    cmd = [str(PYTHON_BIN), "-m", "centatom", *cmd_args]
    print("Running:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)


# ==============================================================================
# 1. ARABIDOPSIS PAN-CENTROMERE (8 accessions x 5 chromosomes = 40 centromeres)
# ==============================================================================
def run_arabidopsis() -> None:
    work = ANALYSES_ROOT / "arabidopsis_pan5"
    chrom_dir = work / "chroms"
    samples = ["Col-0", "Ler-0", "Cvi-0", "Tanz-1", "Rabacal-1", "IP-Cat-0", "BARA-C-5", "BANI-C-12"]
    manifest_rows = []
    for s in samples:
        src = COLCEN_FASTA if s == "Col-0" else (work / "raw_genomes" / f"{s}.fna.gz")
        manifest_rows.extend(_extract_chromosomes(src, s, chrom_dir, expected_n=5, min_len_bp=15_000_000, pad_zero=False))

    manifest_path = work / "input_manifest.tsv"
    _write_tsv(manifest_path, ["sample", "chrom", "fasta_path", "record"], manifest_rows)

    # Build combined annotation library (ColCEN ATHILA + 5S rDNA)
    ev_src = CENTATOM_ROOT / "examples/arabidopsis_pangenome/evidence"
    annot_fa = work / "ara_known_repeats.fa"
    annot_tsv = work / "ara_known_families.tsv"
    fam_rows = []
    with annot_fa.open("w", encoding="utf-8") as out_fa:
        # Copy ColCEN_ATHILA.fa
        ath_fa = ev_src / "ColCEN_ATHILA.fa"
        if ath_fa.exists():
            out_fa.write(ath_fa.read_text(encoding="utf-8").rstrip() + "\n")
            for line in (ev_src / "ColCEN_ATHILA_families.tsv").read_text(encoding="utf-8").splitlines():
                parts = line.strip().split("\t")
                if len(parts) >= 2 and parts[0] != "accession":
                    fam_rows.append({"accession": parts[0], "family": "ATHILA"})
        # Add 5S rDNA queries
        for r5 in ("AF330825.1", "AF330884.1", "AF335777.1"):
            p5 = ev_src / f"{r5}.fa"
            if p5.exists():
                lines = p5.read_text(encoding="utf-8").splitlines()
                hdr_id = lines[0][1:].split()[0]
                seq5 = "".join(x.strip() for x in lines[1:])
                out_fa.write(f">{hdr_id}\n{seq5}\n")
                fam_rows.append({"accession": hdr_id, "family": "5S_rDNA"})
    _write_tsv(annot_tsv, ["accession", "family"], fam_rows)

    # Extract published CEN178 domains from Wlodzimierz_MOESM5.xlsx for our 8 accessions
    wb5 = openpyxl.load_workbook(ev_src / "Wlodzimierz_MOESM5.xlsx", read_only=True)
    ws5 = wb5.active
    pub_rows = []
    # Also include Col-CEN v1.2 published domains from arabidopsis_colcen
    colcen_bed = CENTATOM_ROOT / "examples/arabidopsis_colcen/truth_overlay.bed"
    if colcen_bed.exists():
        for line in colcen_bed.read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                ch, s0, e0, *_ = line.strip().split("\t")
                ch_clean = ch.split("/")[-1]
                pub_rows.append({"sample": "Col-0", "chrom": ch_clean, "start0": int(s0), "end0": int(e0)})
    name_alias = {
        "Ler-0": "Ler-0", "Cvi-0": "Cvi-0", "Tanz-1": "Tanz-1",
        "Rabacal-1": "Rabacal-1", "IP-Cat-0": "IP-Cat-0",
        "BARA-C-5": "BARA-C-5", "BANI-C-12": "BANI-C-12",
    }
    for idx, r in enumerate(ws5.iter_rows(values_only=True)):
        if idx == 0 or not r[2]:
            continue
        acc_name = str(r[2]).strip()
        if acc_name in name_alias and str(r[4]).startswith("Chr"):
            pub_rows.append({
                "sample": name_alias[acc_name],
                "chrom": str(r[4]).strip(),
                "start0": int(r[6]) - 1,
                "end0": int(r[7]),
            })
    _write_tsv(work / "published_cen178_domains.tsv", ["sample", "chrom", "start0", "end0"], pub_rows)
    with (work / "truth_overlay.bed").open("w", encoding="utf-8") as bfh:
        for pr in pub_rows:
            bfh.write(f"{pr['sample']}/{pr['chrom']}\t{pr['start0']}\t{pr['end0']}\n")

    lib_recs = ",".join(f"{s}/{c}" for s in ("Col-0", "Ler-0", "Cvi-0", "Tanz-1") for c in ("Chr1", "Chr2", "Chr3", "Chr4", "Chr5"))
    if not (work / "run_manifest.json").exists():
        _run_centatom([
            "run",
            "--manifest", str(manifest_path),
            "--outdir", str(work),
            "--window-bp", "20000",
            "--threads", "8",
            "--minimap2", str(MINIMAP2),
            "--library-records", lib_recs,
            "--annotate-lib", str(annot_fa),
            "--annotation-table", str(annot_tsv),
            "--reference-samples", "Col-0",
            "--truth-bed", str(work / "truth_overlay.bed"),
        ])


# ==============================================================================
# 2. RICE T2T PANGENOME (6 gapless accessions x 12 chromosomes = 72 centromeres)
# ==============================================================================
def run_rice() -> None:
    work = ANALYSES_ROOT / "rice_pan12"
    chrom_dir = work / "chroms"
    samples = ["Nipponbare", "T197", "ZS97", "MH63", "ZH8015", "93-11"]
    manifest_rows = []
    for s in samples:
        src = work / "raw_genomes" / f"{s}.fna.gz"
        manifest_rows.extend(_extract_chromosomes(src, s, chrom_dir, expected_n=12, min_len_bp=20_000_000, pad_zero=False))

    manifest_path = work / "input_manifest.tsv"
    _write_tsv(manifest_path, ["sample", "chrom", "fasta_path", "record"], manifest_rows)

    # Combine CentO and CRR reference sequences for post-hoc annotation
    ev_rice = CENTATOM_ROOT / "examples/rice_t2t/evidence"
    annot_fa = work / "rice_known_repeats.fa"
    annot_tsv = work / "rice_known_families.tsv"
    fam_rows = []
    with annot_fa.open("w", encoding="utf-8") as out_fa:
        # Pure CentO monomer AF058902.1 + CRR GenBank panel
        for line in (ev_rice / "CentO_GenBank.fa").read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                hid = line[1:].split()[0]
                if "AF058902" in hid:
                    keep = True
                    fam_rows.append({"accession": hid, "family": "CentO"})
                    out_fa.write(f">{hid}\n")
                else:
                    keep = False
            elif keep:
                out_fa.write(line.strip() + "\n")
        for line in (ev_rice / "CRR_GenBank.fa").read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                hid = line[1:].split()[0]
                fam_rows.append({"accession": hid, "family": "CRR"})
                out_fa.write(f">{hid}\n")
            else:
                out_fa.write(line.strip() + "\n")
    _write_tsv(annot_tsv, ["accession", "family"], fam_rows)

    # Parse all 12 Nipponbare CENH3 & CentO intervals from Shang2023_supplement.xlsx Table S1
    wb = openpyxl.load_workbook(ev_rice / "Shang2023_supplement.xlsx", read_only=True)
    ws = wb["Table S1"]
    ref_rows = []
    for idx, r in enumerate(ws.iter_rows(values_only=True)):
        if idx < 3 or not r[0] or not str(r[0]).startswith("Chr"):
            continue
        ref_rows.append({
            "chrom": str(r[0]).strip(),
            "cenh3_start0": int(r[1]) - 1,
            "cenh3_end0": int(r[2]),
            "cenh3_bp": int(r[3]),
            "cento_start0": int(r[4]) - 1,
            "cento_end0": int(r[5]),
            "cento_bp": int(r[6]),
            "cento_copies": float(r[7]),
        })
    _write_tsv(
        work / "nipponbare_12chr_references.tsv",
        ["chrom", "cenh3_start0", "cenh3_end0", "cenh3_bp", "cento_start0", "cento_end0", "cento_bp", "cento_copies"],
        ref_rows,
    )
    with (work / "truth_cenh3.bed").open("w", encoding="utf-8") as bfh:
        for rr in ref_rows:
            bfh.write(f"Nipponbare/{rr['chrom']}\t{rr['cenh3_start0']}\t{rr['cenh3_end0']}\n")

    lib_recs = ",".join(f"{s}/Chr{c}" for s in ("Nipponbare", "ZS97") for c in range(1, 13))
    if not (work / "run_manifest.json").exists():
        _run_centatom([
            "run",
            "--manifest", str(manifest_path),
            "--outdir", str(work),
            "--window-bp", "20000",
            "--threads", "8",
            "--minimap2", str(MINIMAP2),
            "--library-records", lib_recs,
            "--annotate-lib", str(annot_fa),
            "--annotation-table", str(annot_tsv),
            "--reference-samples", "Nipponbare,T197",
            "--truth-bed", str(work / "truth_cenh3.bed"),
        ])


# ==============================================================================
# 3. SOYBEAN PAN-CENTROMERE & REPOSITIONING (4 accessions x 20 chrs = 80 centromeres)
# ==============================================================================
def run_soybean() -> None:
    work = ANALYSES_ROOT / "soybean_pan20"
    chrom_dir = work / "chroms"
    samples = ["ZH13", "Wm82", "SoyC01", "Jack"]
    manifest_rows = []
    for s in samples:
        src = work / "raw_genomes" / f"{s}.fna.gz"
        manifest_rows.extend(_extract_chromosomes(src, s, chrom_dir, expected_n=20, min_len_bp=30_000_000, pad_zero=True))

    manifest_path = work / "input_manifest.tsv"
    _write_tsv(manifest_path, ["sample", "chrom", "fasta_path", "record"], manifest_rows)

    # Build CentGm annotation FASTA (concatenating 6x copies of short monomers/probes so minimap2 maps cleanly)
    ev_soy = CENTATOM_ROOT / "examples/soybean_pangenome/evidence"
    annot_fa = work / "soybean_known_repeats.fa"
    annot_tsv = work / "soybean_known_families.tsv"
    fam_rows = []
    with annot_fa.open("w", encoding="utf-8") as out_fa:
        # Monomers (91 bp, 92 bp) repeated 8x so ~730 bp template aligns reliably
        cur_id, cur_seq = "", []
        for line in (ev_soy / "CentGm_monomers.fa").read_text(encoding="utf-8").splitlines() + [">END"]:
            if line.startswith(">"):
                if cur_id:
                    s_cat = "".join(cur_seq) * 8
                    rec_name = f"{cur_id}_multimer"
                    out_fa.write(f">{rec_name}\n{s_cat}\n")
                    fam_rows.append({"accession": rec_name, "family": cur_id})
                cur_id = line[1:].strip().split()[0]
                cur_seq = []
            else:
                cur_seq.append(line.strip())
    _write_tsv(annot_tsv, ["accession", "family"], fam_rows)

    lib_recs = ",".join(
        [f"ZH13/Chr{c:02d}" for c in range(1, 21)] + ["Wm82/Chr09", "Wm82/Chr18", "SoyC01/Chr08"]
    )
    if not (work / "run_manifest.json").exists():
        _run_centatom([
            "run",
            "--manifest", str(manifest_path),
            "--outdir", str(work),
            "--window-bp", "20000",
            "--threads", "8",
            "--minimap2", str(MINIMAP2),
            "--library-records", lib_recs,
            "--annotate-lib", str(annot_fa),
            "--annotation-table", str(annot_tsv),
            "--reference-samples", "ZH13",
        ])

    # Fixed-locus atomization + exact CentGm FISH probe scan across Repositioned ENCs vs Retained Satellite Arrays!
    enc_loci = [
        # (locus_id, sample, chrom, start0, end0, role)
        ("ZH13_Chr08_native_CENH3", "ZH13", "Chr08", 29_100_000, 30_500_000, "Native CENH3 + CentGm"),
        ("SoyC01_Chr08_retained_CentGm", "SoyC01", "Chr08", 29_300_000, 31_360_000, "Retained paleocentromere array"),
        ("SoyC01_Chr08_ENC_CENH3", "SoyC01", "Chr08", 25_400_000, 26_800_000, "Relocated ENC (3.7 Mb shift)"),
        ("ZH13_Chr09_ENC_CENH3", "ZH13", "Chr09", 23_050_000, 24_050_000, "Relocated ENC (left of CentGm)"),
        ("ZH13_Chr09_retained_CentGm", "ZH13", "Chr09", 24_050_000, 25_850_000, "Adjacent retained CentGm"),
        ("Wm82_Chr09_partial_CENH3", "Wm82", "Chr09", 23_600_000, 24_750_000, "Partially shifted CENH3"),
        ("ZH13_Chr18_retained_CentGm", "ZH13", "Chr18", 32_500_000, 33_550_000, "Retained paleocentromere array"),
        ("ZH13_Chr18_ENC_CENH3", "ZH13", "Chr18", 33_550_000, 35_050_000, "Relocated ENC (right of CentGm)"),
        ("Wm82_Chr18_retained_CentGm", "Wm82", "Chr18", 32_950_000, 34_000_000, "Retained paleocentromere array"),
        ("Wm82_Chr18_ENC_CENH3", "Wm82", "Chr18", 34_050_000, 35_650_000, "Relocated ENC (right of CentGm)"),
        ("ZH13_Chr13_native_CENH3", "ZH13", "Chr13", 5_550_000, 6_450_000, "Native CENH3 + CentGm"),
        ("Wm82_Chr13_ENC_CENH3", "Wm82", "Chr13", 3_350_000, 4_650_000, "Relocated ENC (2.2 Mb shift)"),
        ("Wm82_Chr13_retained_CentGm", "Wm82", "Chr13", 5_700_000, 6_150_000, "Retained paleocentromere array"),
    ]
    enc_manifest = work / "enc_loci_manifest.tsv"
    enc_rows = []
    for lid, s, ch, s0, e0, role in enc_loci:
        fa_p = chrom_dir / f"{s}_{ch}.fa"
        # Check chromosome length so end0 never exceeds sequence length
        seq_len = sum(len(line.strip()) for line in fa_p.open() if not line.startswith(">"))
        enc_rows.append({
            "sample": lid,
            "chrom": ch,
            "fasta_path": str(fa_p),
            "record": ch,
            "start0": str(min(s0, seq_len - 100_000)),
            "end0": str(min(e0, seq_len)),
            "role": role,
            "accession": s,
        })
    _write_tsv(enc_manifest, ["sample", "chrom", "fasta_path", "record", "start0", "end0"], enc_rows)

    enc_atom_dir = work / "enc_atomize"
    if not (enc_atom_dir / "atomize_summary.tsv").exists():
        _run_centatom([
            "atomize",
            "--manifest", str(enc_manifest),
            "--lib", str(work / "build-lib/centatom_lib.fa"),
            "--lib-meta", str(work / "build-lib/centatom_lib_meta.tsv"),
            "--outdir", str(enc_atom_dir),
            "--threads", "8",
            "--minimap2", str(MINIMAP2),
        ])

    # Also count exact FISH probe occurrences (CentGm91, CentGm92, CentGm413, CentGm273, CentGm444) in each ENC/retained locus
    probes = {}
    pid = ""
    for line in (ev_soy / "CentGm_FISH_probes.fa").read_text().splitlines():
        if line.startswith(">"):
            pid = line[1:].strip()
        elif pid:
            probes[pid] = line.strip().upper()
    rc_trans = str.maketrans("ACGT", "TGCA")

    atom_sum = pd.read_csv(enc_atom_dir / "atomize_summary.tsv", sep="\t").set_index("sample")
    summary_enc = []
    for er in enc_rows:
        lid = er["sample"]
        fa_p = Path(er["fasta_path"])
        seq = "".join(line.strip() for line in fa_p.open() if not line.startswith(">")).upper()
        s0, e0 = int(er["start0"]), int(er["end0"])
        sub_seq = seq[s0:e0]
        probe_hits = {}
        for pname, pseq in probes.items():
            rc_seq = pseq.translate(rc_trans)[::-1]
            probe_hits[f"{pname}_hits"] = sub_seq.count(pseq) + sub_seq.count(rc_seq)

        ats = pd.read_csv(enc_atom_dir / f"atoms/{lid}_{er['chrom']}.atoms.tsv.gz", sep="\t")
        sat_bp = int(ats[ats["channel"] == "SAT"]["bp"].sum()) if len(ats) else 0
        rep_bp = int(ats[ats["channel"] == "REP"]["bp"].sum()) if len(ats) else 0
        med_sat_djc = float(ats[ats["channel"] == "SAT"]["div_jc"].median()) if sat_bp > 0 else np.nan
        med_rep_djc = float(ats[ats["channel"] == "REP"]["div_jc"].median()) if rep_bp > 0 else np.nan
        span_bp = e0 - s0
        summary_enc.append({
            "locus_id": lid,
            "accession": er["accession"],
            "chrom": er["chrom"],
            "start0": s0,
            "end0": e0,
            "span_bp": span_bp,
            "role": er["role"],
            "SAT_bp": sat_bp,
            "REP_bp": rep_bp,
            "SAT_pct": round(100.0 * sat_bp / span_bp, 2),
            "REP_pct": round(100.0 * rep_bp / span_bp, 2),
            "median_SAT_dJC": round(med_sat_djc, 4) if not np.isnan(med_sat_djc) else "",
            "median_REP_dJC": round(med_rep_djc, 4) if not np.isnan(med_rep_djc) else "",
            **probe_hits,
        })
    _write_tsv(work / "enc_vs_retained_summary.tsv", list(summary_enc[0].keys()), summary_enc)
    print("Soybean 80-chromosome pan-centromere & ENC analysis complete!", flush=True)


def main() -> None:
    run_arabidopsis()
    run_rice()
    run_soybean()
    print("ALL THREE EXPANDED PANGENOME ANALYSES COMPLETED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
