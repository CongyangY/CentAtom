"""Generate Supplementary Tables S1-S9 (combined workbook + individual .xlsx files).

Strict formatting contract:
- Font: Times New Roman, size 12 (小四) on EVERY populated cell.
- Bold: Row 1 (Table Title) and the column header row(s) only.
- Clean academic borders (thin top/bottom rules on headers and bottom rule on final row).
"""

from __future__ import annotations

import sys
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from style_utils import CENTATOM_ROOT, MANUSCRIPT_ROOT, TABLE_DIR

ANALYSES_ROOT = MANUSCRIPT_ROOT / "analyses"

FONT_BODY = Font(name="Times New Roman", size=12, bold=False, color="000000")
FONT_BOLD = Font(name="Times New Roman", size=12, bold=True, color="000000")
THIN_SIDE = Side(style="thin", color="000000")
BORDER_HEADER = Border(top=THIN_SIDE, bottom=THIN_SIDE)
BORDER_BOTTOM = Border(bottom=THIN_SIDE)


def _format_cell_value(val):
    if pd.isna(val):
        return ""
    if isinstance(val, (int,)):
        return int(val)
    if isinstance(val, float):
        if abs(val - round(val)) < 1e-9 and abs(val) > 100:
            return int(round(val))
        return round(float(val), 4)
    return val


def write_sheet_sections(ws, title: str, subtitle: str, sections: list[tuple[str | None, pd.DataFrame]]) -> None:
    ws.views.sheetView[0].showGridLines = True

    r_idx = 1
    c_title = ws.cell(row=r_idx, column=1, value=title)
    c_title.font = FONT_BOLD
    c_title.alignment = Alignment(horizontal="left", vertical="center")
    r_idx += 1

    if subtitle:
        c_sub = ws.cell(row=r_idx, column=1, value=subtitle)
        c_sub.font = FONT_BODY
        c_sub.alignment = Alignment(horizontal="left", vertical="center")
        r_idx += 1

    r_idx += 1

    max_col_widths: dict[int, int] = {}

    for sec_title, df in sections:
        if sec_title:
            c_sec = ws.cell(row=r_idx, column=1, value=sec_title)
            c_sec.font = FONT_BOLD
            c_sec.alignment = Alignment(horizontal="left", vertical="center")
            r_idx += 1

        cols = list(df.columns)
        for col_i, col_name in enumerate(cols, start=1):
            cell = ws.cell(row=r_idx, column=col_i, value=str(col_name))
            cell.font = FONT_BOLD
            cell.border = BORDER_HEADER
            cell.alignment = Alignment(horizontal="center", vertical="center")
            max_col_widths[col_i] = max(max_col_widths.get(col_i, 8), len(str(col_name)) + 4)
        r_idx += 1

        n_rows = len(df)
        for row_offset, (_, row) in enumerate(df.iterrows()):
            is_last = (row_offset == n_rows - 1)
            for col_i, col_name in enumerate(cols, start=1):
                val = _format_cell_value(row[col_name])
                cell = ws.cell(row=r_idx, column=col_i, value=val)
                cell.font = FONT_BODY
                if is_last:
                    cell.border = BORDER_BOTTOM
                horiz = "right" if isinstance(val, (int, float)) and not isinstance(val, bool) else "left"
                cell.alignment = Alignment(horizontal=horiz, vertical="center")
                max_col_widths[col_i] = max(max_col_widths.get(col_i, 8), min(len(str(val)) + 3, 44))
            r_idx += 1

        r_idx += 1

    for col_i, width in max_col_widths.items():
        ws.column_dimensions[get_column_letter(col_i)].width = max(width, 12)


def build_all_tables() -> list[tuple[str, str, str, str, list[tuple[str | None, pd.DataFrame]]]]:
    tables = []

    # Table S1: Genome assemblies, SHA256 receipts, and reference annotations
    panel27 = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/panel.tsv", sep="\t")
    uncropped_rc = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/uncropped/input_receipts.tsv", sep="\t")
    exp_rc = pd.read_csv(ANALYSES_ROOT / "download_receipts_expanded.tsv", sep="\t")
    wheat_all14 = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/input_manifest.tsv", sep="\t")
    wheat_summary = (
        wheat_all14.groupby("sample", sort=False)
        .agg(chromosomes=("chrom", "count"), source_fasta=("fasta_path", "first"))
        .reset_index()
    )
    tables.append((
        "Table S1",
        "Table_S1_Datasets_and_References.xlsx",
        "Supplementary Table S1. Genome assemblies, SHA256 verification receipts, and centromere reference annotations across human, Arabidopsis, rice, tetraploid wheat, and soybean.",
        "Coordinates are zero-based half-open in the respective FASTA records.",
        [
            ("Part A. Expanded pangenome assembly SHA256 verification receipts (Arabidopsis, Rice T2T, and Soybean)", exp_rc),
            ("Part B. Shared 27-sequence peer benchmark panel and SHA256 receipts", panel27),
            ("Part C. Uncropped full-length chromosome verification receipts (CHM13 chrX and Kronos 2A)", uncropped_rc),
            ("Part D. Tetraploid wheat 12-accession pan-centromere input summary (168 chromosomes)", wheat_summary),
        ],
    ))

    # Table S2: Cross-species composition & channel validation (cited in Result 1 with Supplementary Fig. S1)
    cs = pd.read_csv(CENTATOM_ROOT / "examples/cross_species_synthesis/cross_species_summary.tsv", sep="\t")
    cv = pd.read_csv(CENTATOM_ROOT / "examples/cross_species_synthesis/channel_validation.tsv", sep="\t")
    cv5 = cv[cv["version"] == "0.5.0"]
    tables.append((
        "Table S2",
        "Table_S2_CrossSpecies_Composition_and_Gradients.xlsx",
        "Supplementary Table S2. Cross-species centromere repeat composition, template divergence gradients, and independent repeat-family channel validation.",
        "Channel validation compares unsupervised SAT and REP assignments against curated reference repeat intervals.",
        [
            ("Part A. Cohort-level centromere architecture and center-edge dJC contrast", cs),
            ("Part B. Independent homology and GFF overlap validation", cv5),
        ],
    ))

    # Table S3: Localization ablation (173 panel) & 42 uncropped chromosomes (cited in Result 1 with Fig. S2 and Result 2 with Fig. S4)
    bs = pd.read_csv(CENTATOM_ROOT / "benchmarks/localization_benchmark/benchmark_summary.tsv", sep="\t")
    bs_all = bs[bs["chrom"] == "ALL"][[
        "dataset", "method", "n_centromeres", "n_called", "AUROC", "AUPRC",
        "FPR_at_90_TPR", "Point_Biserial_r", "Spearman_rho", "IoU",
        "Rel_Boundary_Error_pct", "Frac_le_5pct", "Frac_le_10pct", "Peak_in_Truth_rate", "Runtime_sec",
    ]]
    wc42 = pd.read_csv(CENTATOM_ROOT / "benchmarks/whole_chrom_benchmark/whole_chromosome_per_sequence.tsv", sep="\t")
    wc42_cols = [
        "species", "sample", "chrom", "split", "length_bp", "truth_start0", "truth_end0",
        "coarse_locator", "selected_mode", "refined_start0", "refined_end0",
        "stage1_peak_in_truth", "candidate_contains_truth", "peak_in_truth",
        "final_iou", "relative_boundary_error_pct", "runtime_sec",
    ]
    tables.append((
        "Table S3",
        "Table_S3_Localization_Ablation_173_and_42Panel.xlsx",
        "Supplementary Table S3. CentAtom localization component ablation across 173 centromeres and uncropped whole-chromosome evaluation across 42 chromosomes.",
        "Wheat calibration (n = 24) fixed parameters prior to frozen evaluation on held-out wheat (n = 144) and Arabidopsis Col-CEN (n = 5).",
        [
            ("Part A. 173-sequence localization ablation summary (CentAtom versions and single-signal baselines)", bs_all),
            ("Part B. 42 complete uncropped chromosome localization metrics", wc42[wc42_cols]),
        ],
    ))

    # Table S4: Uncropped whole-chromosome 6-tool benchmark (cited in Result 2 with Fig. 2)
    wc_peer = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_per_sequence.tsv", sep="\t")
    wc_peer_cols = [
        "Tool", "Species", "Sequence_ID", "Input_Context", "Sequence_bp", "Truth",
        "Truth_Start0", "Truth_End0", "Run_Status", "Accuracy_Status",
        "Called_Start0", "Called_End0", "Candidates", "IoU", "Rel_Boundary_Error_pct",
        "Truth_Recall", "Precision", "F1_bp", "Best_Candidate_IoU", "Candidate_Union_IoU",
        "Wall_Time_sec", "CPU_User_Sys_sec", "Peak_RSS_MB", "Sec_per_100Mb",
    ]
    wc_paired = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_paired.tsv", sep="\t")
    wc_paired_cols = [
        "Tool", "Species", "Whole_ID", "Crop_Sequence_bp", "Whole_Sequence_bp",
        "Crop_Run_Status", "Whole_Run_Status", "Crop_IoU", "Whole_IoU", "Delta_IoU",
        "Crop_Candidates", "Whole_Candidates", "Crop_Wall_Time_sec", "Whole_Wall_Time_sec",
        "Crop_Peak_RSS_MB", "Whole_Peak_RSS_MB",
    ]
    wc_timing = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/whole_chrom_peer_timing.tsv", sep="\t")
    wc_timing_cols = [
        "Tool", "Species", "Sequence_ID", "Input_bp", "Status",
        "Wall_Time_sec", "CPU_User_Sys_sec", "Peak_RSS_MB", "Sec_per_100Mb",
        "Threads_Configured", "Tool_Version", "Timeout_sec", "Host",
    ]
    tables.append((
        "Table S4",
        "Table_S4_Uncropped_WholeChrom_Peer_Benchmark.xlsx",
        "Supplementary Table S4. Uncropped full-length chromosome six-tool head-to-head benchmark (32.5–803.5 Mb, single-worker protocol).",
        "Single-worker measurements pinned to dedicated physical cores with a 43,200 s (12 h) wall-time cap and uncapped memory.",
        [
            ("Part A. Uncropped full-chromosome accuracy across five species (36 reference rows)", wc_peer[wc_peer_cols]),
            ("Part B. Paired cropped (±5 Mb) versus full-length chromosome comparisons (12 rows)", wc_paired[wc_paired_cols]),
            ("Part C. Complete 30-run controlled single-worker runtime and Peak RSS ledger", wc_timing[wc_timing_cols]),
        ],
    ))

    # Table S5: Shared 27-sequence peer panel + controlled & multi-worker timing (cited in Result 2 with Supplementary Fig. S3)
    ps27 = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/peer_benchmark_per_sequence.tsv", sep="\t")
    ps27_cols = [
        "Tool", "Species", "Sequence_ID", "Sample", "Chromosome", "Sequence_bp",
        "Truth", "Truth_Start0", "Truth_End0", "Run_Status", "Call_Type",
        "Called_Start0", "Called_End0", "Candidates", "IoU", "Rel_Boundary_Error_pct",
        "Best_Candidate_IoU", "Candidate_Union_IoU",
    ]
    ps27_sum = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/peer_benchmark_summary.tsv", sep="\t")
    ps27_sum_cols = [
        "Truth_Group", "Tool", "N_panel", "N_completed", "N_interval", "N_point",
        "Call_Rate", "Mean_IoU", "Median_IoU", "Mean_Rel_Boundary_Error_pct",
        "Mean_Best_Candidate_IoU", "Mean_Candidate_Union_IoU",
    ]
    ct = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/controlled_timing.tsv", sep="\t")
    ct_cols = [
        "Tool", "Species", "Sequence_ID", "Input_bp", "Status",
        "Wall_Time_sec", "CPU_User_Sys_sec", "Peak_RSS_MB", "Sec_per_100Mb",
        "Threads_Configured", "Tool_Version", "Timeout_sec",
    ]
    mw_rt = pd.read_csv(CENTATOM_ROOT / "benchmarks/peer_benchmark/peer_benchmark_runtimes.tsv", sep="\t")
    tables.append((
        "Table S5",
        "Table_S5_Shared27_Peer_Panel_and_Provenance.xlsx",
        "Supplementary Table S5. Shared 27-sequence multi-species peer predictor benchmark, controlled single-worker timing, and default multi-worker throughput.",
        "All peer tools were executed strictly in FASTA-only mode without external repeat libraries or gene annotations.",
        [
            ("Part A. Group-level summary across six reference groups", ps27_sum[ps27_sum_cols]),
            ("Part B. Per-sequence predictions across all 27 shared inputs", ps27[ps27_cols]),
            ("Part C. Controlled single-worker timing ledger on five species representatives (30/30)", ct[ct_cols]),
            ("Part D. Default multi-worker accuracy-run throughput across the 27-sequence panel", mw_rt),
        ],
    ))

    # Table S6 (Result 3): Expanded 8-Accession x 5-Chromosome Arabidopsis Pan-Centromere (40 centromeres)
    ara40 = pd.read_csv(ANALYSES_ROOT / "arabidopsis_pan5/arabidopsis_40chr_summary.tsv", sep="\t")
    ara_bip = pd.read_csv(ANALYSES_ROOT / "arabidopsis_pan5/arabidopsis_chr4_bipartition.tsv", sep="\t")
    ara_sp = pd.read_csv(ANALYSES_ROOT / "arabidopsis_pan5/arabidopsis_spatial_divergence.tsv", sep="\t")
    tables.append((
        "Table S6",
        "Table_S6_Arabidopsis_40Chr_Pangenome.xlsx",
        "Supplementary Table S6. Expanded Arabidopsis pan-centromere metrics across eight diverse accessions and all five chromosomes (40 centromeres).",
        "Accessions: Col-0, Ler-0, BARA-C-5, IP-Cat-0, Cvi-0, Tanz-1, Rabacal-1, and BANI-C-12 across Chr1–Chr5.",
        [
            ("Part A. 40-chromosome localization, CEN178 recall, 5S rDNA shoulder, and ATHILA base-pair capture", ara40),
            ("Part B. CEN4 left-versus-right CEN178 subfamily bipartition and 5S rDNA mass across eight accessions", ara_bip),
            ("Part C. Channel-resolved center minus edge divergence (dJC) across Chr1–Chr5", ara_sp),
        ],
    ))

    # Table S7 (Result 4): Expanded 6-Accession x 12-Chromosome Gapless Rice T2T Pangenome (72 centromeres)
    rice_dt = pd.read_csv(ANALYSES_ROOT / "rice_pan12/nipponbare_12chr_dual_truth.tsv", sep="\t")
    rice_72 = pd.read_csv(ANALYSES_ROOT / "rice_pan12/rice_72chr_pangenome_summary.tsv", sep="\t")
    rice_c9 = pd.read_csv(ANALYSES_ROOT / "rice_pan12/chr9_guided/atomize/atomize_summary.tsv", sep="\t")
    tables.append((
        "Table S7",
        "Table_S7_Rice_72Chr_T2T_Pangenome.xlsx",
        "Supplementary Table S7. Gapless rice T2T pan-centromere metrics across six japonica and indica assemblies and all 12 chromosomes (72 centromeres).",
        "Accessions: Nipponbare and T197 (japonica); ZS97, MH63, ZH8015, and 93-11 (indica).",
        [
            ("Part A. All 12 Nipponbare chromosomes evaluated against published CentO arrays and CENH3 ChIP-seq domains", rice_dt),
            ("Part B. Complete 72-chromosome pan-rice repeat decomposition summary", rice_72),
            ("Part C. Synteny-guided CEN9 repeat decomposition excluding the terminal 45S rDNA NOR on Nipponbare and ZS97", rice_c9),
        ],
    ))

    # Table S8 (Result 5): Merged Tetraploid Wheat 168-Centromere Pangenome
    w_chr = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/all14_chromosome_summary.tsv", sep="\t")
    w_mantel = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/all14_pangenome_mantel.tsv", sep="\t")
    w_grp = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/domestication_group_turnover.tsv", sep="\t")
    w_core = pd.read_csv(CENTATOM_ROOT / "examples/wheat_12acc_all14/all14_core_summary.tsv", sep="\t")
    tables.append((
        "Table S8",
        "Table_S8_Wheat_168_Pangenome_Centromeres.xlsx",
        "Supplementary Table S8. Tetraploid wheat pan-centromere metrics across 12 accessions (including wild emmer Zavitan) and all 14 chromosomes (168 centromeres).",
        "Mantel tests compare centromere divergence matrices against nuclear gene distances across 66 accession pairs (9,999 permutations).",
        [
            ("Part A. Whole-pangenome equal-weight Mantel correlation against nuclear gene genealogy", w_mantel),
            ("Part B. Domestication group repeat turnover relative to wild emmer reference panel", w_grp),
            ("Part C. Per-chromosome localization, repeat composition, and Mantel coupling (n = 12 per chromosome)", w_chr),
            ("Part D. Complete 168-core physical localization and turnover catalog", w_core),
        ],
    ))

    # Table S9 (Result 6): Expanded 4-Accession x 20-Chromosome Soybean Pan-Centromere (80 centromeres) & ENC Loci
    soy80 = pd.read_csv(ANALYSES_ROOT / "soybean_pan20/soybean_80chr_pangenome_summary.tsv", sep="\t")
    soy_enc = pd.read_csv(ANALYSES_ROOT / "soybean_pan20/enc_vs_retained_summary.tsv", sep="\t")
    tables.append((
        "Table S9",
        "Table_S9_Soybean_80Chr_and_Repositioned_ENCs.xlsx",
        "Supplementary Table S9. Soybean pan-centromere repeat architecture across four 20-chromosome assemblies (80 centromeres) and evolutionary centromere repositioning loci.",
        "Assemblies: ZH13, Wm82, SoyC01, and Jack across Chr01–Chr20, plus 13 native, repositioned ENC, and retained paleocentromere intervals.",
        [
            ("Part A. Sequence composition, divergence, and CentGm FISH probe occurrences across native centromeres, retained paleocentromeres, and repositioned ENCs", soy_enc),
            ("Part B. Complete 80-chromosome pan-soybean physical centromere repeat catalog", soy80),
        ],
    ))

    return tables


def main() -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    # Remove obsolete Table_S* workbooks before writing clean S1-S9 set
    for old_f in TABLE_DIR.glob("*.xlsx"):
        old_f.unlink()

    tables = build_all_tables()

    combined_wb = openpyxl.Workbook()
    default_sheet = combined_wb.active

    for sheet_name, filename, title, subtitle, sections in tables:
        ws_c = combined_wb.create_sheet(title=sheet_name)
        write_sheet_sections(ws_c, title, subtitle, sections)

        indiv_wb = openpyxl.Workbook()
        ws_i = indiv_wb.active
        ws_i.title = sheet_name
        write_sheet_sections(ws_i, title, subtitle, sections)
        indiv_wb.save(TABLE_DIR / filename)

    combined_wb.remove(default_sheet)
    combined_wb.save(TABLE_DIR / "Supplementary_Tables_S1_to_S9.xlsx")
    print(f"Generated combined workbook and {len(tables)} individual Supplementary Tables in {TABLE_DIR}")


if __name__ == "__main__":
    main()
