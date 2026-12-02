#!/usr/bin/env python3
"""Generate a deterministic, self-contained 3-accession centromere panel for Quickstart testing.

Each 800 kb synthetic chromosome contains:
  - Flanking single-copy chromosome arms;
  - A 40 kb (GAA)n microsatellite tract on the short arm (testing SSR rejection);
  - A centromeric 178 bp tandem satellite array punctuated by nested 5 kb
    centromeric retrotransposon (CR) insertions at accession-specific copy
    numbers and sequence divergence levels.
"""

from __future__ import annotations

import gzip
from pathlib import Path
import numpy as np


OUT_DIR = Path(__file__).resolve().parent / "data"


def _mutate(seq: np.ndarray, rate: float, rng: np.random.Generator, bases: np.ndarray) -> np.ndarray:
    out = seq.copy()
    n_mut = int(round(len(out) * rate))
    if n_mut > 0:
        idx = rng.choice(len(out), size=n_mut, replace=False)
        out[idx] = rng.choice(bases, size=n_mut)
    return out


def _write_fasta_gz(path: Path, header: str, seq_bytes: bytes) -> None:
    with gzip.open(path, "wt", encoding="ascii", compresslevel=9) as fh:
        fh.write(f">{header}\n")
        text = seq_bytes.decode("ascii")
        for i in range(0, len(text), 80):
            fh.write(text[i : i + 80] + "\n")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261202)
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)

    sat_monomer = rng.choice(bases, size=178)
    cr_template = rng.choice(bases, size=5000)
    ssr_block = np.resize(np.frombuffer(b"GAA", dtype=np.uint8), 40_000)

    specs = [
        # (sample, total_bp, core_start, core_end, sat_div, cr_offsets_in_core, cr_div)
        ("accA", 800_000, 240_000, 560_000, 0.012, [45_000, 115_000, 195_000, 265_000], 0.008),
        ("accB", 840_000, 260_000, 620_000, 0.022, [40_000, 105_000, 175_000, 245_000, 310_000], 0.018),
        ("accC", 760_000, 240_000, 500_000, 0.038, [65_000, 175_000], 0.035),
    ]

    manifest_lines = ["sample\tchrom\tfasta_path\trecord\n"]
    truth_lines = []

    for sample, total_bp, c_start, c_end, sat_div, cr_offsets, cr_div in specs:
        chrom_seq = rng.choice(bases, size=total_bp)
        # Short-arm microsatellite island (60 kb - 100 kb)
        chrom_seq[60_000:100_000] = _mutate(ssr_block, 0.01, rng, bases)

        # Tandem 178 bp satellite array across [c_start, c_end)
        core_len = c_end - c_start
        n_units = (core_len // 178) + 2
        sat_array = np.concatenate([_mutate(sat_monomer, sat_div, rng, bases) for _ in range(n_units)])[:core_len]

        # Splice nested 5 kb centromeric retrotransposons into the satellite array
        core_parts = []
        cursor = 0
        for offset in cr_offsets:
            core_parts.append(sat_array[cursor:offset])
            core_parts.append(_mutate(cr_template, cr_div, rng, bases))
            cursor = offset + len(cr_template)
        core_parts.append(sat_array[cursor:])
        core_final = np.concatenate(core_parts)[:core_len]

        chrom_seq[c_start:c_end] = core_final
        fa_name = f"{sample}_Chr1.fa.gz"
        _write_fasta_gz(OUT_DIR / fa_name, "Chr1", chrom_seq.tobytes())
        manifest_lines.append(f"{sample}\tChr1\tdata/{fa_name}\tChr1\n")
        truth_lines.append(f"{sample}/Chr1\t{c_start}\t{c_end}\treference_core\n")

    root = OUT_DIR.parent
    (root / "panel.tsv").write_text("".join(manifest_lines), encoding="utf-8")
    (root / "truth_centromeres.bed").write_text("".join(truth_lines), encoding="utf-8")
    ref_fa = root / "known_repeats.fa"
    ref_fa.write_text(
        f">CR1_demo classif=LTR/CRM\n{cr_template.tobytes().decode('ascii')}\n",
        encoding="utf-8",
    )
    print(f"Generated Quickstart dataset in {root}")


if __name__ == "__main__":
    main()
