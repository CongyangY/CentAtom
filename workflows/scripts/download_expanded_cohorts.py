"""Download SHA256-logged public assemblies for expanded Arabidopsis, Rice, and Soybean pangenomes."""

from __future__ import annotations

import hashlib
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

WORKFLOW_ROOT = Path(os.environ.get("CENTATOM_WORKFLOW_ROOT", Path(__file__).resolve().parents[1]))
ANALYSES_ROOT = WORKFLOW_ROOT / "analyses"

DOWNLOAD_JOBS = [
    # 1. Arabidopsis (Col-CEN v1.2 + 7 PRJEB55353 assemblies = 8 accessions x 5 chromosomes = 40 chromosomes)
    ("arabidopsis_pan5", "Col-0", "Col-CEN_v1.2",
     "https://github.com/schatzlab/Col-CEN/raw/main/v1.2/Col-CEN_v1.2.fasta.gz"),
    ("arabidopsis_pan5", "Ler-0", "GCA_946406525.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/406/525/GCA_946406525.1_Ler-0.7213.PacbioHiFiAssembly/GCA_946406525.1_Ler-0.7213.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "Cvi-0", "GCA_946414125.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/414/125/GCA_946414125.1_Cvi-0.6911.PacbioHiFiAssembly/GCA_946414125.1_Cvi-0.6911.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "Tanz-1", "GCA_946409825.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/409/825/GCA_946409825.1_Tanz-1.10024.PacbioHiFiAssembly/GCA_946409825.1_Tanz-1.10024.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "Rabacal-1", "GCA_946406895.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/406/895/GCA_946406895.1_Rabacal-1.22005.PacbioHiFiAssembly/GCA_946406895.1_Rabacal-1.22005.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "IP-Cat-0", "GCA_946414305.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/414/305/GCA_946414305.1_IP-Cat-0.9832.PacbioHiFiAssembly/GCA_946414305.1_IP-Cat-0.9832.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "BARA-C-5", "GCA_946404385.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/404/385/GCA_946404385.1_BARA-C-5.PacbioHiFiAssembly/GCA_946404385.1_BARA-C-5.PacbioHiFiAssembly_genomic.fna.gz"),
    ("arabidopsis_pan5", "BANI-C-12", "GCA_946406595.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/946/406/595/GCA_946406595.1_BANI-C-12.PacbioHiFiAssembly/GCA_946406595.1_BANI-C-12.PacbioHiFiAssembly_genomic.fna.gz"),

    # 2. Rice gapless T2T pangenome (6 accessions x 12 chromosomes = 72 chromosomes)
    ("rice_pan12", "Nipponbare", "GCA_034140825.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/034/140/825/GCA_034140825.1_AGIS1.0/GCA_034140825.1_AGIS1.0_genomic.fna.gz"),
    ("rice_pan12", "T197", "GCA_052759605.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/052/759/605/GCA_052759605.1_rice_kato_T2T/GCA_052759605.1_rice_kato_T2T_genomic.fna.gz"),
    ("rice_pan12", "ZS97", "GCA_001623345.3",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/623/345/GCA_001623345.3_ZS97RS3/GCA_001623345.3_ZS97RS3_genomic.fna.gz"),
    ("rice_pan12", "MH63", "GCA_016134885.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/016/134/885/GCA_016134885.1_ASM1613488v1/GCA_016134885.1_ASM1613488v1_genomic.fna.gz"),
    ("rice_pan12", "ZH8015", "GCA_034818605.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/034/818/605/GCA_034818605.1_ASM3481860v1/GCA_034818605.1_ASM3481860v1_genomic.fna.gz"),
    ("rice_pan12", "93-11", "GCA_052000235.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/052/000/235/GCA_052000235.1_ASM5200023v1/GCA_052000235.1_ASM5200023v1_genomic.fna.gz"),

    # 3. Soybean complete 20-chromosome T2T / pan-centromere (4 accessions x 20 chromosomes = 80 chromosomes)
    ("soybean_pan20", "ZH13", "Zh13_IGA1005.gnm1",
     "https://data.soybase.org/Glycine/max/genomes/Zh13_IGA1005.gnm1.FRXQ/glyma.Zh13_IGA1005.gnm1.FRXQ.genome_main.fna.gz"),
    ("soybean_pan20", "Wm82", "GCA_030864155.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/030/864/155/GCA_030864155.1_ASM3086415v1/GCA_030864155.1_ASM3086415v1_genomic.fna.gz"),
    ("soybean_pan20", "SoyC01", "XuDouNo_1.gnm1",
     "https://data.soybase.org/Glycine/max/genomes/XuDouNo_1.gnm1.0GWH/glyma.XuDouNo_1.gnm1.0GWH.genome_main.fna.gz"),
    ("soybean_pan20", "Jack", "GCA_033623075.1",
     "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/033/623/075/GCA_033623075.1_Gmax-GtJack-RS1/GCA_033623075.1_Gmax-GtJack-RS1_genomic.fna.gz"),
]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(4 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _download_one(job: tuple[str, str, str, str]) -> dict[str, str]:
    cohort, sample, accession, url = job
    raw_dir = ANALYSES_ROOT / cohort / "raw_genomes"
    raw_dir.mkdir(parents=True, exist_ok=True)
    dest = raw_dir / f"{sample}.fna.gz"

    if not dest.exists() or dest.stat().st_size < 1_000_000:
        tmp = raw_dir / f"{sample}.fna.gz.part"
        last_err = ""
        for attempt in range(1, 20):
            cmd = [
                "curl", "-sS", "-L", "--fail",
                "-C", "-",
                "--connect-timeout", "20", "--max-time", "600",
                "-o", str(tmp), url,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode == 0 and tmp.exists():
                chk = subprocess.run(["gzip", "-t", str(tmp)], capture_output=True, text=True)
                if chk.returncode == 0:
                    tmp.rename(dest)
                    break
                else:
                    # Corrupted gzip tail; discard and restart cleanly
                    last_err = f"gzip -t failed: {chk.stderr.strip()}"
                    tmp.unlink(missing_ok=True)
            else:
                last_err = res.stderr.strip()
                cur_mb = tmp.stat().st_size / 1e6 if tmp.exists() else 0.0
                print(f"[Retry {attempt}/19] {sample}: {cur_mb:.1f} MB downloaded ({last_err})", flush=True)
        if not dest.exists():
            raise RuntimeError(f"Failed downloading {sample} after retries: {last_err}")

    size_b = dest.stat().st_size
    digest = _sha256_file(dest)
    print(f"[OK] {cohort:16s} | {sample:12s} | {size_b/1e6:7.1f} MB | sha256={digest[:12]}...", flush=True)
    return {
        "cohort": cohort,
        "sample": sample,
        "accession": accession,
        "url": url,
        "local_path": str(dest),
        "bytes": str(size_b),
        "sha256": digest,
        "utc": datetime.now(timezone.utc).isoformat(),
    }


def main() -> None:
    rows = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = {pool.submit(_download_one, j): j for j in DOWNLOAD_JOBS}
        for fut in as_completed(futs):
            rows.append(fut.result())

    rows.sort(key=lambda r: (r["cohort"], r["sample"]))
    out_tsv = ANALYSES_ROOT / "download_receipts_expanded.tsv"
    cols = ["cohort", "sample", "accession", "url", "local_path", "bytes", "sha256", "utc"]
    with out_tsv.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in cols) + "\n")
    print(f"All {len(rows)} genomes downloaded and verified -> {out_tsv}")


if __name__ == "__main__":
    main()
