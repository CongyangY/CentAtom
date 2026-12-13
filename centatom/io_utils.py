"""FASTA, BED, TSV and sequence manifests with 0-based half-open coordinates."""

import csv
import gzip
import os
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


def open_text(path, mode="rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return path.open(mode.replace("t", ""), encoding="utf-8", newline="")


def _fasta_records(path, *, selected=None, lengths_only=False):
    name = None
    sequence = bytearray()
    length = 0
    names = set()
    with Path(path).open("rb") if Path(path).suffix != ".gz" else gzip.open(path, "rb") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if name is not None:
                    if not length:
                        raise ValueError(f"{path}: empty FASTA record {name}")
                    if selected is None or name in selected:
                        value = length if lengths_only else bytes(sequence)
                        sequence.clear()
                        yield name, value
                header = line[1:].split()
                if not header:
                    raise ValueError(f"{path}: empty FASTA identifier")
                name = header[0].decode("utf-8")
                if name in names:
                    raise ValueError(f"{path}: duplicate FASTA record {name}")
                names.add(name)
                length = 0
            elif name is None:
                raise ValueError(f"{path}: sequence before the first FASTA header")
            else:
                line = b"".join(line.split())
                length += len(line)
                if not lengths_only and (selected is None or name in selected):
                    sequence.extend(line.upper())
    if name is None or not length:
        raise ValueError(f"{path}: missing or empty FASTA record")
    if selected is None or name in selected:
        value = length if lengths_only else bytes(sequence)
        sequence.clear()
        yield name, value


def read_fasta(path):
    """Yield (primary identifier, uppercase sequence bytes)."""
    yield from _fasta_records(path)


def write_fasta(records, path):
    with open_text(path, "wt") as handle:
        for name, sequence in records:
            if not name or any(char.isspace() for char in name):
                raise ValueError(f"Invalid FASTA identifier: {name!r}")
            sequence = sequence.decode("ascii") if isinstance(sequence, bytes) else sequence
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def read_tsv(path):
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, fieldnames, rows):
    with open_text(path, "wt") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_bed(path, *, with_extra=False):
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{number}: BED requires at least three columns")
            start, end = map(int, fields[1:3])
            if not fields[0] or not 0 <= start < end:
                raise ValueError(f"{path}:{number}: invalid BED interval")
            interval = fields[0], start, end, fields[3] if len(fields) > 3 else ""
            yield (*interval, fields[4:]) if with_extra else interval


@dataclass(frozen=True)
class SequenceSource:
    sample: str
    chrom: str
    path: Path
    record: str
    start0: int = 0
    end0: int | None = None
    qc_status: str = ""

    @property
    def key(self):
        return f"{self.sample}/{self.chrom}"

    @property
    def name(self):
        return f"{self.sample}_{self.chrom}"


def _validate_sources(sources):
    seen = set()
    for source in sources:
        if any(not name or name in {".", ".."} or any(c.isspace() or c in "/\\" for c in name)
               for name in (source.sample, source.chrom)):
            raise ValueError(f"Invalid sample/chromosome identifiers: {source.key}")
        if source.name in seen:
            raise ValueError(f"Duplicate or ambiguous output identifier: {source.name}")
        if not source.path.is_file():
            raise FileNotFoundError(f"FASTA not found: {source.path}")
        if source.start0 < 0 or (source.end0 is not None and source.end0 <= source.start0):
            raise ValueError(f"{source.key}: invalid sequence interval")
        seen.add(source.name)
    if not sources:
        raise ValueError("At least one sequence source is required")
    return sources


def manifest_sources(path):
    path = Path(path).resolve()
    rows = read_tsv(path)
    required = {"sample", "chrom", "fasta_path"}
    if not rows or not required <= rows[0].keys():
        raise ValueError(f"{path}: manifest requires sample, chrom and fasta_path")
    return _validate_sources([
        SequenceSource(row["sample"], row["chrom"], (path.parent / row["fasta_path"]).resolve(),
                       row.get("record") or "", int(row.get("start0") or 0),
                       int(row["end0"]) if row.get("end0") else None, row.get("qc_status", ""))
        for row in rows
    ])


def fasta_sources(paths, regions_bed=None):
    regions = {}
    if regions_bed:
        for record, start, end, label in read_bed(regions_bed):
            regions.setdefault(record, []).append((start, end, label))
    seen_records = set()
    sources = []
    for path in map(lambda value: Path(value).resolve(), paths):
        sample = path.stem
        if path.suffix == ".gz":
            sample = Path(sample).stem
        for record, length in _fasta_records(path, lengths_only=True):
            seen_records.add(record)
            intervals = regions.get(record, []) if regions_bed else [(0, length, "")]
            for start, end, label in intervals:
                chrom = (label or f"{record}_{start}_{end}") if len(intervals) > 1 else record
                sources.append(SequenceSource(sample, chrom, path, record, start, end))
    missing = regions.keys() - seen_records
    if missing:
        raise ValueError(f"BED records missing from FASTA: {', '.join(sorted(missing))}")
    return _validate_sources(sources)


def portrait_window(s0, s1, c0, c1):
    """Clip a locus portrait to the supplied sequence interval."""
    flank = max(250_000, min(4_500_000, int(0.45 * (c1 - c0))))
    return max(s0, c0 - flank), min(s1, c1 + flank)


def portrait_keys(keys, limit=12):
    keys = sorted(keys, key=lambda k: (k[1], k[0]))
    if len(keys) <= limit:
        return keys
    first = {}
    for key in keys:
        first.setdefault(key[1], key)
    return list(first.values())[:limit]


def load_sequences(sources, sequence_cache=None):
    """Yield sequence intervals in request order within each FASTA."""
    if sequence_cache is not None:
        for source in sources:
            start, window = sequence_cache[source.sample, source.chrom]
            a, b = source.start0 - start, source.end0 - start
            if not 0 <= a < b <= len(window):
                raise ValueError(f"{source.key}: interval is outside the cached window")
            yield source, window[a:b]
        return
    groups = {}
    for source in sources:
        groups.setdefault(source.path, []).append(source)
    for path, requests in groups.items():
        names = ({name for name, _ in _fasta_records(path, lengths_only=True)}
                 if any(not source.record for source in requests) else set())
        only_record = next(iter(names)) if len(names) == 1 else ""
        selected = [source.record or next((name for name in (source.name, source.chrom) if name in names), only_record)
                    for source in requests]
        remaining = Counter(selected)
        incoming = iter(_fasta_records(path, selected=remaining))
        records = {}
        for source, record in zip(requests, selected):
            if not record:
                raise ValueError(f"{source.key}: FASTA record is ambiguous in {path}")
            while record not in records:
                entry = next(incoming, None)
                if entry is None:
                    break
                name, sequence = entry
                records[name] = sequence
            if record not in records:
                raise ValueError(f"{source.key}: FASTA record {record!r} missing or ambiguous in {path}")
            sequence = records[record]
            end = len(sequence) if source.end0 is None else source.end0
            if not source.start0 < end <= len(sequence):
                raise ValueError(f"{source.key}: interval is outside {record} (length {len(sequence)})")
            real_source = SequenceSource(source.sample, source.chrom, path, record, source.start0, end, source.qc_status)
            remaining[record] -= 1
            if not remaining[record]:
                del records[record]
            yield real_source, sequence[source.start0:end]


def _bundled_minimap2_candidates():
    names = ("minimap2.exe", "minimap2") if os.name == "nt" else ("minimap2", "minimap2.exe")
    roots = []
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        roots.extend([Path(meipass) / "bin", Path(meipass)])
    if getattr(sys, "executable", None):
        exe_dir = Path(sys.executable).resolve().parent
        roots.extend([exe_dir / "bin", exe_dir])
    pkg_dir = Path(__file__).resolve().parent
    roots.extend([pkg_dir / "bin", pkg_dir.parent / "bin"])
    seen = set()
    for root in roots:
        for name in names:
            candidate = root / name
            if candidate not in seen:
                seen.add(candidate)
                yield candidate


def _is_executable_file(path):
    path = Path(path)
    if not path.is_file():
        return False
    return True if os.name == "nt" else os.access(path, os.X_OK)


def resolve_minimap2(executable=None):
    if executable is not None:
        target = str(executable)
        found = shutil.which(target)
        if found is None and _is_executable_file(target):
            found = str(Path(target).resolve())
    elif os.environ.get("MINIMAP2"):
        env_target = os.environ["MINIMAP2"]
        found = shutil.which(env_target)
        if found is None and _is_executable_file(env_target):
            found = str(Path(env_target).resolve())
    else:
        found = None
        for candidate in _bundled_minimap2_candidates():
            if _is_executable_file(candidate):
                found = str(candidate.resolve())
                break
        if found is None:
            found = shutil.which("minimap2") or (shutil.which("minimap2.exe") if os.name == "nt" else None)
    if not found:
        raise FileNotFoundError(
            f"minimap2 executable not found ({executable or 'bundled bin/ or PATH'}). "
            "Install minimap2 (e.g. 'conda install -c bioconda minimap2'), place minimap2(.exe) in 'bin/', "
            "or pass '--minimap2 /path/to/minimap2'."
        )
    return found


def check_minimap2_status(executable=None):
    """Return (resolved_path_or_None, version_string) without raising."""
    try:
        resolved = resolve_minimap2(executable)
    except FileNotFoundError:
        return None, ""
    try:
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
        proc = subprocess.run(
            [resolved, "--version"],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=5,
            check=False,
            creationflags=flags,
        )
        version = (proc.stdout or proc.stderr or "").strip().splitlines()[0] if (proc.stdout or proc.stderr) else ""
    except OSError:
        version = ""
    return resolved, version
