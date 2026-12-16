"""FASTA, BED, TSV and sequence manifests with 0-based half-open coordinates."""

import csv
import gzip
import math
import os
import re
import shutil
import subprocess
import sys
from bisect import bisect_left, bisect_right
from collections import Counter, deque
from dataclasses import dataclass, replace
from functools import lru_cache
from io import BytesIO
from pathlib import Path
from typing import NamedTuple

from ._cache import cache_dirs, cache_name, file_stamp, read_json, write_json


def open_text(path, mode="rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return path.open(mode.replace("t", ""), encoding="utf-8", newline="")


_FASTA_CHUNK = 16 * 1024 * 1024
_UPPER_TABLE = bytes(range(256)).upper()
_FASTA_SPACE = b" \t\r\n\v\f"


class _FastaEntry(NamedTuple):
    name: str
    length: int
    offset: int
    end: int
    line_bases: int = 0
    line_bytes: int = 0
    stride: int = 0
    checkpoints: tuple = ()


def _fasta_blocks(handle):
    """Yield (byte offset, is_header, bytes) without iterating over sequence lines."""
    at_bol = True
    while data := handle.read(_FASTA_CHUNK):
        base = handle.tell() - len(data)
        start = 0
        marker = data.find(b">")
        while marker >= 0:
            line = data.rfind(b"\n", 0, marker) + 1
            # The original parser strips leading whitespace from each line.
            if (line or at_bol) and (line == marker or data[line:marker].isspace()):
                if start < marker:
                    yield base + start, False, data[start:marker]
                newline = data.find(b"\n", marker)
                if newline < 0:
                    # Only a header, never a long unwrapped sequence, needs a line read.
                    yield base + marker, True, data[marker:] + handle.readline()
                    start = len(data)
                    break
                start = newline + 1
                yield base + marker, True, data[marker:start]
            marker = data.find(b">", max(start, marker + 1))
        if start < len(data):
            yield base + start, False, data[start:]
            tail = data.rfind(b"\n") + 1
            at_bol = (tail or at_bol) and (tail == len(data) or data[tail:].isspace())
        else:
            at_bol = True


def _scan_fasta(path, handle, *, selected=None, lengths_only=False, stride=0):
    """Scan a plain or gzip stream, validating even skipped records."""
    names = set()
    name = None
    length = 0
    for pos, header, data in _fasta_blocks(handle):
        if header:
            if name is not None:
                if not length:
                    raise ValueError(f"{path}: empty FASTA record {name}")
                if keep:
                    yield (_FastaEntry(name, length, offset, pos, stride=stride, checkpoints=tuple(points)),
                           None if lengths_only else sequence.getvalue())
            fields = data[1:].split(None, 1)
            if not fields:
                raise ValueError(f"{path}: empty FASTA identifier")
            name = fields[0].decode("utf-8")
            if name in names:
                raise ValueError(f"{path}: duplicate FASTA record {name}")
            names.add(name)
            offset, length = pos + len(data), 0
            points = []
            keep = selected is None or name in selected
            sequence = BytesIO() if keep and not lengths_only else None
        elif name is None:
            if data.strip():
                raise ValueError(f"{path}: sequence before the first FASTA header")
        elif stride:
            # Count bases at fixed byte offsets even for irregular wrapping.
            # Chunk boundaries need not coincide with a header or a checkpoint.
            i = 0
            while i < len(data):
                stop = min(len(data), offset + (len(points) + 1) * stride - pos)
                length += len(data[i:stop].translate(None, _FASTA_SPACE))
                if pos + stop == offset + (len(points) + 1) * stride:
                    points.append(length)
                i = stop
        elif sequence is None:
            length += len(data.translate(None, _FASTA_SPACE))
        else:
            length += sequence.write(data.translate(_UPPER_TABLE, _FASTA_SPACE))
    if name is None or not length:
        raise ValueError(f"{path}: missing or empty FASTA record")
    if keep:
        yield (_FastaEntry(name, length, offset, handle.tell(), stride=stride, checkpoints=tuple(points)),
               None if lengths_only else sequence.getvalue())


def _read_fai(path, size, mtime_ns):
    """Verify headers, wrapping and record boundaries without reading chromosome bodies."""
    sidecar = Path(f"{path}.fai")
    try:
        stat = sidecar.stat()
        if not stat.st_size or stat.st_mtime_ns < mtime_ns:
            return None
        index = {}
        cursor = 0
        with sidecar.open(encoding="utf-8") as fai, path.open("rb") as fasta:
            for row in fai:
                name, length, offset, bases, width = row.rstrip("\r\n").split("\t")
                length, offset, bases, width = map(int, (length, offset, bases, width))
                if (not name or name in index or not 0 < bases <= length or width - bases not in (0, 1, 2)
                        or not cursor < offset < size or offset - cursor > 65536):
                    return None
                fasta.seek(cursor)
                header = fasta.readline(offset - cursor)
                if (not header.startswith(b">") or not header.endswith(b"\n") or fasta.tell() != offset
                        or header.split(None, 1)[0] != b">" + name.encode("utf-8")):
                    return None
                # Reject a stale line width that counts an internal newline as a base.
                first = fasta.read(min(bases, 4096))
                if len(first.translate(None, _FASTA_SPACE)) != len(first):
                    return None
                sep = (b"", b"\n", b"\r\n")[width - bases]
                if length > bases:
                    if not sep or offset + width > size:
                        return None
                    fasta.seek(offset + bases)
                    if fasta.read(len(sep)) != sep:
                        return None
                end = offset + length + ((length - 1) // bases) * len(sep)
                if end > size:
                    return None
                fasta.seek(end - 1)
                if fasta.read(1) in _FASTA_SPACE:
                    return None
                cursor = end
                if end < size:
                    if not sep or fasta.read(len(sep)) != sep:
                        return None
                    cursor += len(sep)
                index[name] = _FastaEntry(name, length, offset, cursor, bases, width)
        if index and cursor == size:
            return index
    except (OSError, ValueError):
        # The index is optional. The FASTA scanner reports actual input errors.
        return None


@lru_cache(maxsize=32)
def _cached_index(path, size, mtime_ns):
    # The same in-memory index serves all output directories.
    return {}


def _fasta_index(path, cache_dir=None, shared_cache_dir=None):
    stamp = name, size, mtime_ns = file_stamp(path)
    path = Path(name)
    index = _cached_index(path, size, mtime_ns)
    paths = [d / cache_name("index", stamp, "json") for d in cache_dirs(cache_dir, shared_cache_dir)]
    missing = []
    for target in paths:
        if index:
            if not target.is_file():
                missing.append(target)
            continue
        try:
            entries = [_FastaEntry(*row) for row in read_json(target)]
            if not entries or any(not isinstance(e.name, str) or not 0 < e.length for e in entries):
                raise ValueError("Invalid FASTA index")
            index.update({e.name: e for e in entries})
        except (TypeError, ValueError, KeyError):
            missing.append(target)
    if not index:
        compressed = path.suffix == ".gz"
        sidecar = None if compressed else _read_fai(path, size, mtime_ns)
        if sidecar:
            index.update(sidecar)
        else:
            # Keep the disk index small and bound partial-read overhang to
            # less than one MiB per side, including nonuniform FASTAs.
            stride = 0 if compressed else min(1 << 20, max(4096, size // 16384))
            with gzip.open(path, "rb") if compressed else path.open("rb") as handle:
                index.update({e.name: e for e, _ in _scan_fasta(path, handle, lengths_only=True, stride=stride)})
    for target in missing:
        write_json(target, list(index.values()))
    return index


def _fasta_records(path, *, selected=None, lengths_only=False, cache_dir=None, shared_cache_dir=None):
    if lengths_only:
        for name, entry in _fasta_index(path, cache_dir, shared_cache_dir).items():
            if selected is None or name in selected:
                yield name, entry.length
        return
    with gzip.open(path, "rb") if Path(path).suffix == ".gz" else Path(path).open("rb") as handle:
        for entry, sequence in _scan_fasta(path, handle, selected=selected, lengths_only=lengths_only):
            yield entry.name, entry.length if lengths_only else sequence
            del sequence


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


def read_scan_profiles(refine_dir, keys):
    """Prefer the whole-record coarse scan independently for each locus."""
    profiles = {}
    missing = set(keys)
    for name in ("coarse_window_profiles.tsv.gz", "window_profiles.tsv.gz"):
        path = refine_dir / name
        if missing and path.is_file():
            with open_text(path) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    key = row["sample"], row["chrom"]
                    if key in missing:
                        profiles.setdefault(key, []).append(row)
            missing.difference_update(profiles)
    return profiles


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


def load_signal_tracks(path):
    """Read bedGraph or binned TSV into (sample or None, chrom) -> sorted (start, end, value)."""
    tracks, finest = {}, {}
    value_names = ("signal", "value", "fe_ratio", "chip_over_input", "enrichment", "ratio",
                   "score", "uniq_fe_ratio", "cpm")
    header = None
    with open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line or line.startswith("#") or line.split(None, 1)[0] in ("track", "browser"):
                continue
            fields = line.split("\t") if "\t" in line else line.split()
            if header is None:
                names = {field.strip().lower(): i for i, field in enumerate(fields)}

                def column(*aliases):
                    return next((names[a] for a in aliases if a in names), None)

                chrom = column("chrom", "chr", "chromosome")
                start = column("start0", "start", "chromstart")
                end = column("end0", "end", "chromend")
                point = column("midpoint", "pos")
                value = column(*value_names)
                sample = column("sample", "accession")
                resolution = column("kb", "bin_bp")
                header = chrom is not None and (start is not None or point is not None or value is not None)
                if header:
                    if start is None or end is None:
                        start, end = point, None
                    if start is None or value is None:
                        raise ValueError(f"{path}:{number}: expected signal and start/end or midpoint/pos columns")
                    continue
                chrom, start, end, value = range(4)
                sample = resolution = None

            try:
                if not header and len(fields) != 4:
                    raise ValueError("expected four bedGraph columns")
                key = (fields[sample] if sample is not None else None, fields[chrom])
                a = int(fields[start]) if end is not None else math.floor(float(fields[start]))
                b = int(fields[end]) if end is not None else a + 1
                y = float(fields[value])
                if not key[1] or not 0 <= a < b or not math.isfinite(y):
                    raise ValueError("invalid signal interval or value")
                if resolution is not None:
                    size = float(fields[resolution])
                    if not math.isfinite(size) or size <= 0:
                        raise ValueError("expected a positive bin size")
                    if key not in finest or size < finest[key]:
                        finest[key] = size
                        tracks[key] = []
                    elif size > finest[key]:
                        continue
                tracks.setdefault(key, []).append((a, b, y))
            except (IndexError, ValueError, OverflowError) as exc:
                raise ValueError(f"{path}:{number}: invalid signal track row: {exc}") from exc
    for bins in tracks.values():
        bins.sort(key=lambda entry: entry[0])
    return tracks


def normalize_chrom_name(name: str) -> str:
    """Canonicalize only simple chromosome names, leaving contig identifiers intact."""
    match = re.fullmatch(r"(?:chr(?:omosome)?[_-]?)?(0*[1-9]\d*[a-z]?|[xyw])", name, re.I | re.ASCII)
    return "Chr" + match[1].lstrip("0").upper() if match else name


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


def is_organelle_record(name):
    """Recognize common organelle and EBV identifiers without matching nuclear prefixes."""
    name = name.strip().lower()
    return (name in {"chrm", "chrc", "mt", "pt", "chrpt", "chrmt", "pltd", "mito", "ebv", "chrebv"}
            or any(token in name for token in ("mitochondr", "chloroplast", "plastid")))


def filter_assembly_sources(sources, *, min_seq_bp=None, keep_organelles=False):
    """Apply whole-assembly defaults independently per FASTA, preserving record order."""
    if min_seq_bp is not None and min_seq_bp < 0:
        raise ValueError("--min-seq-bp must be nonnegative")
    stats = dict(skipped_short_records=0, skipped_short_bp=0, skipped_organelle_records=0, min_seq_bp_applied=0)
    sources = list(sources)
    if min_seq_bp == 0:
        return sources, stats
    longest, nuclear = {}, {}
    for src in sources:
        length = src.end0 - src.start0
        longest[src.path] = max(longest.get(src.path, 0), length)
        if not is_organelle_record(src.record):
            nuclear[src.path] = max(nuclear.get(src.path, 0), length)
    cutoffs = {}
    for path, length in longest.items():
        if min_seq_bp is not None:
            cutoffs[path] = min_seq_bp
        elif length >= 2_000_000:
            cutoffs[path] = max(500_000, min(5_000_000, length // 100))
        else:
            cutoffs[path] = 0
    stats["min_seq_bp_applied"] = max(cutoffs.values(), default=0)
    if len(set(cutoffs.values())) > 1:
        stats["min_seq_bp_by_fasta"] = {str(path): cutoff for path, cutoff in cutoffs.items()}

    kept = []
    for src in sources:
        cutoff = cutoffs[src.path]
        if min_seq_bp is None and cutoff > 500_000 and (
            normalize_chrom_name(src.record) != src.record
            or re.fullmatch(r"Chr(?:[1-9]\d*[A-Z]?|[XYZW])", src.record)
        ):
            cutoff = 500_000
        exclude_org = min_seq_bp is not None or nuclear.get(src.path, 0) >= 2_000_000
        if not keep_organelles and exclude_org and is_organelle_record(src.record):
            stats["skipped_organelle_records"] += 1
        elif src.end0 - src.start0 < cutoff:
            stats["skipped_short_records"] += 1
            stats["skipped_short_bp"] += src.end0 - src.start0
        else:
            kept.append(src)
    if not kept:
        raise ValueError(f"No FASTA records remain after filtering with --min-seq-bp {min_seq_bp}")
    return kept, stats


def _infer_record(source, names):
    return next((name for name in (source.name, source.chrom) if name in names),
                next(iter(names)) if len(names) == 1 else "")


def _validate_sources(sources, *, normalize_chroms=False):
    if normalize_chroms:
        originals, records = {}, {}
        for i, source in enumerate(sources):
            # Resolve implicit manifest records against their original identifiers.
            record = source.record
            if not record:
                if source.path not in records:
                    records[source.path] = {name for name, _ in _fasta_records(source.path, lengths_only=True)}
                record = _infer_record(source, records[source.path])
                if not record:
                    raise ValueError(f"{source.key}: FASTA record is ambiguous in {source.path}")
            chrom = normalize_chrom_name(source.chrom)
            key = source.sample, chrom
            if key in originals:
                raise ValueError(f"Chromosome normalization collision for {source.sample}/{chrom}: "
                                 f"{originals[key]} and {record} ({source.chrom})")
            originals[key] = f"{record} ({source.chrom})"
            sources[i] = replace(source, chrom=chrom, record=record)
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


def manifest_sources(path, *, normalize_chroms=False):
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
    ], normalize_chroms=normalize_chroms)


def fasta_sources(paths, regions_bed=None, *, normalize_chroms=False, cache_dir=None, shared_cache_dir=None):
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
        for record, length in _fasta_records(path, lengths_only=True, cache_dir=cache_dir,
                                             shared_cache_dir=shared_cache_dir):
            seen_records.add(record)
            intervals = regions.get(record, []) if regions_bed else [(0, length, "")]
            for start, end, label in intervals:
                chrom = (label or f"{record}_{start}_{end}") if len(intervals) > 1 else record
                sources.append(SequenceSource(sample, chrom, path, record, start, end))
    missing = regions.keys() - seen_records
    if missing:
        raise ValueError(f"BED records missing from FASTA: {', '.join(sorted(missing))}")
    return _validate_sources(sources, normalize_chroms=normalize_chroms)


def portrait_window(s0, s1, c0, c1):
    """Clip a locus portrait to the supplied sequence interval."""
    flank = max(250_000, min(4_500_000, int(0.45 * (c1 - c0))))
    return max(s0, c0 - flank), min(s1, c1 + flank)


def _nat_key(text):
    parts = [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", text)]
    return parts, text


def portrait_keys(keys, limit=12):
    keys = sorted(keys, key=lambda k: (_nat_key(k[1]), _nat_key(k[0])))
    if limit is None or limit <= 0 or len(keys) <= limit:
        return keys
    groups = {}
    for key in keys:
        groups.setdefault(key[1], deque()).append(key)
    pending = deque(groups.values())
    selected = []
    while len(selected) < limit:
        group = pending.popleft()
        selected.append(group.popleft())
        if group:
            pending.append(group)
    return selected


def _indexed_source(source, index):
    record = source.record or _infer_record(source, index)
    if not record:
        raise ValueError(f"{source.key}: FASTA record is ambiguous in {source.path}")
    if record not in index:
        raise ValueError(f"{source.key}: FASTA record {record!r} missing or ambiguous in {source.path}")
    length = index[record].length
    end = length if source.end0 is None else source.end0
    if not source.start0 < end <= length:
        raise ValueError(f"{source.key}: interval is outside {record} (length {length})")
    return replace(source, record=record, end0=end)


def _read_interval(handle, entry, start, end):
    if entry.line_bases:
        # Compute the address of the last included base, including for
        # sequences ending at a line boundary with no trailing newline.
        sep = entry.line_bytes - entry.line_bases
        left = entry.offset + start + (start // entry.line_bases) * sep
        right = entry.offset + end + ((end - 1) // entry.line_bases) * sep
        handle.seek(left)
        return handle.read(right - left).translate(_UPPER_TABLE, _FASTA_SPACE)
    first = bisect_right(entry.checkpoints, start)
    last = bisect_left(entry.checkpoints, end) + 1
    base = entry.checkpoints[first - 1] if first else 0
    left = entry.offset + first * entry.stride
    right = min(entry.end, entry.offset + last * entry.stride) if entry.stride else entry.end
    handle.seek(left)
    return handle.read(right - left).translate(_UPPER_TABLE, _FASTA_SPACE)[start - base:end - base]


def load_sequences(sources, sequence_cache=None):
    """Yield sequence intervals in request order within each FASTA."""
    if sequence_cache is not None:
        for source in sources:
            cached = sequence_cache.get((source.sample, source.chrom))
            if cached is not None and source.end0 is not None:
                start, window = cached
                a, b = source.start0 - start, source.end0 - start
                if 0 <= a < b <= len(window):
                    yield source, window[a:b]
                    continue
            # A displaced signal peak can extend a portrait beyond the refinement cache.
            yield from load_sequences([source])
        return
    groups = {}
    for source in sources:
        groups.setdefault(source.path, []).append(source)
    for path, requests in groups.items():
        if Path(path).suffix != ".gz":
            index = _fasta_index(path)
            with open(path, "rb") as handle:
                for request in requests:
                    src = _indexed_source(request, index)
                    yield src, _read_interval(handle, index[src.record], src.start0, src.end0)
            continue
        names = ({name for name, _ in _fasta_records(path, lengths_only=True)}
                 if any(not source.record for source in requests) else set())
        selected = [source.record or _infer_record(source, names) for source in requests]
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
                del entry, sequence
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
            del sequence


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
