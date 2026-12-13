"""Map local repeat templates and assign disjoint physical genome intervals."""

import math
import os
import re
import subprocess
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from .io_utils import load_sequences, read_fasta, read_tsv, resolve_minimap2, write_tsv

ATOM_FIELDS = ("sample", "chrom", "start0", "end0", "bp", "lib_id", "supercluster", "cluster",
               "channel", "known_family", "div_jc", "integrity", "matches", "mismatches",
               "consensus_span_bp", "strand")
SUMMARY_FIELDS = ("sample", "chrom", "fasta_path", "record", "start0", "end0", "core_bp",
                  "assigned_bp", "unassigned_bp", "coverage", "rep_bp", "sat_bp", "rep_fraction",
                  "sat_fraction", "median_div_jc", "n_atoms", "n_alignments", "mapping_seconds", "seconds",
                  "qc_status")
_CIGAR = re.compile(r"([1-9][0-9]*)([=XID])")


@dataclass(frozen=True)
class Hit:
    start: int
    end: int
    lib_id: str
    strand: str
    matches: int
    block: int
    alignment_score: int
    mapq: int
    cigar: tuple


def jukes_cantor(matches, mismatches):
    p = min(mismatches / (matches + mismatches), 0.74)
    return -0.75 * math.log1p(-4 * p / 3)


def parse_hit(line, tiles, library_lengths):
    fields = line.rstrip("\n").split("\t")
    query, query_len, start, end, strand, lib_id, lib_len, lib_start, lib_end, matches, block, mapq = fields[:12]
    query_len, start, end, lib_len, lib_start, lib_end, matches, block, mapq = map(
        int, (query_len, start, end, lib_len, lib_start, lib_end, matches, block, mapq)
    )
    offset, tile_length = tiles[query]
    if (query_len != tile_length or lib_len != library_lengths[lib_id] or not 0 <= start < end <= query_len
            or not 0 <= lib_start < lib_end <= lib_len or strand not in {"+", "-"} or not 0 <= matches <= block):
        raise ValueError(f"Invalid PAF coordinates for {query} against {lib_id}")
    tags = {tag[:2]: tag[5:] for tag in fields[12:]}
    raw_cigar = tags.get("cg", "")
    operations = tuple((int(length), op) for length, op in _CIGAR.findall(raw_cigar))
    if not operations or raw_cigar != "".join(f"{length}{op}" for length, op in operations):
        raise ValueError(f"Expected an eqx CIGAR for {query} against {lib_id}: {raw_cigar!r}")
    if (sum(length for length, op in operations if op != "D") != end - start
            or sum(length for length, op in operations if op != "I") != lib_end - lib_start):
        raise ValueError(f"CIGAR and PAF spans disagree for {query} against {lib_id}")
    return Hit(offset + start, offset + end, lib_id, strand, matches, block,
               int(tags.get("AS", 0)), mapq, operations if strand == "+" else operations[::-1])


def _clip(hit, left, right):
    """Project operations onto an interval in forward genome coordinates."""
    matches = mismatches = consensus_span = 0
    position = hit.start
    for size, op in hit.cigar:
        if op == "D":
            if (left < position < right or position == left == hit.start
                    or position == right == hit.end):
                consensus_span += size
            continue
        overlap = max(0, min(position + size, right) - max(position, left))
        if op == "=":
            matches += overlap
        elif op == "X":
            mismatches += overlap
        if op != "I":
            consensus_span += overlap
        position += size
        if position > right:
            break
    return matches, mismatches, consensus_span


def _satellite_spans(hit, min_gap_bp):
    """Keep long query insertions between aligned blocks available to REP hits."""
    start = position = hit.start
    for size, op in hit.cigar:
        if op == "I" and size >= min_gap_bp:
            if position > start:
                yield start, position
            start = position + size
        if op != "D":
            position += size
    if position > start:
        yield start, position


def assign_atoms(hits, metadata, core_bp, min_atom_bp=150):
    """Rank by aligned evidence and prefer SAT when the alignment scores tie."""
    starts, ends, atoms = [], [], []
    priority = lambda h: (-h.matches, -h.matches / h.block, -h.alignment_score,
                          metadata[h.lib_id]["channel"] != "SAT",
                          -h.mapq, h.start, h.end, h.lib_id, h.strand)
    for hit in sorted(hits, key=priority):
        cursor = hit.start
        first = bisect_right(ends, hit.start)
        last = bisect_left(starts, hit.end)
        gaps = []
        for index in range(first, last):
            if starts[index] - cursor >= min_atom_bp:
                gaps.append((cursor, starts[index]))
            cursor = max(cursor, ends[index])
        if hit.end - cursor >= min_atom_bp:
            gaps.append((cursor, hit.end))
        label = metadata[hit.lib_id]
        if gaps and label["channel"] == "SAT":
            spans = tuple(_satellite_spans(hit, max(min_atom_bp, 500)))
            gaps = [(max(left, start), min(right, end)) for left, right in gaps for start, end in spans
                    if min(right, end) - max(left, start) >= min_atom_bp]
        denominator = int(label["period_bp"] if label["channel"] == "SAT" else label["length_bp"])
        for left, right in gaps:
            matches, mismatches, ref_span = _clip(hit, left, right)
            if not matches + mismatches:
                continue
            insert = bisect_left(starts, left)
            starts.insert(insert, left)
            ends.insert(insert, right)
            atoms.append({
                "start0": left, "end0": right, "bp": right - left, "lib_id": hit.lib_id,
                **{key: label.get(key, "") for key in ("supercluster", "cluster", "channel", "known_family")},
                "div_jc": jukes_cantor(matches, mismatches), "integrity": min(1.0, ref_span / denominator),
                "matches": matches, "mismatches": mismatches, "consensus_span_bp": ref_span,
                "strand": hit.strand,
            })
    atoms.sort(key=lambda row: row["start0"])
    assigned, unassigned, cursor = 0, 0, 0
    for row in atoms:
        if not cursor <= row["start0"] < row["end0"] <= core_bp:
            raise RuntimeError("Atoms are overlapping or outside the core sequence")
        assigned += row["bp"]
        unassigned += row["start0"] - cursor
        cursor = row["end0"]
    unassigned += core_bp - cursor
    if assigned + unassigned != core_bp:
        raise RuntimeError("Physical atom mass is not conserved")
    return atoms, assigned, unassigned


_TILE_BP = 100_000
_BATCH_TILES = 160  # <= 16 Mb of sequence including overlaps


def _query_tiles(records):
    step = _TILE_BP - 5_000
    for source, sequence in records:
        for i, offset in enumerate(range(0, len(sequence), step)):
            tile = sequence[offset:offset + _TILE_BP]
            last = offset + len(tile) == len(sequence)
            yield source, f"tile{i}", offset, tile, last
            if last:
                break


def _map_batch(executable, options, threads, library, library_lengths, batch, hits, query, log, min_atom_bp):
    # minimap2 hashes the query name when breaking ties. Preserve tileN exactly
    # and carry the unique core ID in a FASTA comment copied to PAF by -y.
    sources = list(dict.fromkeys(row[0] for row in batch))
    indices = {source: i for i, source in enumerate(sources)}
    tiles = {source: {} for source in sources}
    for source in sources:
        log.write(f"\n[{source.key}]\n")
    with query.open("wb") as handle:
        # Dispatch full-length queries first. Only the final tile of a core
        # can be shorter, so stable sorting preserves its original hit order.
        for source, name, offset, tile, _ in sorted(batch, key=lambda row: -len(row[3])):
            tiles[source][name] = (offset, len(tile))
            handle.write(f">{name} ci:i:{indices[source]}\n".encode("ascii"))
            handle.write(tile + b"\n")
    log.flush()
    if sum(len(tile) for _, _, _, tile, _ in batch) < 2_000_000:
        threads = min(threads, 4, len(batch))
    command = [executable, *options, "-t", str(threads), "-y", str(library), str(query)]
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
    with subprocess.Popen(
        command,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=log,
        text=True,
        encoding="utf-8",
        errors="replace",
        creationflags=flags,
    ) as process:
        for line in process.stdout:
            paf, tag, index = line.rpartition("\tci:i:")
            if not tag:
                raise RuntimeError("Expected a core ID in PAF output from minimap2 -y")
            source = sources[int(index)]
            hit = parse_hit(paf, tiles[source], library_lengths)
            if hit.end - hit.start >= min_atom_bp and hit.matches:
                hits[source].append(hit)
        if process.wait():
            raise RuntimeError(f"minimap2 failed (exit code {process.returncode}); see {log.name}")


def _mapped_cores(records, executable, options, threads, library, lengths, query, log, min_atom_bp):
    tiles = _query_tiles(records)
    hits = defaultdict(list)
    elapsed = defaultdict(float)
    while batch := list(islice(tiles, _BATCH_TILES)):
        start = perf_counter()
        _map_batch(executable, options, threads, library, lengths, batch, hits, query, log, min_atom_bp)
        # Elapsed mapping time is shared by all cores in a batch, not additive.
        seconds = perf_counter() - start
        for source in {row[0] for row in batch}:
            elapsed[source] += seconds
        for source, _, _, _, last in batch:
            if last:
                yield source, hits.pop(source, []), elapsed.pop(source)


def atomize_sources(sources, library, library_meta, outdir, *, sensitivity="standard",
                    min_atom_bp=150, threads=1, minimap2=None, sequence_cache=None):
    if sensitivity not in {"standard", "sensitive"} or min_atom_bp < 1 or threads < 1:
        raise ValueError("Invalid atomization sensitivity, minimum atom length or thread count")
    executable = resolve_minimap2(minimap2)
    library = Path(library).resolve()
    library_lengths = {name: len(seq) for name, seq in read_fasta(library)}
    metadata = {}
    for row in read_tsv(library_meta):
        lib_id = row["lib_id"]
        if lib_id in metadata or library_lengths.get(lib_id) != int(row["length_bp"]):
            raise ValueError(f"Library metadata disagrees with FASTA for {lib_id}")
        if (row["channel"] not in {"REP", "SAT"} or not row["cluster"]
                or (row["channel"] == "SAT" and not 0 < int(row["period_bp"]) <= library_lengths[lib_id])):
            raise ValueError(f"Invalid channel, cluster or period for {lib_id}")
        metadata[lib_id] = row
    if library_lengths.keys() != metadata.keys():
        raise ValueError("Library FASTA and metadata must describe the same templates")
    outdir = Path(outdir)
    atomdir = outdir / "atoms"
    atomdir.mkdir(parents=True, exist_ok=True)
    for stale in atomdir.glob("*.atoms.tsv.gz"):
        stale.unlink(missing_ok=True)
    options = ["-x", "asm20", "-c", "--eqx", "--secondary=yes", "-N", "20",
               "--q-occ-frac", "0"]
    if any(row["channel"] == "SAT" and int(row["length_bp"]) >= 4000 for row in metadata.values()):
        # Long tandem templates multiply target seed occurrences. Limit shared seeds
        # while keeping query-side filtering disabled for dense satellite arrays.
        options.extend(["-U", "10,120"])
    if sensitivity == "sensitive":
        options.extend(["-k", "11", "-w", "5", "-m", "30", "-s", "40"])
    summary = []
    with TemporaryDirectory(prefix=".map-", dir=outdir) as directory, (outdir / "minimap2.log").open("w", encoding="utf-8") as log:
        records = load_sequences(sources, sequence_cache)
        for source, hits, mapping_seconds in _mapped_cores(
            records, executable, options, threads, library, library_lengths, Path(directory) / "query.fa", log, min_atom_bp,
        ):
            start = perf_counter()
            core_bp = source.end0 - source.start0
            atoms, assigned, unassigned = assign_atoms(hits, metadata, core_bp, min_atom_bp)
            channels = defaultdict(int)
            for atom in atoms:
                atom.update(sample=source.sample, chrom=source.chrom,
                            start0=atom["start0"] + source.start0, end0=atom["end0"] + source.start0)
                channels[atom["channel"]] += atom["bp"]
            write_tsv(atomdir / f"{source.name}.atoms.tsv.gz", ATOM_FIELDS, atoms)
            summary.append({
                "sample": source.sample, "chrom": source.chrom, "fasta_path": str(source.path),
                "record": source.record, "start0": source.start0, "end0": source.end0, "core_bp": core_bp,
                "assigned_bp": assigned, "unassigned_bp": unassigned, "coverage": assigned / core_bp,
                "rep_bp": channels["REP"], "sat_bp": channels["SAT"],
                "rep_fraction": channels["REP"] / core_bp,
                "sat_fraction": channels["SAT"] / core_bp,
                "median_div_jc": float(np.median([atom["div_jc"] for atom in atoms])) if atoms else "",
                "n_atoms": len(atoms), "n_alignments": len(hits), "mapping_seconds": mapping_seconds,
                "seconds": mapping_seconds + (perf_counter() - start),
                "qc_status": "ok" if assigned else "zero_coverage",
            })
    write_tsv(outdir / "atomize_summary.tsv", SUMMARY_FIELDS, summary)
    return summary
