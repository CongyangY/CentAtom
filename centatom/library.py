"""Unsupervised satellite and interspersed-repeat discovery in centromere cores."""

from __future__ import annotations

import gzip
import json
import math
import os
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np

try:
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.sparse import csr_matrix
    from scipy.spatial.distance import squareform
except ImportError:
    from ._numerics import csr_matrix, fcluster, linkage, squareform

from .fast_kmer import canonical_kmers, lag_histogram, tfidf_matrix
from .io_utils import resolve_minimap2, write_fasta, write_tsv


@dataclass(frozen=True)
class _Satellite:
    source: str
    start: int
    unit: str
    support: int
    array_bp: int


def _lag_agreement(codes, period):
    return (codes[:-period] >= 0) & (codes[:-period] == codes[period:])


def _adjacent_copies(window, codes, period, copies_required=None):
    """Require one uninterrupted, multi-copy tract instead of pooled local motif hits."""
    if copies_required is None:
        copies_required = max(4, math.ceil(1500 / period))
    if len(window) < copies_required * period:
        return None
    agreement = _lag_agreement(codes, period)
    cumulative = np.r_[0, np.cumsum(agreement)]
    nwords = period - 11
    scores = cumulative[nwords:] - cumulative[:-nwords]
    shifts = copies_required - 2
    n_starts = len(scores) - shifts * period
    tract_support = scores[:n_starts].copy()
    for step in range(1, shifts + 1):
        offset = step * period
        np.minimum(tract_support, scores[offset:offset + n_starts], out=tract_support)
    start = int(tract_support.argmax())
    pair_min = max(10, 0.18 * nwords)
    if tract_support[start] < pair_min:
        return None

    left, right = start, start + copies_required * period
    while left >= period and scores[left - period] >= pair_min:
        left -= period
    while right + period <= len(window) and scores[right - period] >= pair_min:
        right += period
    copies = np.frombuffer(window[left:right].encode("ascii"), dtype=np.uint8).reshape(-1, period)
    counts = np.stack([(copies == base).sum(axis=0) for base in b"ACGT"])
    if np.any(counts.max(axis=0) == 0):
        return None
    # Break consensus ties with the middle of the supporting tract.
    anchor = copies[len(copies) // 2]
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)
    consensus = bases[(2 * counts + (bases[:, None] == anchor)).argmax(axis=0)]
    return left, consensus.tobytes().decode("ascii"), right - left


def _circular_words(sequence, k):
    codes = canonical_kmers(sequence + sequence[:k - 1], k)
    return set(codes[codes >= 0].tolist())


def _is_harmonic(unit, min_period, accepted_periods):
    """Reject a higher harmonic only where its own monomer supports a divisor."""
    length = len(unit)
    codes = canonical_kmers(unit + unit[:11], 12)
    divisors = {round(length / n) for n in range(2, length // 12 + 1)}
    for period in divisors:
        if period >= min_period and period not in accepted_periods:
            continue
        if np.mean(codes == np.roll(codes, period)) >= 0.30:
            return True
    return False


def _find_satellites(records, min_period, max_period):
    candidates = []
    window_bp, step_bp = 50_000, 25_000
    for name, sequence in records:
        for start in range(0, max(1, len(sequence) - step_bp), step_bp):
            window = sequence[start:start + window_bp]
            codes = canonical_kmers(window, 12)
            histogram = lag_histogram(window, 12, 1, 2000)
            null = np.median(histogram[80:])
            cutoff = max(20, 8 * (1 + null), 0.002 * len(codes))
            peaks = np.flatnonzero(histogram[min_period:max_period + 1] >= cutoff) + min_period
            peaks = sorted(peaks, key=lambda p: (-histogram[p], p))
            accepted = []
            for period in peaks:
                if len(accepted) >= 8:
                    break
                period = int(period)
                if histogram[period] < 0.35 * period:
                    continue
                if any(abs(period - other) <= 2 for other in accepted):
                    continue
                result = _adjacent_copies(window, codes, period)
                if result is None:
                    continue
                position, unit, array_bp = result
                if _is_harmonic(unit, min_period, peaks):
                    continue
                accepted.append(period)
                candidates.append(_Satellite(name, start + position, unit, int(histogram[period]), array_bp))
    candidates.sort(key=lambda entry: (-entry.support, entry.source, entry.start, entry.unit))
    return candidates


def _jaccard(left, right):
    shared = len(left & right)
    return shared / (len(left) + len(right) - shared)


def _satellite_representatives(candidates):
    representatives, words, support = [], [], []
    for candidate in candidates:
        features = _circular_words(candidate.unit, 9)
        pieces = {}
        for index, representative in enumerate(representatives):
            period = len(representative.unit)
            difference = abs(len(candidate.unit) - period)
            if difference <= max(4, 0.05 * period) and _jaccard(features, words[index]) >= 0.30:
                support[index] += candidate.support
                break
            candidate_period = len(candidate.unit)
            copies = round(candidate_period / period)
            drift = abs(candidate_period - copies * period)
            if copies < 2 or drift > 0.03 * copies * period:
                continue
            shared = len(features & words[index])
            if shared < 0.35 * min(len(features), len(words[index])):
                continue
            if copies <= 6:
                break
            # For longer multiples retain the earlier requirement that most constituent copies match.
            if drift > max(4, 0.025 * candidate_period) or shared < 0.35 * len(words[index]):
                continue
            if copies not in pieces:
                bounds = [round(i * candidate_period / copies) for i in range(copies + 1)]
                pieces[copies] = [_circular_words(candidate.unit[a:b], 9) for a, b in zip(bounds, bounds[1:])]
            matches = sum(len(piece & words[index]) >= 0.20 * len(words[index]) for piece in pieces[copies])
            if matches >= math.ceil(2 * copies / 3):
                break
        else:
            representatives.append(candidate)
            words.append(features)
            support.append(candidate.support)
    order = sorted(range(len(representatives)), key=lambda i: (-support[i], i))
    return [(representatives[i], support[i], words[i]) for i in order]


def _fragment_satellite(fragment, codes, min_period, max_period):
    """Find a fragment-wide periodic signal supported by three adjacent copies."""
    limit = min(max_period, len(fragment) // 3)
    if limit < min_period:
        return None
    histogram = lag_histogram(fragment, 12, 1, min(max_period + 2, len(codes) - 1))
    support = np.convolve(histogram, np.ones(5, dtype=int), mode="same")
    peaks = np.flatnonzero(support[min_period:limit + 1] >= max(15, 0.02 * len(codes))) + min_period
    tested = []
    for peak in sorted(peaks, key=lambda p: (-support[p], -histogram[p], p)):
        if any(abs(peak - previous) <= 2 for previous in tested):
            continue
        tested.append(peak)
        shifts = range(max(min_period, peak - 2), min(limit, peak + 2) + 1)
        agreement = np.zeros(len(codes) - shifts.start, dtype=bool)
        for shift in shifts:
            matches = _lag_agreement(codes, shift)
            agreement[:len(matches)] |= matches
        if agreement.mean() < 0.22:
            continue
        for period in sorted(shifts, key=lambda p: (-histogram[p], p)):
            result = _adjacent_copies(fragment, codes, period, copies_required=3)
            if result is not None and not _is_harmonic(result[1], min_period, peaks):
                return (*result, int(histogram[period]))
    return None


def _satellite_words(satellites):
    # Use a compact count vector and score overlap against each monomer separately.
    # Pooling unrelated monomers can remove TE fragments that share scattered motifs.
    owners, indices = [], []
    vocabulary = {}
    for owner, (candidate, _, _) in enumerate(satellites):
        for word in _circular_words(candidate.unit, 12):
            owners.append(owner)
            indices.append(vocabulary.setdefault(word, len(vocabulary) + 1))
    lookup = np.zeros(1 << 24, dtype=np.int32)
    lookup[list(vocabulary)] = list(vocabulary.values())
    return lookup, csr_matrix((np.ones(len(indices), dtype=np.int32), (owners, indices)),
                              shape=(len(satellites), len(vocabulary) + 1))


def _satellite_containment(codes, tandem_words):
    valid = codes[codes >= 0]
    if not len(valid):
        return False
    lookup, membership = tandem_words
    found = lookup[valid]
    cutoff = 0.35 * len(valid)
    if np.count_nonzero(found) < cutoff:
        return False
    counts = np.bincount(found, minlength=membership.shape[1])
    return np.any(membership @ counts >= cutoff)


def _screen_fragments(records, chunk_bp, min_period, max_period, satellites):
    """Exclude satellite-bearing chunks before computing interspersed-repeat similarities."""
    tandem_words = _satellite_words(satellites)
    fragments, locations, rescued = [], [], []
    periodic_excluded = containment_excluded = 0
    for name, sequence in records:
        for start in range(0, len(sequence) - chunk_bp + 1, chunk_bp):
            fragment = sequence[start:start + chunk_bp]
            codes = canonical_kmers(fragment, 12)
            if _satellite_containment(codes, tandem_words):
                containment_excluded += 1
                continue
            periodic = _fragment_satellite(fragment, codes, min_period, max_period)
            if periodic is not None:
                offset, unit, array_bp, support = periodic
                periodic_excluded += 1
                rescued.append(_Satellite(name, start + offset, unit, support, array_bp))
                continue
            fragments.append(fragment)
            locations.append((name, start))
    return fragments, locations, rescued, periodic_excluded, containment_excluded


def _rep_graph(features):
    """Two passes over the same float32 products. Store only ordered neighbor IDs."""
    n = features.shape[0]
    transpose = features.T.tocsr()

    def blocks():
        for start in range(0, n, 256):
            stop = min(start + 256, n)
            local = (features[start:stop] @ transpose).toarray()
            local[np.arange(stop - start), np.arange(start, stop)] = 1
            yield start, local

    fourth = np.empty(n, dtype=np.float32)
    for start, local in blocks():
        local.partition(n - 5, axis=1)
        fourth[start:start + len(local)] = local[:, -5]
    threshold = float(np.clip(np.quantile(fourth, 0.35), 0.08, 0.15))
    adjacent = []
    for _, local in blocks():
        for row in local:
            neighbors = np.flatnonzero(row >= threshold)
            # Stable descending similarity, then canonical fragment index.
            order = np.argsort(-row[neighbors], kind="stable")
            adjacent.append(neighbors[order].astype(np.int32))
    return threshold, adjacent


def _greedy_clusters(adjacent):
    active = np.ones(len(adjacent), dtype=bool)
    degree = np.array([len(row) for row in adjacent])
    groups = []
    while degree.max() >= 5:
        seed = int(degree.argmax())
        neighbors = adjacent[seed]
        compatible = set(neighbors[active[neighbors]])
        compatible.discard(seed)
        members = [seed]
        for neighbor in neighbors:
            if neighbor in compatible:
                members.append(neighbor)
                compatible.intersection_update(adjacent[neighbor])
        if len(members) < 5:
            degree[seed] = -1
            continue
        groups.append((seed, len(members)))
        active[members] = False
        # Cosine adjacency is symmetric and each row contains unique IDs.
        for member in members:
            degree[adjacent[member]] -= 1
        degree[members] = -1
    return groups


def _representative_distances(features, indices):
    # Retain full-cohort IDF and normalization, including below-threshold pairs.
    # Both CSR implementations provide contiguous row slices.
    rows = [slice(features.indptr[i], features.indptr[i + 1]) for i in indices]
    ptr = np.cumsum([0] + [r.stop - r.start for r in rows])
    data = np.concatenate([features.data[r] for r in rows])
    cols = np.concatenate([features.indices[r] for r in rows])
    reps = csr_matrix((data, cols, ptr), shape=(len(rows), features.shape[1]))
    return 1 - (reps @ reps.T.tocsr()).toarray()


def _alignment_rows(executable, arguments):
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
    result = subprocess.run(
        [str(executable), *map(str, arguments)],
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        creationflags=flags,
    )
    if result.returncode:
        raise RuntimeError(f"minimap2 exited with code {result.returncode}\n{result.stderr.strip()}")
    for line in result.stdout.splitlines():
        yield line.split("\t")


def _dereplicate_repeats(groups, fragments, path, minimap2, threads):
    if len(groups) <= 1:
        return groups
    accessions = [(str(index), fragments[index]) for index, _ in groups]
    write_fasta(accessions, path)
    neighbors = {index: set() for index, _ in groups}
    for q, ql, qs, qe, _, t, tl, ts, te, matches, block, *_ in _alignment_rows(
        minimap2, ["-x", "asm20", "-D", "-c", "--secondary=yes", "-N", 30, "-t", threads, path, path]
    ):
        if q == t or int(matches) < 0.85 * int(block):
            continue
        coverage = min((int(qe) - int(qs)) / int(ql), (int(te) - int(ts)) / int(tl))
        if coverage >= 0.70:
            neighbors[int(q)].add(int(t))
            neighbors[int(t)].add(int(q))
    weights = dict(groups)
    removed, representatives = set(), []
    for index, weight in sorted(groups, key=lambda g: (-g[1], g[0])):
        if index not in removed:
            merged = neighbors[index] - removed
            representatives.append((index, weight + sum(weights[i] for i in merged)))
            removed.update(merged | {index})
    return sorted(representatives, key=lambda g: (-g[1], g[0]))


def _hierarchy(distances, cluster_distance, supercluster_distance):
    if len(distances) < 2:
        return [(1, 1)] * len(distances)
    distances = np.clip(distances, 0, 1)
    np.fill_diagonal(distances, 0)
    tree = linkage(squareform(distances, checks=False), method="average")
    clusters = fcluster(tree, cluster_distance, criterion="distance")
    superclusters = fcluster(tree, supercluster_distance, criterion="distance")
    return list(zip(clusters, superclusters))


def _mass_rank_labels(labels, support):
    """Rank each hierarchy level independently by summed discovery support."""
    labels = list(labels)
    totals = ({}, {})
    first = ({}, {})
    for i, (pair, value) in enumerate(zip(labels, support, strict=True)):
        for level, group in enumerate(pair):
            totals[level][group] = totals[level].get(group, 0) + value
            first[level].setdefault(group, i)
    ranks = [
        {group: i + 1 for i, group in enumerate(sorted(weights, key=lambda g: (-weights[g], first[level][g])))}
        for level, weights in enumerate(totals)
    ]
    return [(ranks[0][cluster], ranks[1][supercluster]) for cluster, supercluster in labels]


def _annotation_families(fasta, table):
    opener = gzip.open if str(fasta).endswith(".gz") else open
    families = {}
    with opener(fasta, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                accession, *tags = line[1:].split()
                label = next((tag[8:] for tag in tags if tag.startswith("classif=")), accession)
                families[accession] = label
    if table is not None:
        with open(table) as handle:
            for line in handle:
                columns = line.split()
                if len(columns) >= 2 and columns[0] in families:
                    families[columns[0]] = columns[1]
    return families


def _annotate(metadata, consensus_fasta, reference, table, minimap2, threads):
    families = _annotation_families(reference, table)
    best = {}
    for q, _, _, _, _, t, _, _, _, matches, block, *_ in _alignment_rows(
        minimap2, ["-x", "asm20", "-k", 11, "-w", 5, "-m", 30, "-s", 40, "-c", "-t", threads,
                   reference, consensus_fasta]
    ):
        matches, block = int(matches), int(block)
        if matches >= 150 and matches >= 0.70 * block:
            score = matches, matches / block, families[t]
            best[q] = max(best.get(q, score), score)
    for row in metadata:
        if row["lib_id"] in best:
            _, identity, family = best[row["lib_id"]]
            row.update(known_family=family, known_identity=round(identity, 8))


def _flat_background(sequence):
    """Recognize gaps and exact short-period tracts without a refinement profile."""
    if not sequence.strip("N"):
        return True
    # Use the same 1–50 bp short-lag range as monomer screening. A repeated
    # prefix only proposes the period. Every base must agree across the tract.
    period = sequence.find(sequence[:50], 1, 100)
    return period > 0 and sequence.startswith(sequence[period:])


def build_library(records, outdir, *, chunk_bp=5000, min_period=80, max_period=2000,
                  annotate_lib=None, annotation_table=None, minimap2=None, threads=1):
    """Build local REP templates and phase-independent SAT consensus multimers."""
    started = perf_counter()
    if not 80 <= min_period <= max_period <= 2000:
        raise ValueError("SAT periods must satisfy 80 <= min-period <= max-period <= 2000")
    if chunk_bp < 15 or threads < 1:
        raise ValueError("build-lib requires chunk-bp >= 15 and threads >= 1")
    if annotation_table is not None and annotate_lib is None:
        raise ValueError("an annotation table requires an annotation FASTA")
    records = ((name, (seq.decode("ascii") if isinstance(seq, bytes) else seq).upper()) for name, seq in records)
    # This order makes every fragment index a canonical tie key (source, offset).
    # Sequence content resolves duplicate names supplied directly to the Python API.
    records = sorted((name, seq) for name, seq in records if not _flat_background(seq))
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if not records:
        stats = dict(qc_status="no_signal", build_core_bp=0, build_cores=[], n_rep=0, n_sat=0,
                     library_bp=0, seconds=perf_counter() - started)
        for filename in ("centatom_lib.fa", "centatom_lib_meta.tsv"):
            (outdir / filename).unlink(missing_ok=True)
        (outdir / "build_lib_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
        return stats

    sat_candidates = _find_satellites(records, min_period, max_period)
    satellites = _satellite_representatives(sat_candidates)
    fragments, locations, rescued, periodic_excluded, containment_excluded = _screen_fragments(
        records, chunk_bp, min_period, max_period, satellites,
    )
    if rescued:
        # Preserve the existing representatives' support ordering and merge rescues as additional evidence.
        seeds = [_Satellite(s.source, s.start, s.unit, count, s.array_bp) for s, count, _ in satellites]
        satellites = _satellite_representatives(seeds + sorted(rescued, key=lambda s: -s.support))
        tandem_words = _satellite_words(satellites)
        retained = [(f, loc) for f, loc in zip(fragments, locations)
                    if not _satellite_containment(canonical_kmers(f, 12), tandem_words)]
        containment_excluded += len(fragments) - len(retained)
        fragments = [f for f, _ in retained]
        locations = [loc for _, loc in retained]

    # The fourth non-self neighbor sets the support floor of a five-fragment seed.
    threshold, groups, repeats = None, [], []
    rep_labels = []
    if len(fragments) >= 5:
        features = tfidf_matrix(fragments, k=15, sample_rate=8)
        threshold, adjacent = _rep_graph(features)
        groups = _greedy_clusters(adjacent)
        del adjacent
        with tempfile.TemporaryDirectory(prefix=".rep-", dir=outdir) as scratch:
            executable = resolve_minimap2(minimap2) if len(groups) > 1 else None
            repeats = _dereplicate_repeats(groups, fragments, Path(scratch) / "candidates.fa",
                                           executable, threads)[:250]
        indices = [index for index, _ in repeats]
        if indices:
            rep_labels = _hierarchy(_representative_distances(features, indices), 0.65, 0.90)

    sat_words = [words for _, _, words in satellites]
    sat_distance = np.zeros((len(sat_words), len(sat_words)))
    for i, words in enumerate(sat_words):
        for j, other in enumerate(sat_words[:i]):
            sat_distance[i, j] = sat_distance[j, i] = 1 - _jaccard(words, other)
    sat_labels = _hierarchy(sat_distance, 0.78, 0.90)

    rep_labels = _mass_rank_labels(rep_labels, (count for _, count in repeats))
    sat_labels = _mass_rank_labels(sat_labels, (count for _, count, _ in satellites))

    output, metadata = [], []

    def append(channel, index, sequence, period, labels, source, start, support, array_bp=""):
        cluster, supercluster = labels
        lib_id = f"DENOVO_{channel}_{index:03d}"
        output.append((lib_id, sequence))
        metadata.append(dict(lib_id=lib_id, channel=channel,
                             supercluster=f"{channel}_SC_{supercluster:03d}",
                             cluster=f"{channel}_C_{cluster:03d}", length_bp=len(sequence),
                             period_bp=period, known_family="", known_identity="",
                             source=source, source_start0=start, source_support=support, source_array_bp=array_bp))

    for number, ((index, support), labels) in enumerate(zip(repeats, rep_labels), 1):
        source, start = locations[index]
        append("REP", number, fragments[index], "", labels, source, start, support)
    for number, ((satellite, support, _), labels) in enumerate(zip(satellites, sat_labels), 1):
        period = len(satellite.unit)
        copies = max(3, round(5000 / period))
        append("SAT", number, satellite.unit * copies, period, labels, satellite.source, satellite.start, support, satellite.array_bp)
    if not output:
        raise ValueError("no repeat templates found in the supplied cores")

    consensus_fasta = outdir / "centatom_lib.fa"
    write_fasta(output, consensus_fasta)
    if annotate_lib is not None:
        _annotate(metadata, consensus_fasta, annotate_lib, annotation_table, resolve_minimap2(minimap2), threads)
    write_tsv(outdir / "centatom_lib_meta.tsv", list(metadata[0]), metadata)
    period_support = {}
    for row in metadata:
        if row["channel"] == "SAT":
            period_support[row["period_bp"]] = period_support.get(row["period_bp"], 0) + row["source_support"]
    stats = dict(build_core_bp=sum(len(seq) for _, seq in records), build_cores=[name for name, _ in records],
                 n_rep_fragments=len(fragments), n_rep_groups=len(groups), rep_cosine_threshold=threshold,
                 n_pure_satellite_fragments=periodic_excluded + containment_excluded,
                 n_sat_containment_fragments=containment_excluded, n_sat_periodic_fragments=periodic_excluded,
                 n_sat_fragment_rescues=len(rescued), n_sat_window_candidates=len(sat_candidates),
                 n_rep=len(repeats), n_sat=len(satellites), sat_periods_bp=sorted(period_support),
                 sat_period_support=period_support, library_bp=sum(len(seq) for _, seq in output),
                 n_annotated=sum(bool(row["known_family"]) for row in metadata), seconds=perf_counter() - started)
    (outdir / "build_lib_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    return stats
