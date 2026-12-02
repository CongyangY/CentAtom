"""Extract repeat-annotation evidence, keeping each annotated domain separate."""
import re

from openpyxl import load_workbook

from centatom.io_utils import read_bed, read_fasta, read_tsv, write_tsv
from acquire import CHROMOSOMES, HERE


def read_sheet(number):
    with_workbook = load_workbook(HERE / 'evidence' / f'Wlodzimierz_MOESM{number}.xlsx',
                                  read_only=True, data_only=True)
    try:
        rows = iter(with_workbook.active.values)
        header = next(rows)
        return [dict(zip(header, row)) for row in rows]
    finally:
        with_workbook.close()


def main():
    manifest = {(r['sample'], r['chrom']): r for r in read_tsv(HERE / 'chromosome_integrity.tsv')}
    domains = []
    for row in read_sheet(5):
        sample, chrom = row['Accession'], row['chr']
        if sample == 'Col-0' or (sample, chrom) not in manifest:
            continue
        start, end = row['start'], row['end']
        assert end - start == row['width']
        domains.append(dict(sample=sample, chrom=chrom, domain_id=row['region'], start0=start,
                            end0=end, source='Wlodzimierz2023_Table_S3',
                            published_fasta=row['fasta.name']))
    # The Wlodzimierz Col-0 FASTA differs from the Col-CEN v1.2 sequence used here.
    path = HERE.parent / 'arabidopsis_colcen' / 'truth_overlay.bed'
    for record, start, end, _ in read_bed(path):
        sample, chrom = record.split('/')
        if chrom in CHROMOSOMES:
            domains.append(dict(sample=sample, chrom=chrom, domain_id=1, start0=start,
                                end0=end, source='Naish2021_Table_S1',
                                published_fasta='Col-CEN_v1.2'))
    domains.sort(key=lambda row: (row['chrom'], row['sample'], row['start0']))
    domains_by_core = {(r['sample'], r['chrom']): [] for r in domains}
    assert domains_by_core.keys() == manifest.keys()
    for row in domains:
        domains_by_core[row['sample'], row['chrom']].append(row)
    gaps = []
    for key, rows in domains_by_core.items():
        record = manifest[key]
        seq = next(seq for name, seq in read_fasta(record['fasta_path']) if name == record['record'])
        for match in re.finditer(rb'[^ACGT]+', seq):
            s, e = match.span()
            distances = [max(0, r['start0'] - e, s - r['end0']) for r in rows]
            gaps.append(dict(sample=key[0], chrom=key[1], start0=s, end0=e,
                             bp=e-s, distance_to_nearest_published_domain_bp=min(distances)))
        for row in rows:
            s, e = row['start0'], row['end0']
            assert 0 <= s < e <= len(seq)
            row['ambiguous_bp'] = sum(e2 - s2 for s2, e2 in (m.span() for m in re.finditer(rb'[^ACGT]+', seq[s:e])))
    agp = HERE / 'evidence' / 'Ler-0_110x.ragtag.scaffold.CURATED.agp'
    agp_ends, agp_gaps = {}, set()
    for line in agp.read_text().splitlines():
        if line.startswith('#'):
            continue
        record, s, e, _, marker, *_ = line.split('\t')
        chrom = record.removesuffix('_RagTag')
        if chrom in CHROMOSOMES:
            agp_ends[chrom] = int(e)
            if marker in ('N', 'U'):
                agp_gaps.add((chrom, int(s) - 1, int(e)))
    assert agp_ends == {chrom: int(manifest['Ler-0', chrom]['length_bp']) for chrom in CHROMOSOMES}
    assert agp_gaps == {(r['chrom'], r['start0'], r['end0']) for r in gaps if r['sample'] == 'Ler-0'}
    write_tsv(HERE / 'published_domains.tsv', tuple(domains[0]), domains)
    write_tsv(HERE / 'assembly_gaps.tsv', tuple(gaps[0]), gaps)
    with (HERE / 'truth_overlay.bed').open('w') as out:
        out.write('# Published satellite domains, 0-based half-open. See published_domains.tsv.\n')
        for row in domains:
            print(f"{row['sample']}/{row['chrom']}", row['start0'], row['end0'],
                  f"domain_{row['domain_id']}", sep='\t', file=out)
    features = []
    for r in read_sheet(4):
        sample = r['Accession']
        for chrom in CHROMOSOMES:
            if (sample, chrom) not in manifest:
                continue
            n = chrom[-1]
            features.append(dict(sample=sample, chrom=chrom, published_fasta=r['fasta'].strip(),
                                 CEN178_monomers=r[f'CEN178 CEN{n}'],
                                 CEN178_sequence_group=r[f'CEN{n}'],
                                 HOR_score=r[f'CEN{n} HOR score'],
                                 ATHILA_intact=r[f'ATHILA.intact.CEN{n}'],
                                 ATHILA_solo_LTR=r[f'ATHILA.solo.CEN{n}']))
    features.sort(key=lambda r: (r['chrom'], r['sample']))
    write_tsv(HERE / 'published_features.tsv', tuple(features[0]), features)


if __name__ == '__main__':
    main()
