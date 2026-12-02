"""Derive optional family labels from the published Col-CEN ATHILA annotations."""
import gzip

from centatom.io_utils import read_fasta, write_fasta
from acquire import CACHE, HERE, REF_FASTA

SOURCE = CACHE / 'colcen_ColCEN_ATHILA.gff3.gz'


def features():
    with gzip.open(SOURCE, 'rt') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            chrom, _, feature, start, end, _, strand, _, details = line.strip().split('\t')
            if feature != 'ATHILA_Gypsy_LTR_retrotransposon':
                continue
            attributes = dict(x.split('=', 1) for x in details.split(';') if '=' in x)
            yield chrom, int(start)-1, int(end), strand, attributes['ID'], attributes['phylo']


def main():
    coordinates = list(features())
    records = []
    with (HERE / 'evidence' / 'ColCEN_ATHILA_families.tsv').open('w') as labels:
        for chrom, sequence in read_fasta(REF_FASTA):
            for cname, start, end, strand, name, family in coordinates:
                if cname != chrom:
                    continue
                dna = sequence[start:end]
                if strand == '-':
                    dna = dna.translate(bytes.maketrans(b'ACGT', b'TGCA'))[::-1]
                records.append((name, dna))
                print(name, family, sep='\t', file=labels)
    assert len(records) == len(coordinates)
    write_fasta(records, HERE / 'evidence' / 'ColCEN_ATHILA.fa')


if __name__ == '__main__':
    main()
