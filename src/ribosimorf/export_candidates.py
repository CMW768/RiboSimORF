#!/usr/bin/env python3
"""Convert RiboSimORF catalog to RibORF2 10-column genePred.

Input blocks_1based_closed contains exon intervals in inclusive 1-based
coordinates, e.g. 65565-65573;69037-70008.
Output genePred exonStarts is 0-based inclusive, exonEnds is 0-based exclusive.
"""
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path
import sys

REQUIRED = {'orf_id', 'orf_type', 'chrom', 'strand', 'blocks_1based_closed', 'orf_length_nt'}

def cli(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--catalog', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True, help='10-column genePred output')
    ap.add_argument('--map-output', type=Path, default=None, help='ID mapping table')
    ap.add_argument('--sam', type=Path, default=None, help='Optional SAM for contig check')
    ap.add_argument(
        '--riborf-iorf-tag',
        action='store_true',
        help='Use |iORF tag for intORF in RibORF training compatibility'
    )
    args = ap.parse_args(argv)
    output = args.output
    mapping = args.map_output or output.with_suffix('.id_map.tsv')
    if not args.catalog.is_file():
        ap.error(f'catalog missing: {args.catalog}')
    for dest in (output, mapping):
        if dest.exists():
            ap.error(f'refusing to overwrite existing file: {dest}')
    if output.resolve() == mapping.resolve():
        ap.error('output and mapping paths must differ')
    output.parent.mkdir(parents=True, exist_ok=True)
    mapping.parent.mkdir(parents=True, exist_ok=True)
    contigs = None
    if args.sam:
        if not args.sam.is_file():
            ap.error(f'SAM missing: {args.sam}')
        contigs = set()
        with args.sam.open('rt', encoding='utf-8') as fh:
            for line in fh:
                if not line.startswith('@'):
                    break
                if line.startswith('@SQ\t'):
                    for part in line.rstrip('\n').split('\t')[1:]:
                        if part.startswith('SN:'):
                            contigs.add(part[3:])
        if not contigs:
            ap.error('SAM has no @SQ contig header; cannot check chromosome naming')
    count = Counter()
    ids = set()
    problems = []
    gene_tmp = output.with_name(output.name + '.partial')
    map_tmp = mapping.with_name(mapping.name + '.partial')
    try:
        if gene_tmp.exists() or map_tmp.exists():
            ap.error('temporary output exists; inspect/remove it before retry')
        with gzip.open(args.catalog, 'rt', newline='', encoding='utf-8') as source, \
             gene_tmp.open('w', newline='', encoding='utf-8') as out, \
             map_tmp.open('w', newline='', encoding='utf-8') as mp:
            reader = csv.DictReader(source, delimiter='\t')
            if not reader.fieldnames or not REQUIRED.issubset(reader.fieldnames):
                raise ValueError(f'catalog columns missing {REQUIRED - set(reader.fieldnames or [])}')
            writer = csv.writer(out, delimiter='\t', lineterminator='\n')
            mapper = csv.writer(mp, delimiter='\t', lineterminator='\n')
            mapper.writerow(['original_orf_id', 'riborf_name', 'orf_type', 'chrom', 'blocks_1based_closed'])
            for lineno, rec in enumerate(reader, 2):
                oid = rec['orf_id']
                if not oid or oid in ids:
                    raise ValueError(f'empty or duplicate ORF ID at line {lineno}: {oid!r}')
                ids.add(oid)
                typ = rec['orf_type']
                strand = rec['strand']
                if strand not in ('+', '-'):
                    raise ValueError(f'bad strand at line {lineno}: {strand!r}')
                chrom = rec['chrom'].strip()
                if not chrom:
                    raise ValueError(f'empty chrom at line {lineno}')
                if not chrom.startswith('chr'):
                    chrom = 'chrM' if chrom in {'MT','M'} else 'chr' + chrom
                if contigs is not None and chrom not in contigs:
                    problems.append((oid, chrom))
                blocks = []
                for raw in rec['blocks_1based_closed'].split(';'):
                    if not raw:
                        raise ValueError(f'empty block at line {lineno}')
                    a, b = raw.split('-')
                    start, end = int(a), int(b)
                    if start < 1 or end < start:
                        raise ValueError(f'invalid 1-based closed block at line {lineno}: {raw}')
                    blocks.append((start-1, end))
                blocks.sort()
                if any(blocks[i-1][1] > blocks[i][0] for i in range(1,len(blocks))):
                    raise ValueError(f'overlapping exon blocks within {oid}')
                length = sum(e-s for s,e in blocks)
                if length != int(rec['orf_length_nt']):
                    raise ValueError(f'length disagreement for {oid}: blocks={length}, catalog={rec["orf_length_nt"]}')
                if length % 3:
                    raise ValueError(f'ORF length not divisible by 3 for {oid}: {length}')
                # Preserve source ID, add lowercase canonical cue used by the stock RibORF R training code.
                # Do NOT automatically equate RiboSimORF intORF with RibORF iORF.
                if typ == 'canonical_CDS':
                    name = f'{oid}|canonical'
                elif typ == 'intORF' and args.riborf_iorf_tag:
                    name = f'{oid}|iORF'
                else:
                    name = f'{oid}|{typ}'
                tx_start, tx_end = blocks[0][0], blocks[-1][1]
                writer.writerow([
                    name, chrom, strand, tx_start, tx_end, tx_start, tx_end,
                    len(blocks), ','.join(str(s) for s,e in blocks)+',',
                    ','.join(str(e) for s,e in blocks)+','
                ])
                mapper.writerow([oid, name, typ, chrom, rec['blocks_1based_closed']])
                count[typ] += 1
        if problems:
            sample = '; '.join(f'{oid}:{chrom}' for oid,chrom in problems[:6])
            raise ValueError(f'{len(problems)} catalog ORFs use chromosomes absent from SAM reference; examples: {sample}')
        gene_tmp.replace(output)
        map_tmp.replace(mapping)
    except Exception:
        gene_tmp.unlink(missing_ok=True)
        map_tmp.unlink(missing_ok=True)
        raise
    print('GENEPRED_CONVERSION: PASS')
    print(f'GenePred: {output}')
    print(f'ID map:   {mapping}')
    print(f'Total:    {sum(count.values())}')
    for typ, n in sorted(count.items()):
        print(f'  {typ}: {n}')
    print('RibORF positive training tag: |canonical for canonical_CDS')
    if args.riborf_iorf_tag:
        print('RibORF iORF training tag enabled for intORF')
        print('This is a tool compatibility label, not biological truth')
    else:
        print('Native intORF labels preserved')

if __name__ == '__main__':
    try:
        cli()
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        raise SystemExit(2)
