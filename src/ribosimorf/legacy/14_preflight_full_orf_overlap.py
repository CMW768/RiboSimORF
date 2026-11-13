#!/usr/bin/env python3
"""Preview exact ORF sample and truth labels for the planned full RiboSimORF run.

Read-only against catalogs/config/results; does NOT generate FASTQ or modify the
simulator. Selection logic mirrors simulate_riboseq.py (2026-10-09 version).
Compares reproduced 100-ORF sample with already-created smoke truth (when present).
This checks genomic exonic overlap, not sequence indistinguishability or mapping.
"""

import argparse
import collections
import csv
import gzip
import heapq
import math
import random
from pathlib import Path

import yaml

TYPE_KEYS = ("canonical_CDS", "uORF", "uoORF", "intORF", "dORF", "doORF", "lncRNA", "processed_transcript")


def apportion(n, probs):
    raw = [n * float(x) for x in probs]
    base = [math.floor(x) for x in raw]
    rem = n - sum(base)
    for i in sorted(range(len(base)), key=lambda i: (raw[i]-base[i], -i), reverse=True)[:rem]:
        base[i] += 1
    return base


def validate_config(cfg):
    if cfg.get('species') != 'human':
        raise ValueError('This program audits the human catalog only.')
    counts = cfg.get('orf_counts', {})
    if set(counts) != set(TYPE_KEYS):
        raise ValueError('Mismatch in expected ORF types.')
    if any(not isinstance(v, int) or v < 0 for v in counts.values()):
        raise ValueError('Counts must be nonnegative integers.')
    if sum(counts.values()) != cfg.get('total_orfs'):
        raise ValueError('ORF counts do not sum to total_orfs.')
    if not 0 <= float(cfg['active_fraction']) <= 1:
        raise ValueError('Invalid active fraction.')
    if not isinstance(cfg['seed'], int) or cfg['seed'] < 0:
        raise ValueError('Invalid RNG seed.')


def load_candidates(catalog):
    by_type = {t: [] for t in TYPE_KEYS}
    seen = set()
    with gzip.open(catalog, 'rt', newline='', encoding='utf-8') as fin:
        rd = csv.DictReader(fin, delimiter='\t')
        expected = {'orf_id', 'orf_type', 'chrom', 'strand', 'blocks_1based_closed', 'orf_length_nt'}
        if expected - set(rd.fieldnames or []):
            raise ValueError('Missing catalog columns: ' + str(expected - set(rd.fieldnames or [])))
        for row in rd:
            oid = row['orf_id']
            if oid in seen:
                raise ValueError('Duplicate ID in catalog: '+oid)
            seen.add(oid)
            typ = row['orf_type']
            if typ not in by_type:
                raise ValueError('Unexpected ORF category: '+typ)
            if row['strand'] not in ('+', '-'):
                raise ValueError('Invalid strand for '+oid)
            by_type[typ].append(row)
    return by_type


def select(by_type, cfg, smoke=False):
    counts = cfg['orf_counts'].copy()
    if smoke:
        total = min(100, cfg['total_orfs'])
        scaled = apportion(total, [counts[t] / cfg['total_orfs'] for t in TYPE_KEYS])
        counts = dict(zip(TYPE_KEYS, scaled))
    else:
        total = cfg['total_orfs']
    rng = random.Random(int(cfg['seed']))
    if cfg.get('truth_assignment_mode', 'random') == 'canonical_only_active':
        helper = __import__('runpy').run_path(str(Path(__file__).with_name('canonical_control_sampler.py')))
        picked = helper['select_cross_type_safe'](by_type, counts, rng, TYPE_KEYS)
    else:
        picked = []
        for typ in TYPE_KEYS:
            if counts[typ] > len(by_type[typ]):
                raise ValueError(f'Not enough catalog ORFs in {typ}: {counts[typ]} requested, {len(by_type[typ])} available')
            picked.extend(rng.sample(by_type[typ], counts[typ]))
    rng.shuffle(picked)
    n_active = round(len(picked) * float(cfg['active_fraction']))
    if cfg.get('truth_assignment_mode', 'random') == 'canonical_only_active':
        active_ids = {x['orf_id'] for x in picked if x['orf_type'] == 'canonical_CDS'}
        if len(active_ids) != n_active:
            raise ValueError('Canonical count must equal n_active in canonical_only_active mode')
    else:
        active_ids = {x['orf_id'] for x in rng.sample(picked, n_active)}
    ac = [x for x in picked if x['orf_id'] in active_ids]
    rng.shuffle(ac)
    levels = {}
    lvl_counts = apportion(len(ac), cfg['coverage']['active_proportions'])
    ix = 0
    for level, n in zip(('high', 'medium', 'low'), lvl_counts):
        for row in ac[ix:ix+n]:
            levels[row['orf_id']] = level
        ix += n
    for row in picked:
        row['_state'] = 'active' if row['orf_id'] in active_ids else 'inactive'
        row['_group'] = levels.get(row['orf_id'], 'inactive')
    return picked


def verify_smoke(by_type, cfg, project):
    path = project / 'results' / f"human_smoke_seed{cfg['seed']}" / '02_ground_truth.tsv'
    if not path.is_file():
        return 'SKIPPED: smoke truth file not found (exact selection algorithm not cross-checked)'
    picked = select(by_type, cfg, smoke=True)
    with path.open('r', newline='', encoding='utf-8') as f:
        truth = list(csv.DictReader(f, delimiter='\t'))
    if len(picked) != len(truth):
        raise ValueError(f'Smoke preview mismatch: {len(picked)} vs {len(truth)} records')
    for i, (a, b) in enumerate(zip(picked, truth), 1):
        signature = (a['orf_id'], a['_state'], a['_group'])
        actual = (b['orf_id'], b['truth_state'], b['coverage_group'])
        if signature != actual:
            raise ValueError(f'Smoke selection mismatch at row {i}: preview={signature}, actual={actual}. STOP; sampler may differ from simulator.')
    return f'PASS: same selected ORF IDs, order, labels and coverage groups ({len(truth)} smoke ORFs)'


def get_exon_blocks(row):
    blocks = []
    for p in row['blocks_1based_closed'].split(';'):
        left, right = map(int, p.split('-'))
        if left < 1 or right < left:
            raise ValueError(f'Bad exon coordinates: {row["orf_id"]}')
        blocks.append((left, right))
    blocks.sort()
    if any(a[1] >= b[0] for a, b in zip(blocks, blocks[1:])):
        raise ValueError(f'Overlapping exon blocks in one ORF: {row["orf_id"]}')
    if sum(b-a+1 for a,b in blocks) != int(row['orf_length_nt']):
        raise ValueError(f'Exonic length mismatch: {row["orf_id"]}')
    return blocks


def overlapping_pairs(selected):
    chroms = collections.defaultdict(list)
    for row in selected:
        for a,b in get_exon_blocks(row):
            chroms[row['chrom']].append((a,b,row['orf_id']))
    overlaps = collections.defaultdict(int)
    for chrom, spans in chroms.items():
        spans.sort()
        live = {}
        heap = []
        for i, (a,b,oid) in enumerate(spans):
            while heap and heap[0][0] < a:
                _, j = heapq.heappop(heap)
                live.pop(j, None)
            for c,d,other in live.values():
                if other != oid:
                    bp = min(b,d) - max(a,c) + 1
                    if bp > 0:
                        overlaps[tuple(sorted((oid, other)))] += bp
            live[i] = (a,b,oid)
            heapq.heappush(heap, (b,i))
    return overlaps


def audit(project, cfg, by_type, rows):
    out = project / '.audit' / f"full_selection_preflight_seed{cfg['seed']}"
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f'Existing preflight outputs are not overwritten: {out}')
    out.mkdir(parents=True, exist_ok=True)
    manifest = out / 'selected_orfs_preview.tsv'
    with manifest.open('w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f, delimiter='\t')
        wr.writerow(('orf_id', 'orf_type', 'chrom', 'strand', 'blocks_1based_closed', 'truth_state', 'coverage_group'))
        for r in rows:
            wr.writerow((r['orf_id'], r['orf_type'], r['chrom'], r['strand'], r['blocks_1based_closed'], r['_state'], r['_group']))
    by_id = {r['orf_id']: r for r in rows}
    assert len(by_id) == len(rows)
    pairs = overlapping_pairs(rows)
    stats = collections.Counter()
    crossing_active, crossing_inactive = set(),set()
    same_overlapping = set()
    any_overlapping = set()
    pairs_path = out / 'overlap_pairs.tsv'
    with pairs_path.open('w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f, delimiter='\t')
        wr.writerow(('orf1_id','orf1_type','orf1_state','orf2_id','orf2_type','orf2_state','same_strand','overlap_exonic_bp','shared_pct_shorter_orf'))
        for (a,b),bp in sorted(pairs.items(),key=lambda kv:(-kv[1],kv[0])):
            A,B = by_id[a],by_id[b]
            same = A['strand'] == B['strand']
            any_overlapping.update((a,b))
            stats['total_pairs'] += 1
            stats['same_strand_pairs' if same else 'opposite_strand_pairs'] += 1
            if same:
                same_overlapping.update((a,b))
                sa,sb = A['_state'],B['_state']
                stats['same_'+ '-'.join(sorted((sa,sb)))] += 1
                if sa != sb:
                    crossing_active.add(a if sa == 'active' else b)
                    crossing_inactive.add(a if sa == 'inactive' else b)
            wr.writerow((a,A['orf_type'],A['_state'],b,B['orf_type'],B['_state'],
                         'yes' if same else 'no',bp,
                         f'{100*bp/min(int(A["orf_length_nt"]),int(B["orf_length_nt"])):.3f}'))
    n_active = sum(r['_state']=='active' for r in rows)
    n_inactive = len(rows)-n_active
    lines = [
        'FULL SELECTION PREFLIGHT: COMPLETED (NO READS GENERATED)',
        f'Seed: {cfg["seed"]}',
        f'Selected ORFs: {len(rows)} (active={n_active}, inactive={n_inactive})',
        f'Same-strand exonic overlap pairs: {stats["same_strand_pairs"]}',
        f'  active/inactive pairs: {stats["same_active-inactive"]}',
        f'  active/active pairs: {stats["same_active-active"]}',
        f'  inactive/inactive pairs: {stats["same_inactive-inactive"]}',
        f'Opposite-strand exonic overlap pairs: {stats["opposite_strand_pairs"]}',
        f'Active ORFs in active/inactive same-strand pairs: {len(crossing_active)}/{n_active}',
        f'Inactive ORFs in active/inactive same-strand pairs: {len(crossing_inactive)}/{n_inactive}',
        f'All ORFs with any exonic overlap: {len(any_overlapping)}/{len(rows)}',
        f'ORFs with same-strand exonic overlap: {len(same_overlapping)}/{len(rows)}',
        f'Selection manifest: {manifest}',
        f'Overlap pairs: {pairs_path}',
        'INTERPRETATION: Same-strand active/inactive exonic overlaps indicate potential label confounding, not necessarily sequence ambiguity.',
        'LIMITATION: No reads/P-sites are simulated in this step; genome-wide mapping ambiguity and background reads are not measured.',
        'LIMITATION: This preview mirrors the current simulator selection and must be repeated if sampler/config/random implementation changes.',
    ]
    rep=out/'selection_overlap_report.txt'
    rep.write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('\n'.join(lines))


def main():
    p = argparse.ArgumentParser(description='Exact full-set sampling preview and selected exonic overlap audit')
    p.add_argument('--project', required=True, type=Path)
    args = p.parse_args()
    project=args.project.resolve()
    cfg=yaml.safe_load((project/'config/simulation.yaml').read_text(encoding='utf-8'))
    validate_config(cfg)
    catalog=project/'reference/human/human_orf_catalog.tsv.gz'
    if not catalog.is_file():
        raise FileNotFoundError(catalog)
    by_type=load_candidates(catalog)
    smoke_result=verify_smoke(by_type,cfg,project)
    print('SMOKE SAMPLING REPLAY:',smoke_result,flush=True)
    # Avoid mistakenly accepting no cross-check when smoke file is missing.
    if not smoke_result.startswith('PASS:'):
        raise ValueError('Smoke-truth replay is required before the full selection preview.')
    rows=select(by_type,cfg)
    audit(project,cfg,by_type,rows)


if __name__ == '__main__':
    main()
