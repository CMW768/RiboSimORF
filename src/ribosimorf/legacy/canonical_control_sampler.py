"""Sampling helper for an experimental canonical-only-active RiboSimORF fork.

Select noncanonical ORFs first, then sample canonical CDSs that share no
same-strand exonic bases with the selected noncanonical ORFs. All noncanonical
ORFs are inactive, all selected canonical CDSs are active.
"""

import random
from collections import defaultdict

BIN_SIZE = 100000


def parse_blocks(row):
    raw = row["blocks_1based_closed"]
    blocks = []
    for entry in raw.split(";"):
        if not entry:
            continue
        a, sep, b = entry.partition("-")
        if sep != "-":
            raise ValueError("Malformed exon block for %s: %r" % (row.get("orf_id"), entry))
        a, b = int(a), int(b)
        if a < 1 or b < a:
            raise ValueError("Invalid exon block for %s: %s" % (row.get("orf_id"), entry))
        blocks.append((a, b))
    if not blocks:
        raise ValueError("No blocks for %s" % row.get("orf_id"))
    return blocks


def normalize_chrom(chrom):
    s = str(chrom)
    return s[3:] if s.startswith("chr") else s


def build_index(rows):
    bins = defaultdict(list)
    for row in rows:
        group = (normalize_chrom(row["chrom"]), row["strand"])
        for start, end in parse_blocks(row):
            for bucket in range(start // BIN_SIZE, end // BIN_SIZE + 1):
                bins[group + (bucket,)].append((start, end))
    return bins


def overlaps_index(row, index):
    group = (normalize_chrom(row["chrom"]), row["strand"])
    for start, end in parse_blocks(row):
        for bucket in range(start // BIN_SIZE, end // BIN_SIZE + 1):
            for other_start, other_end in index.get(group + (bucket,), ()):
                if start <= other_end and other_start <= end:
                    return True
    return False


def select_cross_type_safe(by_type, counts, rng, type_keys):
    """Deterministic given rng state and input. Does not change other types' ratios."""
    if type_keys[0] != "canonical_CDS":
        raise ValueError("Expected canonical_CDS as first TYPE_KEYS entry")
    if not isinstance(rng, random.Random):
        raise TypeError("Expected random.Random for matching the simulator's RNG")
    noncanonical = []
    for typ in type_keys:
        if typ == "canonical_CDS":
            continue
        wanted = int(counts[typ])
        available = by_type[typ]
        if wanted > len(available):
            raise ValueError("Insufficient %s candidates: need %d, have %d" % (typ, wanted, len(available)))
        noncanonical.extend(rng.sample(available, wanted))

    forbidden = build_index(noncanonical)
    canonical_pool = [row for row in by_type["canonical_CDS"] if not overlaps_index(row, forbidden)]
    want_canonical = int(counts["canonical_CDS"])
    if want_canonical > len(canonical_pool):
        raise ValueError(
            "Cannot sample %d canonical ORFs without same-strand exonic overlap "
            "with selected noncanonical ORFs: only %d canonical candidates remain. "
            "Reduce canonical count or redesign the candidate composition."
            % (want_canonical, len(canonical_pool))
        )
    canonical = rng.sample(canonical_pool, want_canonical)
    picked = canonical + noncanonical
    ids = [r["orf_id"] for r in picked]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate ORF IDs after controlled sampling")
    return picked
