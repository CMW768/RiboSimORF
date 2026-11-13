#!/usr/bin/env python3
"""Minimal RiboSimORF simulator.

Input: fixed ORF catalog (TSV.GZ) + YAML.
Output: exactly three main deliverables and private read-level audit data.
Requires: Python >=3.9, PyYAML, NumPy. Never calls downstream ORF callers.
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import shutil
import gzip
import html
import io
import json
import math
import os
import random
import tempfile
from pathlib import Path

import numpy as np
import yaml

TYPE_KEYS = ("canonical_CDS", "uORF", "uoORF", "intORF", "dORF", "doORF", "lncRNA", "processed_transcript")
STOPS = {"TAA", "TAG", "TGA"}
DNA = "ACGT"


def check_config(cfg):
    if not isinstance(cfg, dict):
        raise ValueError("YAML must contain a mapping")
    if cfg.get("species") not in ("human", "mouse"):
        raise ValueError("species must be human or mouse")
    counts = cfg.get("orf_counts", {})
    if set(counts) != set(TYPE_KEYS):
        raise ValueError(f"orf_counts must contain exactly these types: {TYPE_KEYS}")
    if any(not isinstance(n, int) or n < 0 for n in counts.values()):
        raise ValueError("orf_counts must contain nonnegative integers")
    if sum(counts.values()) != cfg.get("total_orfs") or sum(counts.values()) <= 0:
        raise ValueError("sum(orf_counts) must equal total_orfs")
    for key in ("active_fraction", "dropout_fraction", "background_fraction", "sequencing_error_rate"):
        x = float(cfg[key])
        if not 0 <= x < 1:
            raise ValueError(f"{key} must be in [0, 1)")
    mode = cfg.get('truth_assignment_mode', 'random')
    if mode not in ('random', 'canonical_only_active'):
        raise ValueError('truth_assignment_mode must be random or canonical_only_active')
    if mode == 'canonical_only_active' and counts['canonical_CDS'] != round(cfg['total_orfs'] * float(cfg['active_fraction'])):
        raise ValueError('canonical_only_active requires canonical_CDS count = number of active ORFs')
    cov = cfg["coverage"]
    if any(float(cov["active"][level]) < 0 for level in ("high", "medium", "low")) or float(cov["inactive"]) < 0:
        raise ValueError("Coverage values must be nonnegative")
    vectors = {"coverage.active_proportions": cov["active_proportions"], "periodicity.active": cfg["periodicity"]["active"], "periodicity.inactive": cfg["periodicity"]["inactive"], "psite_jitter": cfg["psite_jitter"]}
    for name, probs in vectors.items():
        if len(probs) != 3 or any(float(p) < 0 for p in probs) or abs(sum(map(float, probs))-1) > 0.001:
            raise ValueError(f"{name} requires 3 nonnegative probabilities summing to 1")
    pause = cfg["pause"]
    if pause["apply_to"] not in ("active", "all", "none"):
        raise ValueError("pause.apply_to must be active/all/none")
    if not 0 <= float(pause["fraction"]) <= 1 or float(pause["enrichment"]) < 1:
        raise ValueError("invalid pause settings")
    if not cfg["read_lengths"] or any(not isinstance(n, int) or n < 18 or n > 45 for n in cfg["read_lengths"]):
        raise ValueError("read_lengths must be integer read lengths from 18 to 45")
    if cfg.get("output_format") != "fastq" or cfg.get("generate_truth") is not True or cfg.get("generate_qc_report") is not True:
        raise ValueError("required three outputs: FASTQ + truth + QC")
    if int(cfg["seed"]) < 0:
        raise ValueError("seed must be nonnegative")


def fasta_like_gzip_writer(path):
    """Deterministic gzip mtime, no embedded source filename."""
    raw = open(path, "wb")
    compressed = gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=5)
    txt = io.TextIOWrapper(compressed, encoding="utf-8", newline="")
    return raw, compressed, txt


def apportion(n, probs):
    raw = [n*float(x) for x in probs]
    base = [math.floor(x) for x in raw]
    rem = n - sum(base)
    for i in sorted(range(len(base)), key=lambda i: (raw[i]-base[i], -i), reverse=True)[:rem]:
        base[i] += 1
    return base


def weighted_choice3(rng, probs):
    u = rng.random()
    if u < probs[0]: return 0
    if u < probs[0]+probs[1]: return 1
    return 2


def parse_blocks(raw, strand):
    blocks = [tuple(map(int, x.split("-"))) for x in raw.split(";")]
    if any(a > b or a < 1 for a,b in blocks):
        raise ValueError("invalid genomic exon blocks")
    if sum(b-a+1 for a,b in blocks) == 0:
        raise ValueError("zero-length genomic ORF")
    return blocks if strand == "+" else blocks[::-1]


def tx_to_genome(blocks, strand, tx0):
    for a,b in blocks:
        n = b-a+1
        if tx0 < n:
            return a + tx0 if strand == "+" else b - tx0
        tx0 -= n
    raise ValueError("ORF-relative position beyond blocks")


def load_catalog(path, wanted_counts):
    by_type = {k: [] for k in TYPE_KEYS}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as src:
        rd = csv.DictReader(src, delimiter="\t")
        expected = {"orf_id", "orf_type", "chrom", "strand", "blocks_1based_closed", "orf_length_nt", "nt_sequence_5to3"}
        missing = expected - set(rd.fieldnames or [])
        if missing:
            raise ValueError(f"Catalog missing columns: {missing}")
        seen = set()
        for row in rd:
            typ = row["orf_type"]
            if typ not in by_type:
                raise ValueError(f"Unknown catalog type: {typ}")
            oid = row["orf_id"]
            if oid in seen:
                raise ValueError(f"Duplicate orf_id: {oid}")
            seen.add(oid)
            # validate all entries, not just sampled candidates
            seq = row["nt_sequence_5to3"].upper()
            if len(seq) != int(row["orf_length_nt"]) or len(seq)%3 or not seq.startswith("ATG") or seq[-3:] not in STOPS or any(x not in DNA for x in seq):
                raise ValueError(f"Invalid ORF nucleotide sequence: {oid}")
            if row["strand"] not in ("+", "-"):
                raise ValueError(f"Invalid strand: {oid}")
            bl = parse_blocks(row["blocks_1based_closed"], row["strand"])
            if sum(b-a+1 for a,b in bl) != len(seq):
                raise ValueError(f"Exon block length mismatch: {oid}")
            row["_blocks"] = bl
            row["_seq"] = seq
            expected_build = "GRCh38" if path.parent.name == "human" else "GRCm38"
            if row.get("reference_build") != expected_build:
                raise ValueError(f"Reference build mismatch for {oid}: {row.get('reference_build')!r}")
            expected_annotation = "GENCODE_v35" if expected_build == "GRCh38" else "GENCODE_vM25"
            if row.get("annotation_version") != expected_annotation:
                raise ValueError(f"Annotation mismatch for {oid}: {row.get('annotation_version')!r}")
            by_type[typ].append(row)
    for typ, needed in wanted_counts.items():
        if needed > len(by_type[typ]):
            raise ValueError(f"{typ} requires {needed} ORFs but only {len(by_type[typ])} available")
    return by_type


def draw_selection(by_type, cfg):
    """Replay the unmodified sampler/RNG, preserving smoke-test behavior."""
    rng = random.Random(int(cfg["seed"]))
    poisson_rng = np.random.default_rng(int(cfg["seed"]))
    if cfg.get('truth_assignment_mode', 'random') == 'canonical_only_active':
        helper = __import__('runpy').run_path(str(Path(__file__).with_name('canonical_control_sampler.py')))
        picked = helper['select_cross_type_safe'](by_type, cfg['orf_counts'], rng, TYPE_KEYS)
    else:
        picked = []
        for typ in TYPE_KEYS:
            picked.extend(rng.sample(by_type[typ], cfg["orf_counts"][typ]))
    rng.shuffle(picked)
    n_active = round(len(picked) * float(cfg["active_fraction"]))
    if cfg.get('truth_assignment_mode', 'random') == 'canonical_only_active':
        active_ids = {x['orf_id'] for x in picked if x['orf_type'] == 'canonical_CDS'}
        if len(active_ids) != n_active:
            raise ValueError('Canonical count must equal n_active in canonical_only_active mode')
    else:
        active_ids = {x["orf_id"] for x in rng.sample(picked, n_active)}
    ac = [x for x in picked if x["orf_id"] in active_ids]
    rng.shuffle(ac)
    levels = {}
    counts_lvl = apportion(len(ac), cfg["coverage"]["active_proportions"])
    ix = 0
    for level, n in zip(("high", "medium", "low"), counts_lvl):
        for row in ac[ix:ix+n]:
            levels[row["orf_id"]] = level
        ix += n
    return picked, active_ids, levels, rng, poisson_rng


def load_resolved_labels(project, cfg, picked, original_active, original_levels, manifest_path):
    """Fail closed on stale/inconsistent manifests; apply only verified states."""
    manifest_path = Path(manifest_path).resolve()
    preflight = project / ".audit" / f"full_selection_preflight_seed{cfg['seed']}"
    preview_path = preflight / "selected_orfs_preview.tsv"
    pairs_path = preflight / "overlap_pairs.tsv"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Truth-label manifest not found: {manifest_path}")
    if not preview_path.is_file() or not pairs_path.is_file():
        raise FileNotFoundError("Original selection preview/pairs absent; rerun steps 14 and 15")

    def read_tsv(path, required):
        with path.open("r", newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(f"Missing columns in {path}: {required-set(reader.fieldnames or [])}")
            return list(reader)

    preview = read_tsv(preview_path, {"orf_id", "orf_type", "chrom", "strand", "blocks_1based_closed", "truth_state", "coverage_group"})
    labels = read_tsv(manifest_path, {"orf_id", "truth_state", "overlap_component_id", "overlap_component_size", "label_changed"})
    if len(picked) != len(preview) or len(picked) != len(labels):
        raise ValueError("Manifest/preview lengths differ from newly sampled ORFs")
    all_ids = set()
    new_states = {}
    components = collections.defaultdict(list)
    component_sizes = {}
    changed = collections.Counter()
    for n, (row, old, new) in enumerate(zip(picked, preview, labels), 1):
        oid = row["orf_id"]
        if oid in all_ids or oid != old["orf_id"] or oid != new["orf_id"]:
            raise ValueError(f"Selected ORF ID/order mismatch at position {n}: {oid!r}")
        all_ids.add(oid)
        actual_original_state = "active" if oid in original_active else "inactive"
        actual_original_group = original_levels.get(oid, "inactive")
        for key in ("orf_type", "chrom", "strand", "blocks_1based_closed"):
            if row[key] != old[key]:
                raise ValueError(f"Stale selection preview: {key} differs for {oid}")
        if actual_original_state != old["truth_state"] or actual_original_group != old["coverage_group"]:
            raise ValueError(f"Stale selection preview: original state/group differs for {oid}")
        state = new["truth_state"]
        if state not in ("active", "inactive"):
            raise ValueError(f"Invalid resolved truth_state for {oid}: {state!r}")
        flag = new["label_changed"]
        if flag not in ("0", "1") or (flag == "1") != (state != actual_original_state):
            raise ValueError(f"Incorrect label_changed flag for {oid}")
        comp = new["overlap_component_id"]
        size = int(new["overlap_component_size"])
        if not comp or size < 1:
            raise ValueError(f"Invalid overlap component for {oid}")
        if comp in component_sizes and component_sizes[comp] != size:
            raise ValueError(f"Inconsistent overlap component size {comp}")
        component_sizes[comp] = size
        components[comp].append(oid)
        new_states[oid] = state
        if state != actual_original_state:
            changed[(actual_original_state, state)] += 1

    for comp, members in components.items():
        if len(members) != component_sizes[comp] or len({new_states[oid] for oid in members}) != 1:
            raise ValueError(f"Unresolved/inconsistent overlap component {comp}")
    if sum(s == "active" for s in new_states.values()) != round(len(picked) * float(cfg["active_fraction"])):
        raise ValueError("Resolved active count differs from config")

    pairs = read_tsv(pairs_path, {"orf1_id", "orf2_id", "same_strand", "overlap_exonic_bp"})
    conflicting = 0
    for pair in pairs:
        a, b = pair["orf1_id"], pair["orf2_id"]
        if a == b or a not in new_states or b not in new_states:
            raise ValueError(f"Invalid overlap pair {a}/{b}")
        if pair["same_strand"] not in ("yes", "no"):
            raise ValueError("Invalid same_strand value")
        if pair["same_strand"] == "yes":
            if new_states[a] != new_states[b]:
                conflicting += 1
    if conflicting:
        raise ValueError(f"Resolved manifest still has {conflicting} same-strand mixed-truth overlaps")

    # Retain levels for unmodified actives; refill exact tier quotas for newly activated ORFs.
    new_active = {oid for oid, state in new_states.items() if state == "active"}
    levels = {oid: level for oid, level in original_levels.items() if oid in new_active}
    target = dict(zip(("high", "medium", "low"), apportion(len(new_active), cfg["coverage"]["active_proportions"])))
    retained = collections.Counter(levels.values())
    deficits = {key: target[key] - retained[key] for key in target}
    if any(x < 0 for x in deficits.values()):
        raise ValueError("Coverage tier overfilled after label resolution")
    added = sorted(new_active - original_active)
    if sum(deficits.values()) != len(added):
        raise ValueError("Newly active count and available coverage tiers disagree")
    independent_rng = random.Random(int(cfg["seed"]) + 161009)
    independent_rng.shuffle(added)
    pos = 0
    for level in ("high", "medium", "low"):
        for oid in added[pos:pos+deficits[level]]:
            levels[oid] = level
        pos += deficits[level]
    if len(levels) != len(new_active) or collections.Counter(levels.values()) != collections.Counter(target):
        raise ValueError("Exact active coverage tier proportions could not be restored")
    stats = {
        "applied": True,
        "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        "changed_active_to_inactive": changed[("active", "inactive")],
        "changed_inactive_to_active": changed[("inactive", "active")],
        "remaining_same_strand_mixed_pairs": conflicting,
        "active_coverage_group_orfs": {level: target[level] for level in ("high", "medium", "low")},
    }
    return new_active, levels, stats


def mutate(seq, rng, rate):
    if rate <= 0:
        return seq, 0
    result = list(seq)
    errors = 0
    for i,c in enumerate(result):
        if rng.random() < rate:
            result[i] = DNA[(DNA.index(c) + rng.randint(1,3))%4]
            errors += 1
    return "".join(result), errors


def draw_codon(rng, pausing, nonpausing, enrichment):
    if not pausing:
        return rng.choice(nonpausing)
    w_pause = len(pausing) * enrichment
    if nonpausing and rng.random() >= w_pause/(w_pause+len(nonpausing)):
        return rng.choice(nonpausing)
    return rng.choice(pausing)


def html_table(headers, rows):
    th = "".join(f"<th>{html.escape(str(v))}</th>" for v in headers)
    body = "".join("<tr>"+"".join(f"<td>{html.escape(str(v))}</td>" for v in row)+"</tr>" for row in rows)
    return f"<table><thead><tr>{th}</tr></thead><tbody>{body}</tbody></table>"


def write_html(path, cfg, metrics, warnings):
    counts = metrics["counts"]
    total_signal = counts.get("active",0)+counts.get("inactive",0)
    total_reads = sum(counts.values())
    def pct(a,b): return "N/A" if not b else f"{a/b:.3%}"
    total_jitter=sum(metrics["jitter"].values())
    total_nt=metrics["base_total"]
    rows = [
        ("Selected ORFs", cfg["total_orfs"], metrics["selected_orfs"], "PASS" if cfg["total_orfs"] == metrics["selected_orfs"] else "FAIL"),
        ("Active ORFs", f"{cfg['active_fraction']:.1%} target", metrics["active_orfs"], "Exact allocation"),
        ("Background fraction", f"{cfg['background_fraction']:.2%}", pct(counts.get("background",0),total_reads), "Quantized by count"),
        ("Active frame 0", cfg["periodicity"]["active"][0], pct(metrics["frame"]["active"][0],counts.get("active",0)), "Stochastic"),
        ("Inactive frame 0", cfg["periodicity"]["inactive"][0], pct(metrics["frame"]["inactive"][0],counts.get("inactive",0)), "Stochastic"),
        ("P-site dropout (selected codons)", cfg["dropout_fraction"], pct(metrics["dropped_codons"], metrics["coding_codons"]), "Stochastic"),
        ("Pause codon fraction among usable sites", cfg["pause"]["fraction"], pct(metrics["pause_codons"],metrics["usable_codons"]), "Rounded per ORF"),
        ("Pause weight multiplier", cfg["pause"]["enrichment"], f"{metrics['observed_pause_enrichment']:.3f}×" if metrics["observed_pause_enrichment"] is not None else "N/A", "Observed value is not identical to sampling weight"),
        ("Simulated active ORFs with 0 reads", "possible for low coverage", metrics["active_zero_reads"], "Report only"),
        ("Exact duplicate genomic ORFs among selected", 0, 0, "Catalog prefiltered; distinct overlapping ORFs still possible"),
        ("Sequencing substitution rate", cfg["sequencing_error_rate"], pct(metrics["base_substitutions"], total_nt), "Stochastic"),
    ]
    for group in ("active.high", "active.medium", "active.low", "inactive"):
        target = cfg["coverage"]["active"][group.split(".")[1]] if group.startswith("active.") else cfg["coverage"]["inactive"]
        den = metrics["coverage_usable_codons"].get(group,0)
        obs = (metrics["coverage_reads"].get(group,0)/den) if den else 0
        rows.append(("RPF/codon: "+group, target, f"{obs:.3f}", "Poisson sampling"))
    for state in ("active", "inactive"):
        n=counts.get(state,0)
        for frame in (0,1,2):
            rows.append((f"{state} frame{frame}", f"{cfg['periodicity'][state][frame]:.2%}", pct(metrics["frame"][state][frame],n), "Stochastic"))
    for idx, shift in enumerate((-1,0,1)):
        rows.append((f"P-site jitter {shift:+d}",f"{cfg['psite_jitter'][idx]:.2%}",pct(metrics["jitter"].get(str(shift),0),total_jitter),"Stochastic"))
    for L in cfg["read_lengths"]:
        rows.append((f"Read length {L} nt",f"Uniform: {1/len(cfg['read_lengths']):.2%}",pct(metrics["read_lengths"].get(str(L),0),total_reads),"Stochastic"))
    for typ in TYPE_KEYS:
        rows.append((f"ORF type {typ}",cfg["orf_counts"][typ],metrics["orf_types"].get(typ,0),"Exact allocation"))
    title = f"RiboSimORF simulation · {cfg['species']} · seed {cfg['seed']}"
    details = [
        ("Active reads", counts.get("active",0)), ("Inactive reads", counts.get("inactive",0)),
        ("Background reads", counts.get("background",0)), ("Total reads", total_reads),
        ("FASTQ coordinate convention", "Reads are emitted 5′→3′ in transcript orientation; may span exon junctions"),
        ("Ground truth", "Simulation-assigned active/inactive status, not publication translation evidence"),
        ("Pause semantics", "P-site codon selection weighted; realized enrichment is stochastic and boundary-dependent"),
        ("Dropout semantics", "P-site codon selection excluded, not absence of full-length read coverage"),
        ("Background semantics", "Uniformly sampled fragments from nonselected ORF transcripts, no induced periodicity"),
        ("FASTQ quality", "Constant Phred quality I (=40), with independent simulated substitutions"),
        ("Audit", "internal/read_origin.tsv.gz and internal/pause_sites.tsv.gz preserve read / pause provenance"),
        ("Resolved labels", "YES; same-strand active/inactive overlap conflicts = 0" if metrics.get("truth_label_resolution",{}).get("applied") else "NO"),
        ("Resolved manifest SHA256", metrics.get("truth_label_resolution",{}).get("manifest_sha256", "N/A")),
    ]
    warnings_text = "".join(f"<li>{html.escape(w)}</li>" for w in warnings)
    document = f'''<!doctype html><html lang="zh"><head><meta charset="utf-8"><title>{html.escape(title)}</title>
<style>body{{font:15px/1.65 system-ui,sans-serif;max-width:1080px;margin:36px auto;padding:0 20px;color:#253041}}h1,h2{{color:#18394d}}table{{border-collapse:collapse;width:100%;margin:16px 0}}td,th{{border-bottom:1px solid #ddd;text-align:left;padding:8px}}th{{background:#f1f5f8}}code,pre{{background:#f1f5f8;padding:4px}}.warn{{border-left:4px solid #aa7937;padding:8px 15px;background:#faf7f0}}</style></head>
<body><h1>{html.escape(title)}</h1><p><b>Reference:</b> {html.escape(cfg['species'])} fixed catalog</p>
<h2>Simulation validation</h2>{html_table(['Parameter', 'Target', 'Actual', 'Interpretation'],rows)}
<h2>Counts and definitions</h2>{html_table(['Item','Result'],details)}
<h2>Limitations / QC caveats</h2><div class="warn"><ul>{warnings_text}</ul></div>
<h2>Configuration snapshot</h2><pre>{html.escape(yaml.safe_dump(cfg,allow_unicode=True,sort_keys=False))}</pre></body></html>'''
    path.write_text(document, encoding="utf-8")


def run(project, config_path, outdir=None, smoke_test=False, resolved_labels=None):
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    check_config(cfg)
    if smoke_test:
        # Sample 100 ORFs in the same proportions as the requested full run.
        original_total=cfg["total_orfs"]
        new_total=min(100,original_total)
        scaled=apportion(new_total,[cfg["orf_counts"][typ]/original_total for typ in TYPE_KEYS])
        cfg["total_orfs"]=new_total
        cfg["orf_counts"]={typ:n for typ,n in zip(TYPE_KEYS,scaled)}
        check_config(cfg)
    catalog = project / "reference" / cfg["species"] / ("human_orf_catalog.tsv.gz" if cfg["species"]=="human" else "mouse_orf_catalog.tsv.gz")
    if not catalog.is_file():
        raise FileNotFoundError(f"Fixed catalog not available: {catalog}")
    by_type = load_catalog(catalog, cfg["orf_counts"])
    picked, active_ids, levels, rng, poisson_rng = draw_selection(by_type, cfg)
    n_active = len(active_ids)
    truth_resolution = None
    if resolved_labels is not None:
        if smoke_test:
            raise ValueError("Resolved full-run labels cannot be used in --smoke-test")
        active_ids, levels, truth_resolution = load_resolved_labels(
            project, cfg, picked, active_ids, levels, resolved_labels)
        n_active = len(active_ids)
        print("RESOLVED TRUTH INTEGRATED: "
              f"active={n_active}, changed={truth_resolution['changed_active_to_inactive'] + truth_resolution['changed_inactive_to_active']}, "
              f"remaining same-strand conflicting overlaps={truth_resolution['remaining_same_strand_mixed_pairs']}", flush=True)
    elif not smoke_test and (project / ".audit" / f"overlap_resolved_seed{cfg['seed']}" / "resolved_truth_labels.tsv").is_file():
        raise ValueError("A resolved manifest exists; use --resolved-labels PATH for the full simulation to prevent accidental raw labels")
    out = outdir or project / "results" / (f"{cfg['species']}_smoke_seed{cfg['seed']}" if smoke_test else f"{cfg['species']}_seed{cfg['seed']}")
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f"Output directory not empty: {out} (protecting past runs)")
    out.mkdir(parents=True,exist_ok=True)
    internal=out/"internal";internal.mkdir(exist_ok=True)
    if truth_resolution is not None:
        shutil.copyfile(Path(resolved_labels), internal / "resolved_truth_labels.tsv")
        (internal / "resolved_manifest_sha256.txt").write_text(truth_resolution["manifest_sha256"] + "\n", encoding="utf-8")
    main_fastq=out/"01_simulated.fastq.gz"
    main_truth=out/"02_ground_truth.tsv"
    main_report=out/"03_simulation_report.html"
    origin_path=internal/"read_origin.tsv.gz"
    pause_path=internal/"pause_sites.tsv.gz"
    warnings=["同链所选 ORF 的 active/inactive 重叠真值冲突已按 manifest 检查并避免；同标签重叠、反链重叠和背景/未选中 ORF 的混淆仍可能存在。" if truth_resolution else "不同 ORF 可能部分重叠，active 信号可以进入 inactive 候选；此版本不把所有重叠 ORF 强制删除。",
              "本报告的统计来自模拟器生成事件；独立重建 FASTQ 与基因组比对尚需下游验证。",
              "暂停富集倍数为抽样权重，并非每条 ORF 观测覆盖度都精确达到该倍数。"]
    metrics={"selected_orfs":len(picked),"active_orfs":n_active,"truth_label_resolution":truth_resolution or {"applied": False},"counts":collections.Counter(),
             "frame":{"active":[0,0,0],"inactive":[0,0,0]},"dropped_codons":0,
             "coding_codons":0,"pause_codons":0,"usable_codons":0,"active_zero_reads":0,
             "observed_pause_enrichment":None,"orf_types":collections.Counter(),
             "coverage_reads":collections.Counter(),"coverage_usable_codons":collections.Counter(),
             "read_lengths":collections.Counter(),"jitter":collections.Counter(),
             "base_total":0,"base_substitutions":0}
    # totals weighted by number of eligible codons in pause-enabled ORFs
    n_pause_hits = n_other_hits = n_pause_sites = n_other_sites = 0
    fqraw, fqgz, fq = fasta_like_gzip_writer(main_fastq)
    oraw, ogz, orig = fasta_like_gzip_writer(origin_path)
    praw, pgz, pouts = fasta_like_gzip_writer(pause_path)
    truth_fields=("orf_id","orf_type","source_type","chrom","strand","transcript_id","blocks_1based_closed","orf_length_nt","truth_state","coverage_group","coverage_target_rpf_per_codon","simulated_reads","frame0_reads","frame1_reads","frame2_reads","eligible_coding_codons","dropout_codons","pause_codons","pause_codon_indices_0based","pause_hits","other_hits","overlap_note")
    rdfields=("read_id","source_orf_id","source_state","source_type","true_frame","read_start_orf_offset_0based","read_5prime_genome_1based","psite_orf_offset_0based","psite_genome_1based","psite_codon_index_0based","read_length","psite_offset_on_read","psite_jitter","substitutions")
    pausefields=("orf_id","codon_index_0based","psite_reference_genome_1based")
    origin_wr=csv.DictWriter(orig,fieldnames=rdfields,delimiter="\t"); origin_wr.writeheader()
    pause_wr=csv.DictWriter(pouts,fieldnames=pausefields,delimiter="\t");pause_wr.writeheader()
    read_id=0
    selected_ids={x["orf_id"] for x in picked}
    try:
        with open(main_truth,"w",newline="",encoding="utf-8") as truthfile:
            tw=csv.DictWriter(truthfile,fieldnames=truth_fields,delimiter="\t");tw.writeheader()
            for j,row in enumerate(picked,1):
                metrics["orf_types"][row["orf_type"]]+=1
                seq=row["_seq"]
                bl=row["_blocks"]
                n_coding=len(seq)//3-1 # terminal stop has no elongating ribosome P-site
                state="active" if row["orf_id"] in active_ids else "inactive"
                group=levels[row["orf_id"]] if state=="active" else "inactive"
                target_cov=float(cfg["coverage"]["active"][group]) if state=="active" else float(cfg["coverage"]["inactive"])
                coding_indices=list(range(n_coding))
                # exclude codons that cannot support ANY configured read: prevent infinite rejection
                min_len=min(cfg["read_lengths"])
                eligible=[k for k in coding_indices if (3*k-12>=0 and 3*k-12+min_len<=len(seq))]
                if not eligible and target_cov>0:
                    raise ValueError(f"No codon supports a read within ORF {row['orf_id']}")
                n_drop=min(len(eligible),round(len(eligible)*float(cfg["dropout_fraction"])))
                dropped=set(rng.sample(eligible,n_drop))
                usable=[k for k in eligible if k not in dropped]
                if not usable and target_cov>0:
                    raise ValueError(f"No available codons after dropout: {row['orf_id']}")
                pause=cfg["pause"]
                pause_on=bool(pause["enabled"]) and pause["apply_to"] in ("all",state)
                n_pause=min(len(usable),round(len(usable)*float(pause["fraction"]))) if pause_on else 0
                pause_sites=set(rng.sample(usable,n_pause)) if n_pause else set()
                psite_candidates=list(pause_sites)
                other_candidates=[k for k in usable if k not in pause_sites]
                for k in sorted(pause_sites):
                    pause_wr.writerow({"orf_id":row["orf_id"],"codon_index_0based":k,"psite_reference_genome_1based":tx_to_genome(bl,row["strand"],3*k)})
                metrics["coding_codons"]+=len(eligible)
                metrics["dropped_codons"]+=n_drop
                if pause_on:
                    metrics["pause_codons"]+=n_pause
                    metrics["usable_codons"]+=len(usable)
                    n_pause_sites+=n_pause
                    n_other_sites+=len(usable)-n_pause
                # Coverage is mean reads per usable P-site codon, not transcript expression
                want=int(poisson_rng.poisson(target_cov*len(usable)))
                fcounts=[0,0,0]; real=0; pause_hits=other_hits=0
                prob=cfg["periodicity"][state]
                coverage_key=f"active.{group}" if state=="active" else "inactive"
                metrics["coverage_usable_codons"][coverage_key]+=len(usable)
                for _ in range(want):
                    for attempt in range(1000):
                        k=draw_codon(rng,psite_candidates,other_candidates,float(pause["enrichment"]))
                        L=rng.choice(cfg["read_lengths"])
                        frame=weighted_choice3(rng,prob)
                        jitter=(-1,0,1)[weighted_choice3(rng,cfg["psite_jitter"])]
                        # 12/13 P-site offset measured from 5' end (read orientation)
                        nominal_offset=(12 if L in (27,28,29) else 13 if L==30 else L//2-2)
                        psite_pos=3*k+frame
                        start=psite_pos-(nominal_offset+jitter)
                        if 0<=start and start+L<=len(seq):break
                    else:
                        raise RuntimeError(f"Unable to position read for {row['orf_id']}")
                    read_seq, errors=mutate(seq[start:start+L],rng,float(cfg["sequencing_error_rate"]))
                    read_id+=1
                    rid=f"R{read_id:012d}"
                    fq.write(f"@{rid}\n{read_seq}\n+\n{'I'*L}\n")
                    origin_wr.writerow({"read_id":rid,"source_orf_id":row["orf_id"],"source_state":state,"source_type":row["orf_type"],
                        "read_start_orf_offset_0based":start,"read_5prime_genome_1based":tx_to_genome(bl,row["strand"],start),
                        "true_frame":frame,"psite_orf_offset_0based":psite_pos,"psite_genome_1based":tx_to_genome(bl,row["strand"],psite_pos),
                        "psite_codon_index_0based":k,"read_length":L,"psite_offset_on_read":nominal_offset+jitter,"psite_jitter":jitter,"substitutions":errors})
                    metrics["counts"][state]+=1
                    metrics["coverage_reads"][coverage_key]+=1
                    metrics["read_lengths"][str(L)]+=1
                    metrics["jitter"][str(jitter)]+=1
                    metrics["base_total"]+=L
                    metrics["base_substitutions"]+=errors
                    metrics["frame"][state][frame]+=1
                    fcounts[frame]+=1;real+=1
                    if pause_on:
                        if k in pause_sites:pause_hits+=1;n_pause_hits+=1
                        else:other_hits+=1;n_other_hits+=1
                if state=="active" and not real:
                    metrics["active_zero_reads"]+=1
                tw.writerow({
                    "orf_id":row["orf_id"],"orf_type":row["orf_type"],"source_type":row["source_type"],
                    "chrom":row["chrom"],"strand":row["strand"],"transcript_id":row.get("transcript_id",""),
                    "blocks_1based_closed":row["blocks_1based_closed"],"orf_length_nt":len(seq),"truth_state":state,
                    "coverage_group":group,"coverage_target_rpf_per_codon":target_cov,"simulated_reads":real,
                    "frame0_reads":fcounts[0],"frame1_reads":fcounts[1],"frame2_reads":fcounts[2],
                    "eligible_coding_codons":len(eligible),"dropout_codons":n_drop,"pause_codons":n_pause,
                    "pause_codon_indices_0based":";".join(map(str,sorted(pause_sites))),
                    "pause_hits":pause_hits,"other_hits":other_hits,"overlap_note":"other genomic ORFs may overlap; inspect before method evaluation"})
                if j % 1000 == 0:
                    print(f"Simulated ORFs: {j}/{len(picked)}, signal reads: {read_id}",flush=True)
        # add non-periodic background from *unselected* ORF sequences
        signal_reads=read_id
        n_bg=round(signal_reads*float(cfg["background_fraction"])/(1-float(cfg["background_fraction"])))
        bgpool=[x for rows in by_type.values() for x in rows if x["orf_id"] not in selected_ids and len(x["_seq"])>=max(cfg["read_lengths"])]
        if n_bg and not bgpool:
            raise ValueError("Not enough unselected ORFs to draw background reads")
        for _ in range(n_bg):
            src=rng.choice(bgpool); seq=src["_seq"];L=rng.choice(cfg["read_lengths"])
            start=rng.randint(0,len(seq)-L)
            read_seq,errors=mutate(seq[start:start+L],rng,float(cfg["sequencing_error_rate"]))
            read_id+=1;rid=f"R{read_id:012d}"
            fq.write(f"@{rid}\n{read_seq}\n+\n{'I'*L}\n")
            origin_wr.writerow({"read_id":rid,"source_orf_id":src["orf_id"],"source_state":"background","source_type":src["orf_type"],
                "read_start_orf_offset_0based":start,"read_5prime_genome_1based":tx_to_genome(src["_blocks"],src["strand"],start),
                "true_frame":"","psite_orf_offset_0based":"","psite_genome_1based":"","psite_codon_index_0based":"","read_length":L,"psite_offset_on_read":"","psite_jitter":"","substitutions":errors})
            metrics["counts"]["background"]+=1
            metrics["read_lengths"][str(L)]+=1
            metrics["base_total"]+=L
            metrics["base_substitutions"]+=errors
    finally:
        for t in (fq, orig, pouts):t.flush();t.close()
        for f in (fqraw,oraw,praw):f.close()
    if n_pause_sites>0 and n_other_sites>0 and n_other_hits>0:
        metrics["observed_pause_enrichment"]=(n_pause_hits/n_pause_sites)/(n_other_hits/n_other_sites)
    for key in ("counts","orf_types","coverage_reads","coverage_usable_codons","read_lengths","jitter"):
        metrics[key]=dict(metrics[key])
    (internal/"qc_metrics.json").write_text(json.dumps(metrics,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    write_html(main_report,cfg,metrics,warnings)
    print(f"SUCCESS: {out}")
    for p in (main_fastq,main_truth,main_report):print(f"OUTPUT: {p} ({p.stat().st_size} bytes)")
    print("INTERNAL: audit tables and QC metrics available in",internal)
    return out


def main():
    p=argparse.ArgumentParser(description="Minimal fixed-reference RiboSimORF simulator")
    p.add_argument("--project",required=True,type=Path)
    p.add_argument("--config",type=Path,default=None)
    p.add_argument("--output",type=Path,default=None)
    p.add_argument("--validate-only",action="store_true",help="Validate configuration and whole catalog, without generating reads")
    p.add_argument("--smoke-test",action="store_true",help="Simulate up to 100 ORFs into separate smoke results; do not modify YAML")
    p.add_argument("--resolved-labels",type=Path,default=None,help="Verified overlap-resolved full selection manifest; keeps 10,000 IDs, updates truth labels and coverage tiers")
    args=p.parse_args()
    project=args.project.resolve()
    config_path=args.config if args.config else project/"config/simulation.yaml"
    if args.validate_only:
        if args.smoke_test:
            raise ValueError("--validate-only and --smoke-test cannot be combined")
        cfg=yaml.safe_load(config_path.read_text(encoding="utf-8"))
        check_config(cfg)
        catalog=project/"reference"/cfg["species"]/("human_orf_catalog.tsv.gz" if cfg["species"]=="human" else "mouse_orf_catalog.tsv.gz")
        by_type=load_catalog(catalog,cfg["orf_counts"])
        print("PREFLIGHT PASS: configuration and full catalog checked; no reads generated")
        for typ in TYPE_KEYS:
            print(f"{typ}: available={len(by_type[typ])}, requested={cfg['orf_counts'][typ]}")
        if args.resolved_labels is not None:
            picked, active_ids, levels, _, _ = draw_selection(by_type, cfg)
            active_ids, levels, audit = load_resolved_labels(project, cfg, picked, active_ids, levels, args.resolved_labels)
            print("RESOLVED LABEL PREFLIGHT PASS (NO READS GENERATED)")
            print(f"ORFs: {len(picked)}; active: {len(active_ids)}; inactive: {len(picked)-len(active_ids)}")
            print(f"Changed active -> inactive: {audit['changed_active_to_inactive']}")
            print(f"Changed inactive -> active: {audit['changed_inactive_to_active']}")
            print(f"Same-strand active/inactive overlap conflicts: {audit['remaining_same_strand_mixed_pairs']}")
            print(f"Active coverage-group counts: {audit['active_coverage_group_orfs']}")
            print(f"Manifest SHA256: {audit['manifest_sha256']}")
    else:
        run(project,config_path,args.output,smoke_test=args.smoke_test,resolved_labels=args.resolved_labels)


if __name__=="__main__":
    main()
