#!/usr/bin/env python3
"""RiboSimORF command-line interface, human candidate-catalog edition."""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

import yaml


def package_root() -> Path:
    # Packaged assets live next to this module both in editable and wheel installs.
    return Path(__file__).resolve().parent


def load_legacy(root: Path, filename: str, module_name: str):
    source = root / 'legacy' / filename
    if not source.is_file():
        raise FileNotFoundError(f'Missing original simulator component: {source}')
    spec = importlib.util.spec_from_file_location(module_name, source)
    if spec is None or spec.loader is None:
        raise RuntimeError(f'Cannot load {source}')
    mod = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = mod
    spec.loader.exec_module(mod)
    return mod


def setup_workdir(stage: Path, config: Path, catalog: Path):
    (stage / 'config').mkdir(parents=True)
    (stage / 'reference' / 'human').mkdir(parents=True)
    (stage / '.audit').mkdir(parents=True)
    shutil.copy2(config, stage / 'config' / 'simulation.yaml')
    staged_catalog = stage / 'reference' / 'human' / 'human_orf_catalog.tsv.gz'
    # A symlink avoids copying the 24 MB catalog for every run. It is only
    # used inside this temporary workspace, never included in final outputs.
    try:
        staged_catalog.symlink_to(catalog.resolve())
    except (OSError, NotImplementedError):
        shutil.copy2(catalog, staged_catalog)


def run_cli(argv=None):
    p = argparse.ArgumentParser(description='RiboSimORF human simulation')
    sub = p.add_subparsers(dest='command', required=True)
    for action in ('validate', 'simulate'):
        q = sub.add_parser(action, help='Validate inputs' if action == 'validate' else 'Generate FASTQ, truth and QC')
        q.add_argument('--config', type=Path, default=None, help='YAML configuration; defaults to packaged example')
        q.add_argument('--catalog', type=Path, default=None, help='Human ORF catalog; defaults to packaged reference')
        if action == 'simulate':
            q.add_argument('--outdir', required=True, type=Path, help='New results directory; existing nonempty directories are rejected')
            q.add_argument('--smoke-test', action='store_true', help='Simulate at most 100 ORFs; skips overlap resolution')
    export_parser = sub.add_parser(
        'export-candidates',
        help='Export ORF candidates as genePred'
    )
    export_parser.add_argument(
        '--format',
        choices=('native', 'riborf'),
        default='riborf'
    )
    export_parser.add_argument(
        '--catalog',
        type=Path,
        default=None,
        help='Optional catalog; defaults to packaged human catalog'
    )
    export_parser.add_argument(
        '--outdir',
        required=True,
        type=Path
    )

    args = p.parse_args(argv)
    root = package_root()

    if args.command == 'export-candidates':
        from ribosimorf.export_candidates import cli as export_cli

        source = (
            args.catalog
            or root / 'reference' / 'human' / 'human_orf_catalog.tsv.gz'
        ).expanduser().resolve()

        outdir = args.outdir.expanduser().resolve()
        outdir.mkdir(parents=True, exist_ok=True)

        stem = (
            'candidate_orfs.riborf'
            if args.format == 'riborf'
            else 'candidate_orfs.native'
        )

        command = [
            '--catalog', str(source),
            '--output', str(outdir / f'{stem}.genePred.txt'),
            '--map-output', str(outdir / f'{stem}.id_map.tsv')
        ]

        if args.format == 'riborf':
            command.append('--riborf-iorf-tag')

        export_cli(command)
        return 0
    config = (args.config or root / 'config' / 'simulation.example.yaml').expanduser().resolve()
    catalog = (args.catalog or root / 'reference' / 'human' / 'human_orf_catalog.tsv.gz').expanduser().resolve()
    if not config.is_file() or not catalog.is_file():
        raise FileNotFoundError(f'Configuration or catalog missing: {config}, {catalog}')

    sim = load_legacy(root, '16_simulate_overlapaware.py', '_ribosimorf_legacy_sim')
    cfg = yaml.safe_load(config.read_text(encoding='utf-8'))
    sim.check_config(cfg)
    if cfg['species'] != 'human':
        raise ValueError('This version supports human GRCh38 only; mouse catalog is not ready')

    # Validate against known human-version semantics no matter where the
    # external catalog lives, by using the same workspace layout as original.
    if args.command == 'simulate':
        out = args.outdir.expanduser().resolve()
        if out.exists() and (not out.is_dir() or any(out.iterdir())):
            raise FileExistsError(f'Refusing to overwrite existing results: {out}')
        out.parent.mkdir(parents=True, exist_ok=True)
        stage_parent = out.parent
    else:
        stage_parent = None

    with tempfile.TemporaryDirectory(prefix='.ribosimorf_stage_', dir=stage_parent) as td:
        stage = Path(td)
        setup_workdir(stage, config, catalog)
        by_type = sim.load_catalog(stage / 'reference/human/human_orf_catalog.tsv.gz', cfg['orf_counts'])
        print('CONFIG / HUMAN CATALOG: PASS', flush=True)
        for t in sim.TYPE_KEYS:
            print(f'{t}: available={len(by_type[t])}, requested={cfg["orf_counts"][t]}', flush=True)
        if args.command == 'validate':
            print('VALIDATE: PASS (no reads generated)', flush=True)
            return 0

        if args.smoke_test:
            sim.run(stage, stage / 'config/simulation.yaml', outdir=out, smoke_test=True)
        else:
            sampler = load_legacy(root, '14_preflight_full_orf_overlap.py', '_ribosimorf_legacy_sampler')
            resolver = load_legacy(root, '15_resolve_overlap_truth.py', '_ribosimorf_legacy_resolver')
            if cfg['species'] != 'human':
                raise ValueError('Legacy overlap resolver currently accepts human only')
            # Original sampler performs an exact RNG replay check against the
            # 100-ORF truth before full selection, so generate it automatically.
            sim.run(stage, stage / 'config/simulation.yaml', smoke_test=True)
            candidates = sampler.load_candidates(stage / 'reference/human/human_orf_catalog.tsv.gz')
            replay = sampler.verify_smoke(candidates, cfg, stage)
            if not replay.startswith('PASS:'):
                raise RuntimeError(f'Smoke sampler replay failed: {replay}')
            print('SELECTION REPLAY:', replay, flush=True)
            picked = sampler.select(candidates, cfg)
            sampler.audit(stage, cfg, candidates, picked)
            resolver.solve(stage)
            resolved = stage / '.audit' / f'overlap_resolved_seed{cfg["seed"]}' / 'resolved_truth_labels.tsv'
            sim.run(stage, stage / 'config/simulation.yaml', outdir=out, resolved_labels=resolved)
            # Do not discard the key intermediate evidence needed to reproduce
            # label resolution, even though the workspace is temporary.
            evidence_dir = out / 'internal' / 'selection_evidence'
            evidence_dir.mkdir(parents=True, exist_ok=True)
            preflight = stage / '.audit' / f'full_selection_preflight_seed{cfg["seed"]}'
            resolution = stage / '.audit' / f'overlap_resolved_seed{cfg["seed"]}'
            for folder, names in (
                (preflight, ('selected_orfs_preview.tsv', 'overlap_pairs.tsv', 'selection_overlap_report.txt')),
                (resolution, ('resolved_overlap_report.txt',)),
            ):
                for name in names:
                    shutil.copy2(folder / name, evidence_dir / name)
        shutil.copy2(config, out / 'internal' / 'simulation_config_used.yaml')
        print('RiboSimORF ORCHESTRATION: PASS', flush=True)
        print('RESULTS:', out, flush=True)
    return 0


def main():
    try:
        return run_cli()
    except (OSError, ValueError, RuntimeError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
