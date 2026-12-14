#!/usr/bin/env python3
"""Nextflow task helpers; uses the existing stdlib runner for extraction and export."""
import argparse
import csv
import json
from pathlib import Path
import sqlite3
import subprocess
import zipfile
import rg_core as core


def prepare(a):
    with Path(a.protein_list).open(newline='') as f:
        proteins = [r['protein'] for r in csv.DictReader(f)]
    if len(proteins) != 901 or len(set(proteins)) != 901 or any(not p for p in proteins):
        raise ValueError('Expected exactly 901 unique heatmap proteins')
    pi = core.inventory(a.proteins, core.PROT_SUFFIX)
    mi = core.inventory(a.metabolites, core.MET_SUFFIX)
    if len(mi) != 249:
        raise ValueError(f'Expected 249 metabolites; found {len(mi)}')
    if set(proteins) - set(pi):
        raise ValueError(f'Missing proteins: {sorted(set(proteins) - set(pi))}')
    metabolites = sorted(mi)
    ri = {}
    with zipfile.ZipFile(a.reference) as z:
        for chrom in range(1, 23):
            for suffix in ('.l2.ldscore.gz', '.l2.M_5_50'):
                name = f'{chrom}{suffix}'
                matches = [x for x in z.infolist() if Path(x.filename).name == name
                           and '__MACOSX' not in x.filename]
                if len(matches) != 1:
                    raise ValueError(f'Expected exactly one reference file: {name}')
                x = matches[0]
                ri[name] = (x.filename, x.CRC, x.file_size)
    inputs = Path('inputs')
    pp = core.extract(a.proteins, {p: pi[p] for p in proteins}, inputs / 'proteins')
    mp = core.extract(a.metabolites, {m: mi[m] for m in metabolites}, inputs / 'metabolites')
    core.extract(a.reference, ri, inputs / 'reference')
    manifest = {'proteins': proteins, 'metabolites': metabolites,
                'protein_files': {p: str(v.relative_to(inputs)) for p, v in pp.items()},
                'metabolite_files': {m: str(v.relative_to(inputs)) for m, v in mp.items()},
                'batch_size': a.batch_size}
    (inputs / 'manifest.json').write_text(json.dumps(manifest, indent=2))
    batches = Path('batches')
    batches.mkdir()
    for i in range(len(proteins)):
        for start in range(0, len(metabolites), a.batch_size):
            pairs = [i * len(metabolites) + j for j in range(start, min(start+a.batch_size, len(metabolites)))]
            (batches / f'p{i:04d}_m{start:04d}.json').write_text(json.dumps(pairs))


def batch(a):
    root = Path(a.inputs).resolve()
    if ',' in str(root) or any(c.isspace() for c in str(root)):
        raise ValueError('Use a Nextflow work directory without whitespace or commas')
    manifest = json.loads((root / 'manifest.json').read_text())
    proteins, metabolites = manifest['proteins'], manifest['metabolites']
    keys = json.loads(Path(a.batch).read_text())
    output = Path(Path(a.batch).stem + '.jsonl')
    logs = Path('logs')
    logs.mkdir(exist_ok=True)
    ref = str(root / 'reference') + '/'
    failures = []
    with output.open('w') as dest:
        for key in keys:
            i, j = divmod(key, len(metabolites))
            prefix = (logs / str(key)).resolve()
            log = prefix.with_suffix('.log')
            log.unlink(missing_ok=True)
            cmd = [a.ldsc_python, a.ldsc, '--rg',
                   str(root / manifest['protein_files'][proteins[i]]) + ',' +
                   str(root / manifest['metabolite_files'][metabolites[j]]),
                   '--ref-ld-chr', ref, '--w-ld-chr', ref, '--out', str(prefix)]
            with prefix.with_suffix('.console.txt').open('w') as console:
                rc = subprocess.run(cmd, stdout=console, stderr=subprocess.STDOUT).returncode
            text = log.read_text(errors='replace') if log.exists() else ''
            if rc != 0 or 'Traceback' in text or 'Analysis finished' not in text:
                failures.append(key)
            r = core.parse_result(text)
            ok = (rc == 0 and 'Analysis finished' in text and 'Traceback' not in text
                  and all(r.get(k) is not None for k in ('rg', 'se', 'p'))
                  and r['se'] > 0 and 0 <= r['p'] <= 1)
            flags = []
            if ok:
                if abs(r['rg']) > 1:
                    flags.append('rg_outside_unit_interval')
                if r['se'] > .2:
                    flags.append('large_rg_se')
                h, se = r.get('h2_obs'), r.get('h2_obs_se')
                if h is None or se is None or se <= 0 or h <= 0 or h / se < 4:
                    flags.append('metabolite_h2_weak_or_unavailable')
            warnings = ' | '.join(s.strip() for s in text.splitlines() if 'WARNING' in s.upper())
            if warnings:
                flags.append('ldsc_warning')
            r.update(status='OK' if ok else 'FAILED', review_flags=';'.join(flags),
                     warnings=warnings, returncode=rc, log=str(log))
            dest.write(json.dumps({'pair': key, 'result': r}) + '\n')
            dest.flush()
    if failures:
        raise RuntimeError(f'LDSC execution failed for pairs {failures}; inspect {logs.resolve()}. '
                           'Nextflow retries this batch once, then stops; fix the cause and use -resume.')


def collect(a):
    manifest = json.loads((Path(a.inputs) / 'manifest.json').read_text())
    proteins, metabolites = manifest['proteins'], manifest['metabolites']
    total = len(proteins) * len(metabolites)
    results = Path('results')
    results.mkdir()
    db = sqlite3.connect(':memory:')
    db.execute('CREATE TABLE results (pair INTEGER PRIMARY KEY, result TEXT NOT NULL)')
    for path in sorted(Path(a.batches).glob('*.jsonl')):
        with path.open() as f:
            for line in f:
                row = json.loads(line)
                key = row['pair']
                if not isinstance(key, int) or not 0 <= key < total:
                    raise ValueError(f'Invalid pair index: {key}')
                # Duplicate pair IDs fail instead of silently overwriting.
                db.execute('INSERT INTO results VALUES (?, ?)', (key, json.dumps(row['result'])))
    if db.execute('SELECT COUNT(*) FROM results').fetchone()[0] != total:
        raise ValueError(f'Incomplete aggregation: expected {total} pairs')
    core.export(db, results, proteins, metabolites)
    (results / 'input_manifest.json').write_text(json.dumps(manifest, indent=2))
    db.close()


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    s = sub.add_parser('prepare')
    for flag in ('proteins', 'metabolites', 'reference', 'protein-list'):
        s.add_argument('--' + flag, required=True)
    s.add_argument('--batch-size', type=int, required=True)
    s = sub.add_parser('batch')
    for flag in ('batch', 'inputs', 'ldsc', 'ldsc-python'):
        s.add_argument('--' + flag, required=True)
    s = sub.add_parser('collect')
    for flag in ('inputs', 'batches'):
        s.add_argument('--' + flag, required=True)
    args = p.parse_args()
    if args.command == 'prepare' and args.batch_size < 1:
        p.error('batch-size must be positive')
    {'prepare': prepare, 'batch': batch, 'collect': collect}[args.command](args)
