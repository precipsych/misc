#!/usr/bin/env python3
"""Run 901 heatmap proteins x 249 metabolites with LDSC; Python >=3.9, stdlib only.
Default: inspect archives and write a plan. Add --run to extract and run LDSC.
"""
import argparse
import concurrent.futures as cf
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent.parent
MET_SUFFIX = '.full.LDSR.sumstats.gz'
PROT_SUFFIX = '_munged.sumstats.gz'


def inventory(path, suffix):
    result = {}
    with zipfile.ZipFile(path) as z:
        for info in z.infolist():
            name = Path(info.filename).name
            if '__MACOSX' in info.filename.split('/') or not name.endswith(suffix):
                continue
            key = name[:-len(suffix)]
            if not key or key in result:
                raise ValueError(f'Empty or duplicate ID in {path}: {key}')
            result[key] = (info.filename, info.CRC, info.file_size)
    return result


def extract(path, entries, target):
    """Flatten selected ZIP members; never follow archive paths (some contain ../)."""
    target.mkdir(parents=True, exist_ok=True)
    result = {}
    with zipfile.ZipFile(path) as z:
        for i, (key, entry) in enumerate(entries.items()):
            member, crc, size = entry
            suffix = '.sumstats.gz' if member.endswith('.sumstats.gz') else ''
            dst = target / (f'{i:04d}{suffix}' if suffix else key)
            marker = dst.with_name(dst.name + '.source.json')
            identity = [member, crc, size]
            if not (dst.exists() and dst.stat().st_size == size and marker.exists()
                    and json.loads(marker.read_text()) == identity):
                tmp = dst.with_name(dst.name + '.tmp')
                with z.open(member) as src, tmp.open('wb') as dest:
                    shutil.copyfileobj(src, dest)
                tmp.replace(dst)
                marker.write_text(json.dumps(identity))
            if suffix:
                with gzip.open(dst, 'rt') as f:
                    if not {'SNP', 'A1', 'A2', 'Z', 'N'}.issubset(f.readline().split()):
                        raise ValueError(f'Not munged LDSC sumstats: {member}')
            result[key] = dst
    return result


def parse_result(text):
    lines = text.splitlines()
    for i, line in enumerate(lines):
        header = line.split()
        if header[:2] == ['p1', 'p2'] and {'rg', 'se', 'z', 'p'} <= set(header):
            for line in lines[i + 1:]:
                fields = line.split()
                if not fields:
                    continue
                if len(fields) != len(header):
                    return {}
                row = dict(zip(header, fields))
                result = {}
                for k in ('rg', 'se', 'z', 'p', 'h2_obs', 'h2_obs_se'):
                    try:
                        x = float(row.get(k, 'nan'))
                        result[k] = x if math.isfinite(x) else None
                    except ValueError:
                        result[k] = None
                return result
    return {}


def bh_adjust(pvalues, family_size):
    """Global BH; unestimated planned tests count in m but retain missing q-values."""
    ordered = sorted(pvalues, key=pvalues.get)
    result = {}
    previous = 1.0
    for rank in range(len(ordered), 0, -1):
        key = ordered[rank - 1]
        previous = min(previous, pvalues[key] * family_size / rank)
        result[key] = previous
    return result


def export(db, out, proteins, metabolites):
    rows = {r[0]: json.loads(r[1]) for r in db.execute('SELECT pair, result FROM results')}
    total = len(proteins) * len(metabolites)
    qvalues = bh_adjust({k: r['p'] for k, r in rows.items() if r['status'] == 'OK'}, total)
    for filename, value in [('rg_matrix.csv', 'rg'), ('pvalue_matrix.csv', 'p'),
                            ('fdr_matrix.csv', 'q'), ('rg_se_matrix.csv', 'se')]:
        tmp = out / (filename + '.tmp')
        with tmp.open('w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['protein'] + metabolites)
            for i, protein in enumerate(proteins):
                values = []
                for j in range(len(metabolites)):
                    key = i * len(metabolites) + j
                    row = rows.get(key, {})
                    x = qvalues.get(key) if value == 'q' else row.get(value)
                    values.append(x if row.get('status') == 'OK' and x is not None else 'NA')
                w.writerow([protein] + values)
        tmp.replace(out / filename)
    fields = ['protein', 'metabolite', 'status', 'rg', 'se', 'z', 'p', 'p_fdr',
              'h2_obs', 'h2_obs_se', 'review_flags', 'warnings', 'returncode', 'log']
    with (out / 'pair_results.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for i, protein in enumerate(proteins):
            for j, metabolite in enumerate(metabolites):
                key = i * len(metabolites) + j
                row = dict(rows.get(key, {'status': 'NOT_RUN'}))
                row.update(protein=protein, metabolite=metabolite, p_fdr=qvalues.get(key, 'NA'))
                w.writerow(row)
    summary = {'planned_pairs': total, 'attempted_pairs': len(rows),
               'valid_pairs': len(qvalues), 'missing_or_failed_pairs': total - len(qvalues),
               'fdr_method': 'Benjamini-Hochberg, one global family of all planned pairs',
               'fdr_family_size': total, 'fdr_below_0.05': sum(q < .05 for q in qvalues.values())}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir', type=Path, default=ROOT / 'data_from_tsd')
    p.add_argument('--protein-list', type=Path, default=ROOT / 'ldsc_screening/protein_heatmap_values_no_review_flags.csv')
    p.add_argument('--out', type=Path, default=ROOT / 'metabolite_protein_rg')
    p.add_argument('--ldsc', type=Path, help='Path to your installed ldsc.py')
    p.add_argument('--ldsc-python', default=sys.executable, help='Python executable in the LDSC environment')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--run', action='store_true')
    p.add_argument('--export-only', action='store_true', help='Export existing checkpoint without running LDSC')
    args = p.parse_args()
    if args.jobs < 1:
        p.error('--jobs must be positive')
    with args.protein_list.open(newline='') as f:
        proteins = [r['protein'] for r in csv.DictReader(f)]
    if len(proteins) != 901 or len(set(proteins)) != 901 or any(not x for x in proteins):
        p.error('Expected exactly 901 unique protein names in the heatmap CSV')
    data = args.data_dir.resolve()
    pa, ma, ra = [data / name for name in ('proteins_munged.zip', 'metabo_ldsr_sumstats.zip', 'ref_ldsc_eur.zip')]
    pi, mi = inventory(pa, PROT_SUFFIX), inventory(ma, MET_SUFFIX)
    if len(mi) != 249:
        p.error(f'Expected 249 metabolites, found {len(mi)}')
    missing = set(proteins) - set(pi)
    if missing:
        p.error(f'Missing proteins: {sorted(missing)}')
    pi = {name: pi[name] for name in proteins}
    metabolites = sorted(mi)
    mi = {name: mi[name] for name in metabolites}
    ri = {}
    with zipfile.ZipFile(ra) as z:
        for chrom in range(1, 23):
            for suffix in ('.l2.ldscore.gz', '.l2.M_5_50'):
                name = f'{chrom}{suffix}'
                matches = [x for x in z.infolist() if Path(x.filename).name == name and '__MACOSX' not in x.filename]
                if len(matches) != 1:
                    p.error(f'Expected one reference member named {name}')
                info = matches[0]
                ri[name] = (info.filename, info.CRC, info.file_size)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    # Prevent concurrent writers to the same checkpoint/output directory on macOS/Linux.
    import fcntl
    lock = (out / '.lock').open('w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        p.error('Another process is using this output directory')
    identity = json.loads(json.dumps({'proteins': pi, 'metabolites': mi, 'reference': ri,
                                      'protein_order': proteins, 'metabolite_order': metabolites}))
    selection = out / 'inputs.json'
    if selection.exists() and json.loads(selection.read_text()) != identity:
        p.error('Inputs changed. Choose a new --out directory to avoid mixing runs.')
    selection.write_text(json.dumps(identity, indent=2))
    print(f'{len(proteins)} proteins x {len(metabolites)} metabolites = {len(proteins)*len(metabolites):,} pairs', flush=True)
    if not args.run and not args.export_only:
        print(f'Archive checks passed; wrote {selection}. Add --run --ldsc /path/to/ldsc.py to execute.')
        return
    db = sqlite3.connect(out / 'checkpoint.sqlite')
    db.execute('CREATE TABLE IF NOT EXISTS results (pair INTEGER PRIMARY KEY, result TEXT NOT NULL)')
    db.commit()
    if args.export_only:
        export(db, out, proteins, metabolites)
        return
    if args.ldsc is None or not args.ldsc.is_file():
        p.error('--run requires --ldsc pointing to an installed ldsc.py')
    python = shutil.which(args.ldsc_python)
    if not python:
        p.error(f'Python executable not found: {args.ldsc_python}')
    ldsc = args.ldsc.resolve()
    runtime = {'ldsc': str(ldsc), 'sha256': hashlib.sha256(ldsc.read_bytes()).hexdigest(), 'python': str(Path(python).resolve())}
    runfile = out / 'runtime.json'
    if runfile.exists() and json.loads(runfile.read_text()) != runtime:
        p.error('LDSC executable changed. Choose a new --out directory.')
    runfile.write_text(json.dumps(runtime, indent=2))
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    check = subprocess.run([python, str(ldsc), '--help'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
    if check.returncode:
        p.error('LDSC environment check failed:\n' + check.stdout.decode(errors='replace')[-4000:])
    print('Extracting selected inputs and checking sumstats headers...', flush=True)
    pp = extract(pa, pi, out / 'inputs/proteins')
    mp = extract(ma, mi, out / 'inputs/metabolites')
    extract(ra, ri, out / 'inputs/reference')
    ref = str(out / 'inputs/reference') + os.sep
    if any(',' in str(x) or any(c.isspace() for c in str(x)) for x in [out, ldsc]):
        p.error('Use output and LDSC paths without commas or whitespace (LDSC parsing requirement).')
    done = {k for k, r in db.execute('SELECT pair, result FROM results') if json.loads(r)['status'] == 'OK'}
    total = len(proteins) * len(metabolites)

    def execute(key):
        i, j = divmod(key, len(metabolites))
        prefix = out / 'pairs' / f'{i:04d}' / f'{j:04d}'
        prefix.parent.mkdir(parents=True, exist_ok=True)
        log = prefix.with_suffix('.log')
        log.unlink(missing_ok=True)
        cmd = [python, str(ldsc), '--rg', f'{pp[proteins[i]]},{mp[metabolites[j]]}',
               '--ref-ld-chr', ref, '--w-ld-chr', ref, '--out', str(prefix)]
        with prefix.with_suffix('.console.txt').open('w') as f:
            try:
                rc = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env).returncode
            except OSError as e:
                f.write(str(e))
                rc = 127
        text = log.read_text(errors='replace') if log.exists() else ''
        r = parse_result(text)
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
        return key, r

    remaining = iter(k for k in range(total) if k not in done)
    completed = len(done)
    print(f'Reusing {completed:,} successful pairs; running {total-completed:,}.', flush=True)
    # Keep only a small number of futures in memory; commit each completed pair.
    with cf.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending = {}
        def submit():
            key = next(remaining, None)
            if key is not None:
                pending[pool.submit(execute, key)] = key
        for _ in range(args.jobs):
            submit()
        while pending:
            ready, _ = cf.wait(pending, return_when=cf.FIRST_COMPLETED)
            for future in ready:
                pending.pop(future)
                key, result = future.result()
                db.execute('INSERT OR REPLACE INTO results VALUES (?, ?)', (key, json.dumps(result)))
                db.commit()
                completed += 1
                if completed % 100 == 0 or completed == total:
                    print(f'Completed {completed:,}/{total:,}', flush=True)
                submit()
    export(db, out, proteins, metabolites)
    db.close()


if __name__ == '__main__':
    main()
