#!/usr/bin/env python3
"""Screen existing univariate LDSC logs and run protein–trait LDSC --rg.
Python >=3.9, standard library only. Does not run --h2 or modify sumstats.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

NUM = r'[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?|nan|inf|-inf'

def number(s):
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None

def read_manifest(filename, require_log=False):
    path = Path(filename).resolve()
    with path.open(newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        required = {'id', 'sumstats'} | ({'h2_log'} if require_log else set())
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: required columns: {sorted(required)}')
        rows = list(reader)
    if not rows or any(not r['id'].strip() for r in rows):
        raise ValueError(f'{path}: empty manifest or ID')
    if len({r['id'] for r in rows}) != len(rows):
        raise ValueError(f'{path}: duplicate IDs')
    for r in rows:
        for key in ('sumstats', 'h2_log'):
            value = (r.get(key) or '').strip()
            if value:
                p = Path(value).expanduser()
                r[key] = str((path.parent / p).resolve()) if not p.is_absolute() else str(p)
            else:
                r[key] = ''
        if not Path(r['sumstats']).is_file():
            raise ValueError(f"Missing sumstats: {r['sumstats']}")
    return rows

def screen(row, args):
    result = dict(row)
    result.update(h2=None, h2_se=None, h2_z=None, mean_chi2=None,
                  regression_snps=None, intercept=None, intercept_se=None)
    issues = []
    path = Path(row.get('h2_log') or '/__no_log__')
    text = path.read_text(errors='replace') if path.is_file() else ''
    h2 = re.findall(r'Total Observed scale h2:\s*('+NUM+r')\s*\(('+NUM+r')\)', text, re.I)
    if len(h2) != 1 or '--rg ' in text:
        issues.append('missing_or_ambiguous_univariate_h2')
    else:
        result['h2'], result['h2_se'] = map(number, h2[0])
    for key, pattern in [('mean_chi2', r'Mean Chi\^2:\s*('+NUM+r')'),
                         ('intercept', r'Intercept:\s*('+NUM+r')\s*\(('+NUM+r')\)')]:
        matches = re.findall(pattern, text, re.I)
        if matches:
            value = matches[-1]
            if isinstance(value, tuple):
                result[key], result[key+'_se'] = map(number, value)
            else:
                result[key] = number(value)
    counts = re.findall(r'After merging with regression SNP LD,\s*(\d+) SNPs remain', text)
    filtered = re.findall(r'Removed \d+ SNPs with chi\^2 > .*?\((\d+) SNPs remain\)', text)
    if filtered or counts:
        result['regression_snps'] = int((filtered or counts)[-1])
    h, se = result['h2'], result['h2_se']
    if h is None or se is None or se <= 0:
        issues.append('invalid_h2_or_se')
    else:
        result['h2_z'] = h / se
        if h <= 0: issues.append('nonpositive_h2')
        if h > 1: issues.append('quantitative_h2_above_one')
        if h / se < args.min_h2_z: issues.append('low_h2_z')
    if result['mean_chi2'] is None: issues.append('missing_mean_chi2')
    elif result['mean_chi2'] <= args.min_mean_chi2: issues.append('low_mean_chi2')
    if result['regression_snps'] is None: issues.append('missing_regression_snp_count')
    elif result['regression_snps'] < args.min_snps: issues.append('low_regression_snp_count')
    warnings = [line.strip() for line in text.splitlines() if 'WARNING' in line.upper()]
    if warnings: issues.append('ldsc_warning')
    if 'Traceback (most recent call last)' in text: issues.append('ldsc_error')
    if text and 'Analysis finished' not in text: issues.append('incomplete_log')
    result['screen_status'] = 'PASS_INITIAL_SCREEN' if not issues else 'REVIEW'
    result['reasons'] = ';'.join(dict.fromkeys(issues))
    result['warnings'] = ' | '.join(warnings)
    result['architecture_assessed'] = False
    return result

def parse_rg(text):
    """Read LDSC's final summary table, never substitute zero for missing values."""
    lines = text.splitlines()
    for i, line in enumerate(lines):
        header = line.split()
        if header[:2] == ['p1', 'p2'] and {'rg','se','z','p'}.issubset(header):
            for value in lines[i+1:]:
                fields = value.split()
                if len(fields) == len(header):
                    d = dict(zip(header, fields))
                    return {k: number(d.get(k)) for k in
                            ('rg','se','z','p','h2_obs','h2_obs_se','h2_int','h2_int_se','gcov_int','gcov_int_se')}
                if fields: break
    return {}

def write_csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader(); w.writerows(rows)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--proteins', required=True, help='TSV: id, sumstats, h2_log')
    p.add_argument('--traits', help='TSV: id, sumstats; optional h2_log')
    p.add_argument('--out', required=True)
    p.add_argument('--ldsc', help='Path to ldsc.py')
    p.add_argument('--ldsc-python', default=sys.executable)
    p.add_argument('--ref-ld-chr')
    p.add_argument('--w-ld-chr')
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--min-h2-z', type=float, default=4)
    p.add_argument('--min-mean-chi2', type=float, default=1.02)
    p.add_argument('--min-snps', type=int, default=600000)
    p.add_argument('--max-rg-se', type=float, default=.2, help='Pragmatic review flag, not a validity cutoff')
    p.add_argument('--only-screen-pass', action='store_true', help='Filter proteins, not target traits')
    p.add_argument('--run', action='store_true', help='Execute commands; default writes a plan only')
    p.add_argument('--force', action='store_true', help='Rerun cached pairs')
    args = p.parse_args()
    if args.jobs < 1 or args.min_h2_z <= 0 or args.min_snps < 1 or args.max_rg_se <= 0:
        p.error('jobs and thresholds must be positive')
    proteins = read_manifest(args.proteins, True)
    traits = read_manifest(args.traits) if args.traits else []
    if traits and not all([args.ldsc, args.ref_ld_chr, args.w_ld_chr]):
        p.error('--traits requires --ldsc, --ref-ld-chr and --w-ld-chr')
    out = Path(args.out).resolve(); out.mkdir(parents=True, exist_ok=True)
    screened = [screen(r, args) for r in proteins]
    write_csv(out/'protein_eligibility.csv', screened)
    (out/'settings.json').write_text(json.dumps(vars(args), indent=2))
    jobs = []
    for protein in screened:
        if args.only_screen_pass and protein['screen_status'] != 'PASS_INITIAL_SCREEN': continue
        for trait in traits:
            identity = json.dumps([protein['id'], trait['id']])
            key = hashlib.sha256(identity.encode()).hexdigest()[:20]
            prefix = out/'pairs'/key
            cmd = [args.ldsc_python, args.ldsc, '--rg', protein['sumstats']+','+trait['sumstats'],
                   '--ref-ld-chr', args.ref_ld_chr, '--w-ld-chr', args.w_ld_chr, '--out', str(prefix)]
            jobs.append((protein, trait, prefix, cmd))
    with (out/'commands.jsonl').open('w') as f:
        for protein, trait, prefix, cmd in jobs:
            f.write(json.dumps({'protein':protein['id'],'trait':trait['id'],'argv':cmd})+'\n')
    def execute(job):
        protein, trait, prefix, cmd = job
        base = {'protein':protein['id'],'trait':trait['id'],
                'protein_screen':protein['screen_status'],'protein_screen_reasons':protein['reasons'],
                'log':str(prefix)+'.log'}
        if not args.run: return dict(base, status='PLANNED')
        prefix.parent.mkdir(exist_ok=True)
        log = Path(str(prefix)+'.log'); meta = Path(str(prefix)+'.run.json')
        signatures = []
        for path in (protein['sumstats'], trait['sumstats'], args.ldsc):
            q = Path(path); st = q.stat()
            signatures.append([str(q.resolve()),st.st_size,st.st_mtime_ns])
        signature = {'argv':cmd, 'inputs':signatures}
        old = json.loads(meta.read_text()) if meta.exists() else {}
        cached = not args.force and old.get('signature') == signature and old.get('returncode') == 0 and log.exists()
        if cached:
            rc = 0
        else:
            log.unlink(missing_ok=True)
            with Path(str(prefix)+'.console.txt').open('w') as console:
                try:
                    rc = subprocess.run(cmd, stdout=console, stderr=subprocess.STDOUT).returncode
                except OSError as e:
                    console.write(str(e)); rc = 127
            meta.write_text(json.dumps({'signature':signature,'returncode':rc},indent=2))
        text = log.read_text(errors='replace') if log.exists() else ''
        values = parse_rg(text)
        flags = []
        if protein['screen_status'] != 'PASS_INITIAL_SCREEN': flags.append('protein_h2_requires_review')
        if rc != 0 or 'Traceback (most recent call last)' in text: flags.append('execution_failed')
        if not values or any(values.get(k) is None for k in ('rg','se','p')): flags.append('missing_rg_result')
        elif values['se'] <= 0 or not 0 <= values['p'] <= 1: flags.append('invalid_rg_result')
        else:
            if abs(values['rg']) > 1: flags.append('rg_outside_unit_interval')
            if values['se'] > args.max_rg_se: flags.append('large_rg_se')
        h, se = values.get('h2_obs'), values.get('h2_obs_se')
        if h is None or se is None or se <= 0 or h <= 0 or h/se < args.min_h2_z:
            flags.append('target_h2_weak_or_unavailable')
        warnings = [s.strip() for s in text.splitlines() if 'WARNING' in s.upper()]
        if warnings: flags.append('ldsc_warning')
        return dict(base, **values, returncode=rc, cached=cached,
                    status='REVIEW' if flags else 'PASS_NUMERIC_CHECKS',
                    flags=';'.join(flags), warnings=' | '.join(warnings))
    if jobs:
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = list(pool.map(execute, jobs))
        write_csv(out/'rg_results.csv', results)
    print(f'Wrote {len(screened)} protein screens and {len(jobs)} pair plans to {out}')
    print('Screen passes are provisional: locus dominance, ancestry/LD matching and pairwise stability require review.')

if __name__ == '__main__':
    main()
