#!/usr/bin/env python3
"""Extend existing genetic-correlation results with MVPA and LST on the local host."""

import argparse
import csv
import fcntl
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
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

ROOT = Path(__file__).resolve().parent
OLD_TRAITS = ("BMI", "CAD", "MD", "PhysAct", "Sedentary", "T2D")
NEW_TRAITS = ("MVPA", "LST")
METABOLITE_SUFFIX = ".full.LDSR.sumstats.gz"
P33 = "/cluster/projects/p33"


def load_core(root):
    sys.path.insert(0, str(root / "ldsc_screening"))
    from metabolite_protein_rg import bh_adjust, parse_result
    return bh_adjust, parse_result


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def finite(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def old_row(family, first, second, rg, p, se=None, flags="", eligible=True):
    return dict(family=family, entity=first, trait=second, rg=finite(rg),
                se=finite(se), z=None, p=finite(p), source="existing",
                review_flags=flags or "", warnings="", status="EXISTING",
                eligible=eligible, log="")


def load_existing(root, proteins):
    old = []
    protein_rows = rows(root / "ldsc_screening/protein_trait_rg_fdr.csv")
    seen = set()
    for r in protein_rows:
        key = (r["protein"], r["trait"])
        if key in seen or r["trait"] not in OLD_TRAITS:
            raise ValueError(f"Unexpected or duplicate protein–trait pair: {key}")
        seen.add(key)
        old.append(old_row("protein_trait", *key, r["rg"], r["p"], r["se"],
                           r["review_flags"], r["included_in_fdr"] == "True"))
    old_proteins = {name for name, _ in seen}
    if not set(proteins) <= old_proteins or seen != {
            (name, trait) for name in old_proteins for trait in OLD_TRAITS}:
        raise ValueError("Existing protein–trait table is incomplete or misses selected proteins")

    def paired(rg_file, p_file, family):
        rg_rows, p_rows = rows(rg_file), rows(p_file)
        values = {}
        for r in rg_rows:
            key = (r["trait1"], r["trait2"])
            if key in values:
                raise ValueError(f"Duplicate rg pair in {rg_file}: {key}")
            values[key] = r["rg"]
        pvalues = {}
        for r in p_rows:
            key = (r["trait1"], r["trait2"])
            if key in pvalues:
                raise ValueError(f"Duplicate p-value pair in {p_file}: {key}")
            pvalues[key] = r["p"]
        if values.keys() != pvalues.keys():
            raise ValueError(f"rg and p-value pairs do not match for {family}")
        return values, pvalues

    rg, p = paired(root / "rg/rg_physact_metabo.csv",
                   root / "rg/pvalue_physact_metabo.csv", "metabolite_trait")
    metabolites = sorted({metabolite for trait, metabolite in rg})
    if len(metabolites) != 249 or set(rg) != {
            (trait, metabolite) for trait in OLD_TRAITS for metabolite in metabolites}:
        raise ValueError("Existing metabolite–trait results must contain 249 x 6 unique pairs")
    for (trait, metabolite), value in rg.items():
        old.append(old_row("metabolite_trait", metabolite, trait, value, p[trait, metabolite]))

    rg, p = paired(root / "rg/rg_physact_cvd_.csv",
                   root / "rg/pvalue_physact_cvd.csv", "trait_trait")
    expected = {frozenset((a, b)) for i, a in enumerate(OLD_TRAITS)
                for b in OLD_TRAITS[i + 1:]}
    if len(rg) != 15 or {frozenset(key) for key in rg} != expected:
        raise ValueError("Existing trait–trait results must contain 15 unique pairs")
    for (first, second), value in rg.items():
        old.append(old_row("trait_trait", first, second, value, p[first, second]))
    return old, metabolites


def write_table(path, data, fields):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(data)


def export(out, existing, new, proteins, metabolites, bh_adjust):
    combined = existing + new
    for family in ("protein_trait", "metabolite_trait", "trait_trait"):
        family_rows = [r for r in combined if r["family"] == family]
        valid = {i: r["p"] for i, r in enumerate(family_rows)
                 if r["eligible"] and r["p"] is not None and 0 <= r["p"] <= 1}
        # Match the earlier protein–trait policy; other families count missing
        # planned tests as p=1 so an unavailable estimate cannot reduce m.
        family_size = len(valid) if family == "protein_trait" else len(family_rows)
        adjusted = bh_adjust(valid, family_size)
        for i, row in enumerate(family_rows):
            row["p_fdr_bh"] = adjusted.get(i)
            row["fdr_family_size"] = family_size
        write_table(out / f"{family}_results.csv", family_rows,
                    ["entity", "trait", "rg", "se", "z", "p", "p_fdr_bh",
                     "fdr_family_size", "source", "status", "review_flags", "warnings", "log"])

    traits = list(OLD_TRAITS + NEW_TRAITS)
    for family, entities in (("protein_trait", proteins), ("metabolite_trait", metabolites)):
        lookup = {(r["entity"], r["trait"]): r for r in combined if r["family"] == family}
        for field in ("rg", "p", "p_fdr_bh"):
            path = out / f"{family}_{field}_matrix.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow([family.split("_")[0]] + traits)
                for entity in entities:
                    writer.writerow([entity] + [lookup[entity, trait].get(field) for trait in traits])
    lookup = {frozenset((r["entity"], r["trait"])): r
              for r in combined if r["family"] == "trait_trait"}
    for field in ("rg", "p", "p_fdr_bh"):
        with (out / f"trait_trait_{field}_matrix.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["trait"] + traits)
            for a in traits:
                writer.writerow([a] + [1 if a == b and field == "rg" else
                                       None if a == b else lookup[frozenset((a, b))].get(field)
                                       for b in traits])


def run_pair(job, args, parse_result):
    family, entity, trait, first, second, index = job
    prefix = args.out / "pairs" / f"{index:04d}"
    log = prefix.with_suffix(".log")
    log.unlink(missing_ok=True)
    command = [args.ldsc_python, str(args.ldsc), "--rg", f"{first},{second}",
               "--ref-ld-chr", args.ref_ld_chr, "--w-ld-chr", args.w_ld_chr,
               "--out", str(prefix)]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with prefix.with_suffix(".console.txt").open("w") as console:
        rc = subprocess.run(command, stdout=console, stderr=subprocess.STDOUT, env=env).returncode
    text = log.read_text(errors="replace") if log.exists() else ""
    if rc or "Traceback" in text or "Analysis finished" not in text:
        raise RuntimeError(f"LDSC failed for {family} {entity} / {trait}; see {prefix}.console.txt and {log}")
    result = parse_result(text)
    if not result:
        raise RuntimeError(f"LDSC summary table missing for {family} {entity} / {trait}; see {log}")
    rg, se, p = (result.get(k) for k in ("rg", "se", "p"))
    valid = rg is not None and se is not None and se > 0 and p is not None and 0 <= p <= 1
    flags = []
    if not valid:
        flags.append("non_estimable")
    if rg is not None and abs(rg) > 1:
        flags.append("rg_outside_unit_interval")
    if se is not None and se > 0.2:
        flags.append("large_rg_se")
    h, hse = result.get("h2_obs"), result.get("h2_obs_se")
    if h is None or hse is None or hse <= 0 or h <= 0 or h / hse < 4:
        flags.append("target_h2_weak_or_unavailable")
    warnings = " | ".join(line.strip() for line in text.splitlines() if "WARNING" in line.upper())
    if warnings:
        flags.append("ldsc_warning")
    eligible = valid and (family != "protein_trait" or abs(rg) <= 1.2)
    return dict(family=family, entity=entity, trait=trait, rg=rg, se=se,
                z=result.get("z"), p=p, source="new", status="OK" if valid else "NON_ESTIMABLE",
                eligible=eligible, review_flags=";".join(flags), warnings=warnings, log=str(log))


def file_identity(path):
    stat = path.stat()
    return [str(path.resolve()), stat.st_size, stat.st_mtime_ns]


def prepare_inputs(args):
    args.existing_root = args.existing_root.resolve()
    args.out = args.out.resolve()
    args.ldsc = args.ldsc.resolve()
    args.ldsc_python = shutil.which(args.ldsc_python)
    if not args.ldsc_python:
        raise ValueError("LDSC Python executable not found")
    args.w_ld_chr = args.w_ld_chr or args.ref_ld_chr
    bh_adjust, parse_result = load_core(args.existing_root)
    proteins = (args.existing_root / "protein_selection_901/proteins_901.txt").read_text().splitlines()
    if len(proteins) != 901 or len(set(proteins)) != 901 or any(not p for p in proteins):
        raise ValueError("Protein list must contain exactly 901 unique nonempty names")
    existing, metabolites = load_existing(args.existing_root, proteins)
    trait_files = {t: (args.traits_dir / (f"{t}_munged.sumstats.gz" if t in OLD_TRAITS
                                          else f"mvpa/{t}.sumstats.gz")).resolve()
                   for t in OLD_TRAITS + NEW_TRAITS}
    protein_files = {p: (args.proteins_dir / f"{p}_munged.sumstats.gz").resolve() for p in proteins}
    metabolite_files = {m: (args.metabolites_dir / (m + METABOLITE_SUFFIX)).resolve() for m in metabolites}
    jobs = []
    def add(family, entity, trait, first, second):
        jobs.append((family, entity, trait, first, second, len(jobs)))
    for trait in NEW_TRAITS:
        for protein in proteins:
            add("protein_trait", protein, trait, protein_files[protein], trait_files[trait])
        for metabolite in metabolites:
            add("metabolite_trait", metabolite, trait, metabolite_files[metabolite], trait_files[trait])
        for old_trait in OLD_TRAITS:
            add("trait_trait", old_trait, trait, trait_files[old_trait], trait_files[trait])
    add("trait_trait", "MVPA", "LST", trait_files["MVPA"], trait_files["LST"])
    inputs = list(protein_files.values()) + list(metabolite_files.values()) + list(trait_files.values())
    references = [Path(f"{prefix}{chrom}{suffix}") for chrom in range(1, 23)
                  for prefix, suffixes in ((args.ref_ld_chr, (".l2.ldscore.gz", ".l2.M_5_50")),
                                           (args.w_ld_chr, (".l2.ldscore.gz",)))
                  for suffix in suffixes]
    for path in inputs:
        if any(c.isspace() or c == "," for c in str(path)):
            raise ValueError(f"LDSC sumstats path contains whitespace or comma: {path}")
        with gzip.open(path, "rt") as stream:
            if not {"SNP", "A1", "A2", "Z", "N"} <= set(stream.readline().split()):
                raise ValueError(f"Not munged LDSC sumstats: {path}")
    for path in references:
        if not path.is_file():
            raise FileNotFoundError(f"Missing reference: {path}")
    for path in (args.out, args.ldsc, Path(args.ref_ld_chr), Path(args.w_ld_chr)):
        if any(c.isspace() or c == "," for c in str(path)):
            raise ValueError(f"LDSC path contains whitespace or comma: {path}")
    check = subprocess.run([args.ldsc_python, str(args.ldsc), "--help"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if check.returncode:
        raise RuntimeError("LDSC environment check failed:\n" + check.stdout[-4000:])
    source_files = [args.ldsc] + sorted((args.ldsc.parent / "ldscore").glob("*.py"))
    existing_files = [args.existing_root / name for name in (
        "protein_selection_901/proteins_901.txt", "ldsc_screening/protein_trait_rg_fdr.csv",
        "rg/rg_physact_metabo.csv", "rg/pvalue_physact_metabo.csv",
        "rg/rg_physact_cvd_.csv", "rg/pvalue_physact_cvd.csv",
        "ldsc_screening/metabolite_protein_rg.py")]
    identity = {"jobs": [[f, e, t, str(a), str(b), i] for f, e, t, a, b, i in jobs],
                "inputs": [file_identity(p) for p in inputs + references],
                "ldsc_python": file_identity(Path(args.ldsc_python)),
                "ldsc_source": [[str(p), hashlib.sha256(p.read_bytes()).hexdigest()] for p in source_files],
                "existing_files": [[str(p), hashlib.sha256(p.read_bytes()).hexdigest()] for p in existing_files],
                "runner": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                "ref": args.ref_ld_chr, "weights": args.w_ld_chr}
    return existing, proteins, metabolites, jobs, identity, bh_adjust, parse_result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--existing-root", type=Path, default=ROOT)
    parser.add_argument("--traits-dir", type=Path, default=ROOT.parent / "sumstats")
    parser.add_argument("--proteins-dir", type=Path, default=Path(P33 + "/groups/biostat/SUMSTAT_Proteomics/ukb_ppp_olink/munged"))
    parser.add_argument("--metabolites-dir", type=Path, default=Path(P33 + "/ukbio_users/dennisva/metabo_gwas/sumstats/full_meta/formatted"))
    parser.add_argument("--ldsc", type=Path, default=Path(P33 + "/users/mohammadzr/ldsc-master/ldsc.py"))
    parser.add_argument("--ldsc-python", default=P33 + "/users/mohammadzr/ldsr/bin/python")
    parser.add_argument("--ref-ld-chr", default=P33 + "/users/mohammadzr/ldsc/eur_w_ld_chr/")
    parser.add_argument("--w-ld-chr", default=None)
    parser.add_argument("--out", type=Path, default=ROOT / "rg_mvpa_lst")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    existing, proteins, metabolites, jobs, identity, bh_adjust, parse_result = prepare_inputs(args)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "pairs").mkdir(exist_ok=True)
    with (args.out / ".lock").open("w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Another process is using {args.out}")
        db = sqlite3.connect(args.out / "checkpoint.sqlite")
        db.execute("CREATE TABLE IF NOT EXISTS metadata (id INTEGER PRIMARY KEY, identity TEXT NOT NULL)")
        db.execute("CREATE TABLE IF NOT EXISTS results (id INTEGER PRIMARY KEY, result TEXT NOT NULL)")
        signature = json.dumps(identity, sort_keys=True)
        previous = db.execute("SELECT identity FROM metadata WHERE id=1").fetchone()
        if previous and previous[0] != signature:
            raise ValueError("Inputs or LDSC changed; choose a new --out directory")
        db.execute("INSERT OR IGNORE INTO metadata VALUES (1, ?)", (signature,))
        db.commit()
        complete = {i: json.loads(r) for i, r in db.execute("SELECT id, result FROM results")}
        pending = iter(job for job in jobs if job[-1] not in complete)
        print(f"Running {len(jobs) - len(complete)} new LDSC pairs; reusing {len(complete)}. No SLURM jobs.", flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {}
            def submit():
                job = next(pending, None)
                if job is not None:
                    futures[pool.submit(run_pair, job, args, parse_result)] = job[-1]
            for _ in range(args.jobs):
                submit()
            while futures:
                ready, _ = wait(futures, return_when=FIRST_COMPLETED)
                for future in ready:
                    index = futures.pop(future)
                    result = future.result()
                    db.execute("INSERT INTO results VALUES (?, ?)", (index, json.dumps(result)))
                    db.commit()
                    complete[index] = result
                    if len(complete) % 100 == 0 or len(complete) == len(jobs):
                        print(f"Completed {len(complete)}/{len(jobs)}", flush=True)
                    submit()
        export(args.out, existing, [complete[i] for i in range(len(jobs))],
               proteins, metabolites, bh_adjust)
        db.close()
    print(f"Results written to {args.out}")


if __name__ == "__main__":
    main()
