#!/usr/bin/env python3
"""Prepare, run and collect MVPA/LST LDSC pairs for Nextflow."""

import argparse
import json
from pathlib import Path

import extend_rg_mvpa_lst as runner


def prepare(args):
    args.out = Path.cwd()
    existing, proteins, metabolites, jobs, identity, _, _ = runner.prepare_inputs(args)
    jobs_dir = Path("jobs")
    jobs_dir.mkdir()
    for family, entity, trait, first, second, index in jobs:
        job = [family, entity, trait, str(first), str(second), index]
        (jobs_dir / f"{index:04d}.json").write_text(json.dumps(job))
    Path("manifest.json").write_text(json.dumps({
        "proteins": proteins, "metabolites": metabolites,
        "jobs": identity["jobs"], "existing_root": str(args.existing_root),
    }))
    print(f"Prepared {len(jobs)} new LDSC pairs; existing protein–metabolite pairs are not rerun.")


def pair(args):
    job = json.loads(args.job.read_text())
    job[3], job[4] = Path(job[3]), Path(job[4])
    args.out = Path.cwd()
    (args.out / "pairs").mkdir(exist_ok=True)
    _, parse_result = runner.load_core(args.existing_root)
    result = runner.run_pair(job, args, parse_result)
    Path(f"result_{job[-1]:04d}.json").write_text(json.dumps({"id": job[-1], "result": result}))


def collect(args):
    manifest = json.loads(args.manifest.read_text())
    proteins, metabolites = manifest["proteins"], manifest["metabolites"]
    existing_root = Path(manifest["existing_root"])
    existing, found_metabolites = runner.load_existing(existing_root, proteins)
    if metabolites != found_metabolites:
        raise ValueError("Existing metabolite results changed since preparation")
    expected = manifest["jobs"]
    results = {}
    for path in sorted(args.results.glob("*.json")):
        record = json.loads(path.read_text())
        index, result = record["id"], record["result"]
        if not isinstance(index, int) or not 0 <= index < len(expected) or index in results:
            raise ValueError(f"Invalid or duplicate result ID: {index}")
        if [result["family"], result["entity"], result["trait"]] != expected[index][:3]:
            raise ValueError(f"Result does not match planned pair: {index}")
        results[index] = result
    if len(results) != len(expected):
        raise ValueError(f"Expected {len(expected)} pair results, got {len(results)}")
    out = Path("results")
    out.mkdir()
    bh_adjust, _ = runner.load_core(existing_root)
    runner.export(out, existing, [results[i] for i in range(len(expected))],
                  proteins, metabolites, bh_adjust)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare")
    for name in ("existing-root", "traits-dir", "proteins-dir", "metabolites-dir", "ldsc"):
        prep.add_argument("--" + name, type=Path, required=True)
    for name in ("ldsc-python", "ref-ld-chr", "w-ld-chr"):
        prep.add_argument("--" + name, required=True)
    run = sub.add_parser("pair")
    run.add_argument("--job", type=Path, required=True)
    run.add_argument("--existing-root", type=Path, required=True)
    run.add_argument("--ldsc", type=Path, required=True)
    for name in ("ldsc-python", "ref-ld-chr", "w-ld-chr"):
        run.add_argument("--" + name, required=True)
    finish = sub.add_parser("collect")
    finish.add_argument("--manifest", type=Path, required=True)
    finish.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    {"prepare": prepare, "pair": pair, "collect": collect}[args.action](args)


if __name__ == "__main__":
    main()
