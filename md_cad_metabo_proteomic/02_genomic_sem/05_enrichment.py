"""Pathway enrichment of Genomic SEM protein scores (run locally: needs internet for gene-set libraries).

Mode A (provisional, now):  point estimates computed from the existing rg matrices.
    The standardised coefficients of the saturated Genomic SEM models are functions of the
    genetic correlation matrix only, so they equal what 03_entity_models.R estimates; the
    p33 run adds SEs / FDR.
Mode B (final):  --gsem results/protein_gsem_wide.csv from p33 (ranks by z = est/se).

Ranked GSEA (prerank) uses the 901 Olink proteins as the universe, which removes the
Olink-panel bias of a genome-wide background.

    python3 05_enrichment.py --out enrichment_provisional
    python3 05_enrichment.py --gsem p33_results/protein_gsem_wide.csv --out enrichment_final
    # on p33 inside the container (offline):
    apptainer exec physact_metabo.sif python 05_enrichment.py --gsem results/protein_gsem_wide.csv --gmt-dir /opt/genesets
"""
import argparse
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent  # provisional mode reads ../rg_mvpa_lst_nextflow
LIBS = ["MSigDB_Hallmark_2020", "Reactome_2022", "GO_Biological_Process_2023", "KEGG_2021_Human"]


def std_regression(R, y, xs):
    """Standardised coefficients of y ~ xs from a correlation matrix R (pandas, labelled)."""
    return np.linalg.solve(R.loc[xs, xs].values, R.loc[xs, y].values)


def provisional_scores():
    T = pd.read_csv(ROOT / "rg_mvpa_lst_nextflow/trait_trait_rg_matrix.csv", index_col=0)
    P = pd.read_csv(ROOT / "rg_mvpa_lst_nextflow/protein_trait_rg_matrix.csv", index_col=0)
    rows = {}
    for prot, r in P.dropna().iterrows():
        R = T.copy()
        R.loc["E"] = r[T.columns]
        R["E"] = list(r[T.columns]) + [1.0]
        a = std_regression(R, "E", ["MD", "BMI", "T2D"])
        act = std_regression(R, "E", ["MD", "MVPA", "LST", "BMI", "T2D"])
        cad = std_regression(R, "CAD", ["MD", "E", "BMI", "T2D"])
        rows[prot] = {"MD_specific": a[0], "MD_given_activity": act[0], "MVPA_specific": act[1],
                      "LST_specific": act[2], "E_to_CAD": cad[1], "MD_CAD_indirect": a[0] * cad[1],
                      "cardiometabolic_rgBMI_T2D": (r["BMI"] + r["T2D"]) / 2}
    return pd.DataFrame(rows).T


def final_scores(path):
    w = pd.read_csv(path).set_index("entity")
    w = w[w["all_converged"].fillna(False).astype(bool)]
    z = lambda t: w[f"est_{t}"] / w[f"se_{t}"]
    act = [c[len("est_M_ACT:E~"):] for c in w if c.startswith("est_M_ACT:E~") and c[-3:] not in ("BMI", "T2D") and not c.endswith("~MD")]
    out = pd.DataFrame({"MD_specific": z("M_MD:E~MD"), "MD_given_activity": z("M_ACT:E~MD"),
                        "E_to_CAD": z("M_MD:CAD~E"), "MD_CAD_indirect": z("M_MD:ind")})
    for a in act:
        out[f"{a}_specific"] = z(f"M_ACT:E~{a}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gsem", type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "enrichment_provisional")
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--gmt-dir", type=Path, help="offline Enrichr GMTs (in the SIF: /opt/genesets)")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    scores = final_scores(args.gsem) if args.gsem else provisional_scores()
    scores.to_csv(args.out / "protein_scores.csv")
    universe = set(scores.index)
    libs = {}
    for lib in LIBS:
        if args.gmt_dir:
            gs = {}
            for line in open(args.gmt_dir / f"{lib}.gmt"):
                f = line.rstrip("\n").split("\t")
                gs[f[0]] = [g.split(",")[0] for g in f[2:] if g]
        else:
            gs = gp.get_library(name=lib, organism="Human")
        libs[lib] = {k: [g for g in v if g in universe] for k, v in gs.items()}
        libs[lib] = {k: v for k, v in libs[lib].items() if 8 <= len(v) <= 200}
    allres = []
    for score in scores.columns:
        rnk = scores[score].dropna().sort_values(ascending=False)
        for lib, gs in libs.items():
            res = gp.prerank(rnk=rnk, gene_sets=gs, min_size=8, max_size=200, permutation_num=args.perm,
                             seed=1, threads=4, outdir=None, verbose=False).res2d
            res.insert(0, "library", lib)
            res.insert(0, "score", score)
            allres.append(res)
    res = pd.concat(allres, ignore_index=True)
    res = res.rename(columns={"Term": "term", "NES": "NES", "FDR q-val": "fdr", "NOM p-val": "p", "Lead_genes": "leading_edge"})
    res = res[["score", "library", "term", "ES", "NES", "p", "fdr", "Tag %", "leading_edge"]]
    res[["NES", "p", "fdr"]] = res[["NES", "p", "fdr"]].astype(float)
    res.sort_values(["score", "fdr", "NES"]).to_csv(args.out / "prerank_all.csv", index=False)
    sig = res[res.fdr < 0.05].sort_values(["score", "NES"])
    sig.to_csv(args.out / "prerank_fdr05.csv", index=False)
    print(sig.groupby("score").size())
    for s, g in sig.groupby("score"):
        print(f"\n== {s} ==")
        print(g.reindex(g.NES.abs().sort_values(ascending=False).index)[["library", "term", "NES", "fdr"]].head(12).to_string(index=False))


if __name__ == "__main__":
    main()
