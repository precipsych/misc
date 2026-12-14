MR / COLOC / MVMR PACKAGE FOR p33 (full GRCh37 sumstats: 8 traits, ~901 proteins (UKB-PPP), 249 NMR metabolites)
=================================================================================================================
Uses the same container as the Genomic SEM package (physact_metabo.sif). Full (non-munged) sumstats are needed:
alleles, betas and positions are used, not just z-scores.

1) RUN
     module load apptainer                       # or: export APPTAINER_MODULE=apptainer
     bash run_mr.sh --sif ../physact_metabo.sif --check-only     # step 1 only: manifests + OK/MISSING report
     bash run_mr.sh --sif ../physact_metabo.sif --gsem-dir ../p33_package/results     # asks, then submits all
   Default paths (config.R) are the ones in sumstats_paths.txt; override on the command line:
     --trait-dir DIR --trait-pattern '%s.STD'     --metab-dir DIR --metab-pattern '%s.full.sumstats.gz'
     --protein-dir DIR --protein-glob '\.tar\.GRCh37\.nomhc\.gz$'  --protein-list FILE --metab-list FILE
   Two protein sets (run both, in separate output folders; same container, can run side by side):
     bash run_mr.sh --sif ../physact_metabo.sif                                          # 901 polygenic proteins -> results/
     bash run_mr.sh --sif ../physact_metabo.sif --protein-list all --out-dir results_all  # all ~2,922 UKB-PPP proteins
   The 901 were chosen for polygenicity (single-protein MR). With all proteins most have only cis instruments, so
   the single-protein results are weak for many of them; the point of the all-protein run is the protein MODULES
   (data-driven + Reactome + STRING, built in step 5 for the proteins of that run): several members' cis-pQTLs
   together instrument a module, so non-polygenic proteins contribute through the module they belong to.
   Re-running only mediation + report after a code update (instruments, extracts, MR and coloc are reused):
     bash run_mr.sh --sif ../physact_metabo.sif --from 7                                   # 901 set
     bash run_mr.sh --sif ../physact_metabo.sif --protein-list all --out-dir results_all --from 7
   The all-protein run is ~3x larger in steps 2, 4, 5 (protein -> metabolite and the reverse check) and 7.
     --out-dir DIR (default ./results)  --gsem-dir DIR (Genomic SEM results with *_gsem_wide.csv; optional)
     --account p33 --partition X --cores 8 (step 5) --coloc-tasks 40 --from N (restart at step N) --yes
     --bind DIR (container bind, default /cluster/projects/p33; folders outside it are added automatically)
     --tmp-dir DIR (R/plink temp files, default ./tmp in this folder: one subfolder per job, removed at the end;
                    the container's /tmp is not writable on p33 compute nodes)
   plink memory: capped at 60% of the job's SLURM allocation (min 2000 MB; env MR_PLINK_MEM to set it). Without a cap
     plink 1.9 claims half of the node's RAM and the job is OOM-killed (exit 137).
   Step 5 refuses to run on extracts made for another instrument/proxy set (i.e. when step 3 or 4 failed) and says
     which step to restart from.
   Batch sizes via env: MR_PROTEIN_BATCH (20), MR_METAB_BATCH (10). All thresholds are MR_* env vars (config.R).
   Every step skips entities that are already done, so after a failed task simply re-run with --from <step>.

2) STEPS / JOBS
   01 prepare        login node   manifests (traits/metabolites/proteins), gene cis windows, input report
   02 instruments    arrays       traits + metabolites: P<5e-8, clumped r2<0.001 / 10 Mb (1000G EUR)
                                  proteins: cis only (gene +/- 500 kb, NCBI37.3), P<5e-8, clumped r2<0.01 / 1 Mb;
                                  the whole cis region is saved for coloc
   03 collect        1 job        union of instrument SNPs + 1000G allele frequencies + LD proxies for each
                                  (1000G EUR, r2 >= 0.8 within 500 kb, SNVs, non-palindromic; per chromosome,
                                  ~2 min for ~15k SNPs)
   04 extract        arrays       every file -> rows for the union SNPs (outcome look-ups); a SNP missing
                                  from a file is replaced by its best proxy there (highest r2, then nearest),
                                  alleles translated to the instrument SNP via the 1000G phase
   05 mr             1 job, 8 cpu all two-sample MR pairs (below); IVW (MRE), Wald ratio, MR-Egger, weighted
                                  median, Cochran Q, Steiger direction, F; BH FDR per analysis.
                                  Pleiotropy sensitivity per pair: IVW after per-SNP Steiger filtering (*_steiger; drops
                                  SNPs significantly stronger for the outcome, n_steiger_rev) and
                                  after dropping SNPs with outcome p < 5e-8 (*_nogws); robust = TRUE if the result survives
                                  all checks (below). Metabolite clusters -> mr/metabolite_clusters.tsv
                                  and protein modules -> mr/protein_modules.tsv
   06 coloc          array        coloc.abf in the protein cis region for every protein->trait and
                                  protein->metabolite pair with MR p<0.05 (outcome must have p<1e-4 in region)
   07 mvmr           1 job        X -> M -> Y mediation for each pair in MED_PAIRS (default MD:CAD, BMI:CAD,
                                  T2D:CAD, MD:T2D, BMI:T2D, BMI:MD, MD:BMI; env MR_MED_PAIRS to change).
                                  M = every protein with X->M and M->Y both p<0.05, ONE metabolite per cluster (the
                                  member with the strongest X->M and M->Y evidence), plus the other non-UKB traits.
                                  (a) single-mediator MVMR-IVW Y ~ X + M, indirect = a*b (delta-method SE), cond. F, Q
                                  (b) joint MVMR per pair: Y ~ X + mediators of a set (traits / proteins /
                                  metabolite clusters with indirect p<0.05 / all together), added strongest first
                                  and kept only if every mediator keeps conditional F >= MR_JOINT_MIN_F (10), max
                                  MR_JOINT_MAX (8) per set; rejected ones are listed in column "rejected".
                                  mediated share two ways: 1 - direct/total and sum(a_k*b_k)/total (product). Single-mediator shares overlap: use (b) for "how
                                  much is mediated", (a) for "which mediators".
                                  (c) serial chains (07b_serial.R): X -> M1 -> M2 (-> M3) -> Y and omics -> X -> Y,
                                  see mediation/serial_<X>_to_<Y>.tsv below.
   08 report         1 job        summary/: REPORT.txt, mr_fdr05_with_coloc.tsv, coloc_all.tsv,
                                  triangulation_<X>_M_<Y>.tsv per pair + triangulation_all_pairs.tsv,
                                  mediators_support3_across_pairs.tsv (proteins/metabolites supported in >1 pair),
                                  triangulation_metabolite_clusters.tsv (one row per cluster per pair),
                                  mvmr_joint_all_pairs.tsv

3) ANALYSES AND SAMPLE OVERLAP
   A  trait -> protein / metabolite     exposures BMI, CAD, MD, T2D (no UKB)      -> clean two-sample MR
   B  protein (cis) / metabolite -> trait  outcomes BMI, CAD, MD, T2D               -> clean two-sample MR
   C  protein (cis) -> metabolite       both UKB: overlapping samples. Bias toward the observational estimate
                                        is at most ~1/F (column overlap_bias_bound); cis-pQTL F is usually
                                        >100, so bias <1%. Read together with coloc H4 (step 6).
   D  metabolite -> protein             reverse direction, same caveat; mainly a check of C's direction
   PhysAct, Sedentary, MVPA, LST are NOT paired with proteins/metabolites (UKB overlap). Their omics links come
   from the Genomic SEM results (overlap-robust); the triangulation table joins those in if --gsem-dir is given.

4) OUTPUT COLUMNS TO READ
   mr/mr_all.tsv.gz: analysis exposure outcome nsnp method b se p fdr | egger_* wm_* Q Q_p F_mean steiger_* |
     flag (weak_instr, steiger_reverse, egger_pleio, heterogeneity) | overlap_bias_bound (C, D)
     b is per SD (or log-OR for CAD/MD/T2D outcomes) per unit of exposure (log-odds for binary exposures).
   coloc/*.tsv: PP.H3 (distinct variants), PP.H4 (shared variant; >0.8 = colocalised), top_snp_H4
   robust (mr_all): FDR < 0.05; per-SNP Steiger estimate FDR < 0.05 same sign; with >= 3 SNPs also weighted median
     p < 0.05 same sign, Egger intercept p >= 0.05 (or Egger slope p < 0.05 same sign), and the estimate without
     outcome-GWS SNPs p < 0.05 same sign (when >= 3 SNPs remain). Per-SNP Steiger filter: a SNP is dropped only if it
     explains significantly more variance in the outcome than the exposure (Fisher z of the two correlations,
     one-sided p < 0.05, MR_STEIGER_SNP_P). A plain "outcome r2 > exposure r2" rule removed SNPs on outcome noise when the
     exposure's per-SNP r2 is tiny (MD ~7e-5 vs 34k protein GWAS: any |z_out| > 1.5) and halved the MD -> protein
     estimates. r2 = z2/(z2+N) for quantitative
     traits; for CAD/MD/T2D the latent-scale r2 from the log-OR and allele frequency, v/(v + pi^2/3), v = b^2*2f(1-f)
     (as TwoSampleMR get_r_from_lor without prevalence; the observed-scale z2/N understates binary traits' r2).
     A_trait_to_* with CAD as exposure is likely confounded by medication (CAD liability -> statin use in UKB). C rows carry reverse_b/_p/_fdr = the D estimate the other way.
     D (metabolite -> protein) itself is only a direction check: genome-wide metabolite instruments include trans-pQTL
     hotspots and both are UKB (45% of D pairs reach FDR < 0.05 without these checks).
   mr/metabolite_clusters.tsv: metabolite, cluster (M01_<representative>), rep, n_members, mean |r| to its cluster.
   Knowledge-based modules (MR_PROTEIN_MODULES=auto, default; a tsv of your own; or none), built in step 5 for the
     proteins of the run from resources/: ReactomePathways.gmt.gz (Reactome current, Oct 2026; pathways with 3..30
     measured proteins, redundant ones pruned at Jaccard >= 0.5, most specific kept) and
     string_v12.0_human_score700.tsv.gz (STRING v12.0 human, combined score >= 0.7; Louvain communities of 3..30).
     For the 901 set: ~350 Reactome + ~70 STRING modules. Written to mr/protein_modules_knowledge.tsv.
   mr/protein_modules.tsv: protein, cluster (P01_<representative> | R_<Reactome> | S<nnn>_<hub>), rep, n_members,
     mean_abs_r, sign, source. Proteins rarely
     act alone, but each has only 1-2 cis instruments, so single proteins are too weak for joint MVMR. A module groups
     proteins whose z-scores correlate (|r| >= 0.4, MR_PROT_MODULE_R; in one UKB-PPP sample this is mostly their plasma
     co-regulation) or, with MR_PROTEIN_MODULES=<tsv: protein, module[, sign]>, knowledge-based modules (pathways,
     complexes, STRING clusters). Step 7 uses each module (2..30 members, MR_PROT_MODULE_MAX) as ONE mediator: score =
     sign-aligned mean of the members' per-SNP effects (SE from the members' z-score correlation, as their errors share
     a sample), instrumented by all members' own cis-pQTLs together (each member's are already LD-clumped; a SNP is dropped only if a
     stronger SNP of a DIFFERENT member lies within 1 Mb). At its own cis-pQTL a member alone moves
     the score (beta_k / K with that member's SE; assumes a cis-pQTL does not act on the other members), so the
     instruments keep their full strength instead of being diluted by the other members' noise. It asks whether
     shifting the module as a whole is on the X -> Y path; which member drives it stays with single-protein MR and coloc.
     Instruments then include several loci, so they are more exposed to pleiotropy than one cis-pQTL.
   mediation/protein_modules_<X>_to_<Y>.tsv: every module: X -> module p (pA, fdrA), module -> Y p (pB, fdrB),
     Q_p_M_to_Y (low = members disagree), n_inst, members_instrumenting, n_outcome_gws (instruments with outcome p<5e-8),
     pB_steiger (per-SNP Steiger filtered), pB_nogws (outcome-GWS SNPs removed; needs >= 3 SNPs),
     pB_leave1member_max (worst p when each contributing member's SNPs are left out in turn), driver (the member whose
     removal hurts most), dup_of (modules with identical instruments, e.g. 5 Reactome pathways sharing only FURIN's
     cis-pQTL, are one test on the Y side: the best A leg is kept), module_ok, note, members.
     module_ok (module-level evidence) = >= 2 members instrumenting, >= 3 loci, distinct instruments, and pB_steiger,
     pB_nogws and pB_leave1member_max all < 0.05. Otherwise note says why: single_member_or_few_loci(driver),
     outcome_GWS_driven(driver), steiger_fails, one_member_carries_it(driver), same_instruments_as:<module>; that signal
     belongs to the driver protein (read its single-protein MR and coloc), not to the module.
     Why: in the v7 runs nearly all module signals were one outcome-GWS cis locus (FURIN -> CAD, NOTCH2 -> T2D, the
     TGFB1 region in the 901-set adipocyte module, which collapsed to pB 0.21 / Q_p 7e-7 with 18 members).
     Only module_ok modules with pA and pB < 0.05 enter the single and joint MVMR (family protein_module, set
     "protein_modules").
   mediation/serial_<X>_to_<Y>.tsv (step 7, 07b_serial.R): serial (chain) mediation. A chain is an ordered path ending
     in Y: downstream X -> M1 -> M2 (-> M3) -> Y (e.g. MD -> LPL module -> TG-rich lipoproteins -> CAD; MD -> protein
     -> T2D -> CAD; MD -> T2D -> metabolite -> CAD) or upstream omics -> X (-> mediator) -> Y (e.g. protein ->
     metabolite -> MD -> T2D -> CAD: X as a mediator of an omics effect, i.e. "what acts through MD").
     Every link is a two-sample MR with p < 0.05; the last node's effect on Y is from MVMR of Y on ALL chain nodes;
     serial = product of link effects x that conditional effect (Monte Carlo SE / 95% CI / p); BH FDR per pair.
     Allowed links: trait -> anything; protein/module -> trait or metabolite; metabolite -> trait. Not tested:
     metabolite -> protein (trans hotspots + UKB overlap), protein -> protein, metabolite -> metabolite.
     Sample overlap: protein/module -> metabolite links are UKB-UKB: estimate leans toward the observational
     association by up to ~1/F (max_overlap_bias; cis F usually > 100, < 1%); link_kind marks them, and the report
     requires coloc H4 > 0.8 for single-protein -> metabolite links. In the MVMR, two UKB omics nodes have correlated
     SNP-effect errors: conditional F and Q use gencov = z-score correlation over null SNPs x se_i x se_j
     (ukb_pcor; MVMR::phenocov_mvmr); non-UKB pairs 0. PhysAct/Sedentary/MVPA/LST are never nodes; CAD is never a
     middle node (CAD -> anything is confounded by statin use).
     Order: reverse MR for each link (reverse_p); order_ok = forward p < reverse p or reverse p >= 0.05. MR cannot
     order two mediators when both directions are causal; read order_ok, not the chain label, as the evidence.
     Columns: chain, direction, families, link_b, link_p, reverse_p, link_kind, n_overlap_links, max_overlap_bias,
     links_robust (each link survives per-SNP Steiger and outcome-GWS removal), order_ok, node_b_mvmr/node_p_mvmr
     (all nodes in the MVMR: in a pure chain the earlier nodes' direct effects shrink), condF, d_last_b/p, serial,
     serial_se/lo/hi/p/fdr, total, prop_of_total (downstream: of X -> Y; upstream: of first node -> Y), note.
     Pool per pair (env): proteins (robust, FDR < MR_SERIAL_POOL_FDR = 0.05) with X -> P or P -> Y, one metabolite per
     cluster with X -> M or M -> Y at that FDR, module_ok modules, other non-UKB traits; upstream: proteins and
     metabolites with -> X at that FDR and proteins with protein -> (that metabolite). Up to MR_SERIAL_MAXNODES (4)
     nodes before Y; chains ranked by their weakest link and fitted STRATIFIED by chain type (direction + node
     families): the best MR_SERIAL_PER_TYPE_MIN (3) of every type first, then by weakest link up to
     MR_SERIAL_PER_PATTERN (15) per type, upstream at most MR_SERIAL_UP_MAX (30), MR_SERIAL_MAX
     (150) per pair. n_chains_found / n_type_found say how many were found; the FDR is over the fitted chains only, so
     read serial results as hypothesis-generating. supported uses condF_mediators (nodes after the first: the
     exposure's own conditional F, ~6 for MD, is not required).
     X -> M -> Y single-mediator chains are the standard analysis above and are not repeated.
   summary/serial_chains.tsv: all pairs, with pm_coloc_H4, pt_coloc_H4 and supported (FDR < 0.05, order_ok,
     links_robust, conditional F >= 10, protein -> metabolite links and every single protein -> trait link
     colocalised, H4 > 0.8).
   summary/protein_module_screen.tsv: modules passing both legs at p < 0.05 with module_ok and note, per pair
     (REPORT.txt "Protein module screen" gives counts per pair).
   summary/protein_module_mediators.tsv: module mediators with members.
     Correlation of z-scores over the instrument SNPs, average linkage, cut at |r| >= MR_METAB_CLUSTER_R (0.7);
     on v4 data ~45 clusters (ApoB/LDL/IDL ~80, TG-rich VLDL ~40, HDL groups, omega-3, BCAA, ...).
   mediation/mvmr_joint_<X>_to_<Y>.tsv: model, term, role (direct / mediator), b se p condF, total_X, mediated
     (= total - direct, SE treats them as independent: conservative), prop_mediated_joint, indirect_product(+se,p),
     prop_mediated_product, Q_mvmr, rejected. When condF_X < 10 (e.g. MD) the direct effect is imprecise and the
     difference method can even give a negative share: read the product method then.
   mediation/mvmr_<X>_to_<Y>.tsv: a_X_to_M, b_M_to_Y_adj, direct_X, total_X, indirect(+se,p,fdr),
     prop_mediated, condF_X / condF_M (<10 = weak, see note), Q_mvmr. FDR is within each pair.
   summary/triangulation_<X>_M_<Y>.tsv: M = protein, metabolite or trait; cluster; support_steiger = support where an
     MR leg counts only if its per-SNP Steiger estimate is also p < 0.05; support = number of agreeing lines
     (X->M p<.05, M->Y p<.05, coloc H4>0.8 for proteins, MVMR indirect p<.05). Metabolites can reach 3 at most
     (no coloc: their instruments are genome-wide). GSEM_* columns only in MD->CAD (the only Genomic SEM
     mediation model). coloc H4 supports the M->Y leg, not X->M: read support with the X->M column.

5) ASSUMPTIONS / CAVEATS
   - All files GRCh37. In *.STD, A1 = effect allele and FRQ = A1 frequency; BETA = log(OR) for CAD/MD/T2D
     (if a file looks like OR it is log-transformed, with a message in the log).
   - Metabolite files have no allele frequency: 1000G EUR frequencies are used for palindromic SNPs in MR;
     in coloc the protein EAF is used (both UKB, same strand).
   - Protein gene = file-name part before the first '_'; genes with several assays are kept apart as GENE__Panel.
     The cis window comes from NCBI37.3 matched on Entrez ID (current symbol, else the UniProt ID in the file
     name, else a unique alias; org.Hs.eg.db), so renamed genes are found (CCN2 = CTGF, NECTIN2 = PVRL2, ...):
     902/907 assays. Not in NCBI37.3 at all, so no cis instrument: ADAMTSL2, CD99, DPP6, IGLC2, PRSS2.
   - LD proxies matter mainly for BMI (GIANT 2015, ~2.1M HapMap SNPs): in a HapMap3 file only ~3.8k of the
     17.6k instrument SNPs are present directly, ~10-11k with proxies. Checked on real CAD/BMI/MD sumstats:
     proxied z-scores agree in sign 100% with the true ones (r = 0.997). Column n_proxy in mr_all.tsv.gz
     counts proxied SNPs per estimate; the extracts keep proxy_snp and proxy_r2. Disable: MR_USE_PROXIES=FALSE;
     tune: MR_PROXY_R2, MR_PROXY_KB.
   - Re-runs are incremental: proteins that gain a gene location are redone in step 2; extracts are redone
     when the instrument SNP set, the proxy table or the source file changes; coloc only adds pairs that are new.
   - Weighted-median SEs are bootstrapped (200); results are seeded.
   Tested end to end inside the container on simulated chr19 data with known causal effects (MD->APOE->CAD,
   LTBP4->Acetate recovered; MR+coloc+MVMR agree), with SLURM stubbed. Not yet run on the real files.
