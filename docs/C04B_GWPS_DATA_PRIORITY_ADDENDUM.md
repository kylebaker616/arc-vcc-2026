# C04B — Genome-wide K562 data-priority correction

**Decision time:** October 16, 2026. **Status:** source confirmed; exact target coverage requires reading downloaded source `obs` and QC. **Do not mark full training coverage as established.**

## Evidence now established

- C04 training consists of Replogle K562 and RPE1 **essential** pseudobulk perturbation screens: 2,395 unique perturbation targets. Two separate local comparisons of the official `pert_counts.csv` with training-target lists reported **0/300 exact target overlap**. Keep hashes of both underlying arrays; this document does not independently reproduce the local join because those arrays were not supplied here.
- Current 2026 scored-expression gene-axis supervision covers **9,357 / 18,533** features; **9,176** genes lack training-response supervision. This is *measured expression feature* coverage, separate from *knockdown target* coverage. Missing genes must never be replaced with measured zero.
- Existing Replogle K562 pseudobulk gene axis includes 241 of 300 official target genes, but **being measured as an expressed gene does not imply that a knockdown response was measured** for it.
- Original Replogle Figshare+ deposit (article `20029387`; **CC BY 4.0**) contains **K562 genome-wide CRISPRi perturb-seq day 8**, K562 essential day 6, and RPE1 essential day 7. It provides `K562_gwps_raw_bulk_01.h5ad` as raw pseudobulk AnnData. Source: https://plus.figshare.com/articles/dataset/_Mapping_information-rich_genotype-phenotype_landscapes_with_genome-scale_Perturb-seq_Replogle_et_al_2022_processed_Perturb-seq_datasets/20029387
- C04B live API audit reported the `K562_gwps_raw_bulk_01.h5ad` file as Figshare file **35774443**, **374,587,922 bytes**, **MD5 4570b53c9d62ff6df281e622f0350060**. These are user/agent live API findings, **not independently downloaded or byte-verified here**. Confirm source metadata, file hash, and actual `obs` columns on RunPod.
- Published methods indicate the original genome-wide screen targeted ~9,866 expressed genes, **but QC filtering reduces useful, finite response profiles**. Molina–Zhang's reanalysis describes 7,827 unique target genes after further processing. Do **not** equate 241 source-axis matches with 241 reliable response donors.

## What changes in priority

1. **Keep C05 baseline immutable:** train/freeze the original K562-essential + RPE1-essential W1 first if a C05 run is underway; do not silently alter its manifest, folds, decoder, or seeds. This is the baseline against which new data must be judged.
2. **RUN C04B GWPS NOW in parallel:** Download only the 375 MB raw pseudobulk file, verify full checksum, inspect target/guide/control metadata, actual panel-target coverage, responding targets, gene-axis mapping and basic response scale. It has uniquely high information value: the old direct same-target retrieval index covers zero validation targets.
3. **REGISTER C05-GWPS challenger:** After QC, fit one augmented trained model (plus a target-aware, context-weighted donor-retrieval arm if useful). Evaluate *separately* against the frozen C05 model; do not create manual per-target challenge overrides. Remember GWPS and essential K562 come from different guide libraries and collection days, even within one cell line.
4. **Acquire DepMap coessentiality in parallel** as a legitimate fallback/generalization feature for unmeasured or weak GWPS targets and future D/E/F targets. No source-target response table may contaminate model-selection holdouts.
5. **Nadig** next for added contexts, not because it is assumed to add new validation target identities. Its commonly used processed release targets the essential-gene panel and may preserve the 0/300 gap.
6. **Arc H1** still deferred until Stage-B data support; PIE independent challenger after checkpoint provenance/eligibility evaluation.

## Required falsification and reporting

- Confirm actual `source.obs[target]` overlap with official validation `pert_counts.csv`: zero, weak, QC-valid and confident-response donor counts are different denominators.
- Record per-source on-target knockdown quality if available; label unknown if absent, not `80%` by assumption.
- Recalculate Jiang A549 **seen-versus-unseen targets for each model's actual training target set**. Original 42/176 split is not valid for the augmented GWPS training set without recomputation. Do **not** open or modify the four sealed Jiang contexts.
- Benchmark on Jiang A549 as a **218-target, Mixscale, assay-shifted proxy**, not the official 300-target Cell-Eval score. Keep separate biology-only and count-generator metrics.
- Report original C04 W1 versus C05-GWPS **paired on the same fixed holdout**, with response-template-removed identity, sign, effect magnitude, and the eligible official/proxy metrics. Use train-only tuning and a preregistered ablation plan.
- Never claim an A/B/C leaderboard gain from target overlap alone: K562 measurements are donor-context observations, not ground truth for anonymous challenge cell lines.

## RunPod acquisition / exact QA

Inside `/workspace/vcc-implementation` (paths and column names must be confirmed from this repo):

```bash
mkdir -p data/raw/replogle reports
curl -fL --retry 5 --retry-delay 2 -C - \
  https://ndownloader.figshare.com/files/35774443 \
  -o data/raw/replogle/K562_gwps_raw_bulk_01.h5ad
printf '%s  %s\n' '4570b53c9d62ff6df281e622f0350060' \
  data/raw/replogle/K562_gwps_raw_bulk_01.h5ad | md5sum -c -
uv run python scripts/c04b_gwps_audit.py \
  --h5ad data/raw/replogle/K562_gwps_raw_bulk_01.h5ad \
  --panel /workspace/vcc-data/pert_counts.csv \
  --gene-axis /workspace/vcc-data/gene_names.csv \
  --output reports/c04b_gwps_coverage.json
```

`--obs-target-col` and `--panel-col` can resolve nonstandard metadata columns. If the metadata is ambiguous, the script fails closed. Do not use the source expression `var_names` as `target_gene` labels. Confirm `/workspace/vcc-data` points to the actual control-data location; it is not guaranteed by this package.

**Existing project permissions:** Organizer response October 16 explicitly allows ML-driven inference-time retrieval, coherent statistical decoding, and PIE checkpoints for qualifying noncommercial entrants. It does **not** permit fabricated biological response labels, access to held-out responses, or overrides selected by hand per challenge target.

## Decision gate

- **GO:** checksum pass, legally sourced, labels/controls/guide QC interpretable, significant added coverage, held-out benefit in a fixed fold.
- **DEFER:** transfer signal weak, readout dominated by noise, target labels ambiguous, or integration threatens first valid submission.
- **BLOCKED:** download/checksum/license/provenance issue.

The original W1 remains a protected fallback in all three branches.
