# FinemappingMR_manuscript

Analyses for the finemappingMR manuscript, run as a Snakemake pipeline.

## Setup

```bash
./setup.sh                          # conda env + MR-link-2 + renv::restore()
conda activate finemappingMR_manuscript
```

The environment pins Snakemake 7.12.1; the Snakefile aborts if any other version is used.
GitHub-only R packages (finemappingMR, cisMRcML, gsmr2, GWASBrewer, TwoSampleMR) are pinned
by commit in `renv.lock`.

Simulation inputs (`00.inputs/`: LD matrices, allele frequencies and simulated genotype reference
panels for the 5 genes; ~0.5 GB download, ~0.6 GB extracted) are not tracked in git. They are
archived on Zenodo and can be downloaded and checksum-verified with

```bash
scripts/download_inputs.sh <zenodo_record_id>
```

Alternatively, place or symlink an existing `00.inputs/` in the repository root.

## Running

```bash
snakemake -n                              # dry run
snakemake --profile profiles/slurm        # run on SLURM
```

## Contents

| Path | Description |
|---|---|
| `Snakefile` | Workflow |
| `scripts/` | R scripts called by the workflow |
| `config/gene_ranges.tsv` | cis regions for the 5 genes |
| `profiles/slurm/` | SLURM cluster profile |
| `01.sim_resampled/` | Output: resampled-LD simulations (untracked) |
| `02.sim_resampled_sampleOverlap/` | Output: sample-overlap simulations (untracked) |
| `03.sim_misspecified_LD/` | Output: misspecified-LD simulations (untracked) |
| `04.PanUKBB_analysis/` | Output: PanUKBB analysis (untracked) |
| `config/panukbb/` | Protein list and outcome data dictionary for the PanUKBB analysis |

## Simulations

1. **Resampled LD** (`01.sim_resampled`): 5 genes, 5 causal exposure variants, 0 or 2 pleiotropic outcome variants, 200 replicates.
2. **Sample overlap** (`02.sim_resampled_sampleOverlap`): as above with 0 pleiotropic outcome variants, 5000 overlapping samples between the exposure and outcome GWAS, and observed trait correlations of 0.3, 0.5 and 0.8 (`overlap_300`, `overlap_500`, `overlap_800`), 200 replicates. Script: `scripts/02_01.sim_randomCausal_sampleOverlap.R`.
3. **Misspecified LD** (`03.sim_misspecified_LD`): summary statistics are simulated with the resampled LD, but finemappingMR, GCTA-COJO, cisMR-cML and MR-link-2 use LD from an independently simulated reference panel (`geno.bed/.bim/.fam` and `external_ld.rds` in each replicate directory, ~4 MB each). 0 pleiotropic outcome variants by default (`--config num_causal_y_misspecified=0,2` to add the pleiotropic setting). Script: `scripts/03_01.sim_randomCausal_misspecifiedLD.R`.

## PanUKBB analysis

Protein cis-pQTLs from UKB-PPP are used as the exposure and the Pan-UKBB LDL and triglyceride GWAS as the outcome.
It is not part of the default target; run it with `snakemake panukbb`.

1. `cross_trait_corr` (`scripts/04_01.cross_trait_correlation_ldsc.R`): cross-trait LD-score regression to estimate the correlation between the exposure and outcome Z-scores.
2. `analysis` (`scripts/04_02.analysis.R`): finemappingMR (initialised from SuSiE and GSMR) and the traditional MR methods (IVW, weighted median, MR-Egger, RAPS, SMR, GSMR). It also writes the instruments to `04.PanUKBB_analysis/IVs/{outcome}/{exposure}/`: the variants used by the traditional methods (`tradMR_IVs.txt.gz`), by GSMR (`gsmr_IVs.txt.gz`) and the highest PIP variant from each finemappingMR credible set (`FinemappingMR_IVs.txt.gz`).

The UKB-PPP summary statistics, UKBB LD matrices and LD scores are read from their locations on the cluster, as hard-coded in the scripts. The Pan-UKBB GWAS directory can be set with `--config panukbb_dir=...`.

## Reproducibility

Each replicate is seeded from its run number, and re-running a script on the same machine gives
byte-identical output. Running the same replicate on different compute nodes can give very small
numerical differences (we saw differences of about 1e-7 in the finemappingMR estimates, and a few
flipped genotypes in the simulated reference panel, between a Xeon Gold 6242R node and an older
AVX2-only node). This is likely due to CPU-dependent numerical libraries (e.g. BLAS kernels).
Results from runs on different nodes should therefore be expected to agree only up to
numerical precision, not bit for bit.
