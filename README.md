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

## Simulations

1. **Resampled LD** (`01.sim_resampled`): 5 genes, 5 causal exposure variants, 0 or 2 pleiotropic outcome variants, 200 replicates.
2. **Sample overlap** (`02.sim_resampled_sampleOverlap`): as above with 0 pleiotropic outcome variants, 5000 overlapping samples between the exposure and outcome GWAS, and observed trait correlations of 0.3, 0.5 and 0.8 (`overlap_300`, `overlap_500`, `overlap_800`), 200 replicates. Script: `scripts/02_01.sim_randomCausal_sampleOverlap.R`.

## Reproducibility

Each replicate is seeded from its run number, and re-running a script on the same machine gives
byte-identical output. Running the same replicate on different compute nodes can give very small
numerical differences (we saw differences of about 1e-7 in the finemappingMR estimates, and a few
flipped genotypes in the simulated reference panel, between a Xeon Gold 6242R node and an older
AVX2-only node). This is likely due to CPU-dependent numerical libraries (e.g. BLAS kernels).
Results from runs on different nodes should therefore be expected to agree only up to
numerical precision, not bit for bit.
