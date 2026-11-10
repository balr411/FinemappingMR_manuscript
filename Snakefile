# Snakemake pipeline for the finemappingMR manuscript simulations.
# Simulation 1: resampled LD from 5 proteins (GUSB, SERPINC1, F2, RBKS, BCAM), 5 random causal
# variants for the exposure and either 0 or 2 pleiotropic causal variants for the outcome.
# Simulation 2: as simulation 1, but with sample overlap between the exposure and outcome GWAS
# (rules ending in _sampleOverlap; outputs in 02.sim_resampled_sampleOverlap/).
# Simulation 3: misspecified LD (rules ending in _misspecifiedLD; outputs in 03.sim_misspecified_LD/).

import pandas as pd
import snakemake as _smk

REQUIRED_SNAKEMAKE = "7.12.1"
if _smk.__version__ != REQUIRED_SNAKEMAKE:
    raise WorkflowError(
        f"This workflow requires Snakemake {REQUIRED_SNAKEMAKE} (found {_smk.__version__}). "
        "Activate the environment with: conda activate finemappingMR_manuscript"
    )

gene_ranges = pd.read_csv("config/gene_ranges.tsv", sep="\t")

# gene -> "Chr:Start-End"
gene_to_region = {
    row["Gene"]: f'{row["Chr"]}:{row["Start"]}-{row["End"]}'
    for _, row in gene_ranges.iterrows()
}

MRLINK2 = "external/mrlink2/mr_link_2_standalone.py"

# Number of replicates; override on the command line with --config n_runs=10
RUN = range(1, int(config.get("n_runs", 200)) + 1)
GENES = ["GUSB", "SERPINC1", "F2", "RBKS", "BCAM"]
NUM_CAUSAL_X = [5]
# Override with e.g. --config num_causal_y=2 to restrict to one setting
NUM_CAUSAL_Y = [int(y) for y in str(config.get("num_causal_y", "0,2")).split(",")]
N_EXPOSURE = [5000]
N_OUTCOME = [5000]

# Sample overlap simulations
N_OVERLAPPING = [5000]
# Override with e.g. --config num_causal_y_overlap=0,2 to also run the pleiotropic setting
NUM_CAUSAL_Y_OVERLAP = [int(y) for y in str(config.get("num_causal_y_overlap", "0")).split(",")]
TRAIT_CORR = [300, 500, 800]

# Misspecified LD simulations
# Override with e.g. --config num_causal_y_misspecified=0,2 to also run the pleiotropic setting
NUM_CAUSAL_Y_MISSPECIFIED = [int(y) for y in str(config.get("num_causal_y_misspecified", "0")).split(",")]

# PanUKBB analysis (simulation-independent). Build with: snakemake panukbb
# Directory containing the Pan-UKBB biomarker GWAS files (biomarkers-<phenocode>-both_sexes-irnt.tsv.bgz).
# Override with --config panukbb_dir=/path/to/Pan_UKBB
PANUKBB_DIR = config.get("panukbb_dir", "/net/dumbo/home/balr/MR_Project/Data/Pan_UKBB")
panukbb_dict = pd.read_csv("config/panukbb/data_dictionary", sep="\t", header=None, skiprows=1,
                           names=["outcome", "phenocode", "sample_size"])
outcome_to_pheno = dict(zip(panukbb_dict["outcome"], panukbb_dict["phenocode"]))
outcome_to_n = dict(zip(panukbb_dict["outcome"], panukbb_dict["sample_size"]))
EXPOSURE_PROTEINS = [x.strip() for x in open("config/panukbb/proteins_to_run.txt")]
TRAITS = ["LDL", "triglycerides"]

rule all:
    input:
        expand("01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y, run = RUN),
        expand("01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam0{gam}_MRLink.res.txt", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y, run = RUN, gam = [0, 1, 2]),
        expand("02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, N_overlapping = N_OVERLAPPING, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y_OVERLAP, run = RUN, trait_corr = TRAIT_CORR),
        expand("02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam0{gam}_MRLink.res.txt", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, N_overlapping = N_OVERLAPPING, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y_OVERLAP, run = RUN, trait_corr = TRAIT_CORR, gam = [0, 1, 2]),
        expand("03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y_MISSPECIFIED, run = RUN),
        expand("03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam0{gam}_MRLink.res.txt", gene = GENES, N_exposure = N_EXPOSURE, N_outcome = N_OUTCOME, numCausalX = NUM_CAUSAL_X, numCausalY = NUM_CAUSAL_Y_MISSPECIFIED, run = RUN, gam = [0, 1, 2])

#Rule to run finemappingMR and generate the summary statistics 
rule sim_finemappingMR_resampledLD:
    input:
        ld = "00.inputs/{gene}/{gene}_LD_resampled.rds",
        af = "00.inputs/{gene}/{gene}_af_resampled.tsv"
    output:
        res = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes.gz",
        elbo_conv = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes.gz",
        trad_MR = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.tradMR.gz",
        singleVar = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.singleVar.gz",
        priorVar = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.priorVar.gz", 
        posteriorMean = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.posteriorMean.gz",
        expectedLD = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.expectedLD.gz",
        MRLink_exp_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam01 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam01 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam02 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam02 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        cojo_exp_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam01 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam01 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam02 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam02 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz"
    params:
        MRLink_exp_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        MRLink_out_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_exp_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_out_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/"
    shell:
        "Rscript scripts/01_01.sim_randomCausal.R --run {wildcards.run} --N_exposure {wildcards.N_exposure} --N_outcome {wildcards.N_outcome} \
        --output_res {output.res} --output_elboConv {output.elbo_conv} --output_tradMR {output.trad_MR} --output_singleVar {output.singleVar} \
        --output_priorVar {output.priorVar} --output_posteriorMean {output.posteriorMean} --output_MRlink2_exp_path {params.MRLink_exp_path}  --output_MRlink2_out_path {params.MRLink_out_path} \
        --output_expectedLD {output.expectedLD} --num_causal {wildcards.numCausalX} --num_pleio {wildcards.numCausalY} \
        --ld_file {input.ld} --af_file {input.af} \
        --output_cojo_exp_path {params.cojo_exp_path}  --output_cojo_out_path {params.cojo_out_path}"
        
#Rule to run MR-link-2
rule python_mr_link2:
    input:
        "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed", 
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz"
    output:
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_MRLink.res.txt",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_MRLink.res.txt",
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_MRLink.res.txt"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio",
        region = lambda wc: gene_to_region[wc.gene]
    shell:
        """
        for g in 0 1 2; do
            exp_gz="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_exp.gz"
            out_gz="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_out.gz"

            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            out_tmp="${{out_gz%.gz}}_tmp.tsv"

            out_res="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_MRLink.res.txt"

            zcat $exp_gz > $exp_tmp
            zcat $out_gz > $out_tmp

            python3 {MRLINK2} \
                --reference_bed {params.bed_prefix} \
                --sumstats_exposure $exp_tmp \
                --sumstats_outcome $out_tmp \
                --out $out_res \
                --maf 0.00000001 \
                --prespecified_regions {params.region} \
                --max_correlation 0.99 \
                --maf_threshold 0.000000001 

            rm -f $exp_tmp $out_tmp
        done
    """
 
rule gcta_exposure: 
    input:
        bed_file = "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed",
        cojo_exp_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        cojo_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio"
    shell:
        """
        for g in 0 1 2; do
            
            exp_gz="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_exp.tsv"
            out_path="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}"
            
            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            
            zcat $exp_gz > $exp_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $exp_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
                
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $exp_tmp
        done
    """
    
rule gcta_outcome:
    input:
        bed_file = "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed",
        cojo_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz"
    output:
        cojo_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio"
    shell:
        """
        for g in 0 1 2; do
            
            out_gz="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_out.tsv"
            out_path="01.sim_resampled/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.out"
            
            out_tmp="${{out_gz%.gz}}_tmp.tsv"
            
            zcat $out_gz > $out_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $out_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
            
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $out_tmp
        done
    """
    
rule cisMR_cML:
    input:
        ld_file = "00.inputs/{gene}/{gene}_LD_resampled.rds",
        af_file = "00.inputs/{gene}/{gene}_af_resampled.tsv",
        cojo_exp_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gwas_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gwas_gam0 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam1 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam2 = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz"
    params:
        gwasX_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        gwasY_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_exp_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/",
        cojo_out_path = "01.sim_resampled/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/"
    shell:
        "Rscript scripts/01_02.cisMR_cML.R  --run {wildcards.run} \
        --gwasX_path {params.gwasX_path} --gwasY_path {params.gwasY_path} --cojo_exp_path {params.cojo_exp_path} \
        --cojo_out_path {params.cojo_out_path} --ld_file {input.ld_file} --numCausalX {wildcards.numCausalX} \
        --numCausalY {wildcards.numCausalY} --af_file {input.af_file} --N_exposure {wildcards.N_exposure} --output {output}"


###################################################################################
# Simulation 2: sample overlap between the exposure and outcome GWAS
rule sim_finemappingMR_resampledLD_sampleOverlap:
    input:
        ld = "00.inputs/{gene}/{gene}_LD_resampled.rds",
        af = "00.inputs/{gene}/{gene}_af_resampled.tsv"
    output:
        res = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes.gz",
        elbo_conv = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes.gz",
        res_sampleOverlap = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes_sampleOverlap.gz",
        elbo_conv_sampleOverlap = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes_sampleOverlap.gz",
        res_sampleOverlap_conservative = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes_sampleOverlap_conservative.gz",
        trad_MR = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.tradMR.gz",
        singleVar = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.singleVar.gz",
        priorVar = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.priorVar.gz", 
        posteriorMean = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.posteriorMean.gz",
        expectedLD = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.expectedLD.gz",
        MRLink_exp_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam01 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam01 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam02 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam02 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        cojo_exp_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam01 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam01 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam02 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam02 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz"
    params:
        MRLink_exp_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/",
        MRLink_out_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/",
        cojo_exp_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/",
        cojo_out_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/"
    shell:
        "Rscript scripts/02_01.sim_randomCausal_sampleOverlap.R --run {wildcards.run} --N_exposure {wildcards.N_exposure} --N_outcome {wildcards.N_outcome} \
        --output_res {output.res} --output_elboConv {output.elbo_conv} --output_tradMR {output.trad_MR} --output_singleVar {output.singleVar} \
        --output_priorVar {output.priorVar} --output_posteriorMean {output.posteriorMean} --output_MRlink2_exp_path {params.MRLink_exp_path}  --output_MRlink2_out_path {params.MRLink_out_path} \
        --output_expectedLD {output.expectedLD} --num_causal {wildcards.numCausalX} --num_pleio {wildcards.numCausalY} --output_res_sampleOverlap_conservative {output.res_sampleOverlap_conservative} \
        --ld_file {input.ld} --af_file {input.af} --output_res_sampleOverlap {output.res_sampleOverlap} --output_elboConv_sampleOverlap {output.elbo_conv_sampleOverlap} \
        --output_cojo_exp_path {params.cojo_exp_path}  --output_cojo_out_path {params.cojo_out_path} --N_overlapping {wildcards.N_overlapping} --R_obs_times_1000 {wildcards.trait_corr} "


#Add back in the following lines to the input if I want to calculate the rho in different ways:
#        res_sampleOverlap_2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes_sampleOverlap_Zscore_cor.gz",
#        elbo_conv_sampleOverlap_2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes_sampleOverlap_Zscore_cor.gz",
#        res_sampleOverlap_3 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes_sampleOverlap_tetrachoric.gz",
#        elbo_conv_sampleOverlap_3 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes_sampleOverlap_tetrachoric.gz",
        
#Rule to run MR-link-2 assuming sample overlap
rule python_mr_link2_sampleOverlap:
    input:
        "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed", 
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz"
    output:
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_MRLink.res.txt",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_MRLink.res.txt",
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_MRLink.res.txt"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio",
        region = lambda wc: gene_to_region[wc.gene]
    shell: ## fix prespecified_regions
        """
        for g in 0 1 2; do
            exp_gz="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_exp.gz"
            out_gz="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_out.gz"

            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            out_tmp="${{out_gz%.gz}}_tmp.tsv"

            out_res="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/gam0${{g}}_MRLink.res.txt"

            zcat $exp_gz > $exp_tmp
            zcat $out_gz > $out_tmp

            python3 {MRLINK2} \
                --reference_bed {params.bed_prefix} \
                --sumstats_exposure $exp_tmp \
                --sumstats_outcome $out_tmp \
                --out $out_res \
                --maf 0.00000001 \
                --prespecified_regions {params.region} \
                --max_correlation 0.99 \
                --maf_threshold 0.000000001 

            rm -f $exp_tmp $out_tmp
        done
    """
        
rule gcta_exposure_sampleOverlap: 
    input:
        bed_file = "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed",
        cojo_exp_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        cojo_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio"
    shell:
        """
        for g in 0 1 2; do
            
            exp_gz="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_exp.tsv"
            out_path="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}"
            
            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            
            zcat $exp_gz > $exp_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $exp_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
                
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $exp_tmp
        done
    """
    
rule gcta_outcome_sampleOverlap:
    input:
        bed_file = "00.inputs/{gene}/{gene}_resampled_hg38_genio.bed",
        cojo_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz" 
    output:
        cojo_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo"
    params:
        bed_prefix = "00.inputs/{gene}/{gene}_resampled_hg38_genio"
    shell:
        """
        for g in 0 1 2; do
            
            out_gz="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_out.tsv"
            out_path="02.sim_resampled_sampleOverlap/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.N_overlapping}/{wildcards.numCausalX}/{wildcards.numCausalY}/overlap_{wildcards.trait_corr}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.out"
            
            out_tmp="${{out_gz%.gz}}_tmp.tsv"
            
            zcat $out_gz > $out_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $out_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
            
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $out_tmp
        done
    """

#01_02.cisMR_cML.R script should work since the for loop has the same gammas as before
rule cisMR_cML_sampleOverlap:
    input:
        ld_file = "00.inputs/{gene}/{gene}_LD_resampled.rds",
        af_file = "00.inputs/{gene}/{gene}_af_resampled.tsv",
        cojo_exp_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gwas_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gwas_gam0 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam1 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam2 = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz"
    params:
        gwasX_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/",
        gwasY_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/",
        cojo_exp_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/",
        cojo_out_path = "02.sim_resampled_sampleOverlap/{gene}/{N_exposure}/{N_outcome}/{N_overlapping}/{numCausalX}/{numCausalY}/overlap_{trait_corr}/{run}/cojo/"
    shell:
        "Rscript scripts/01_02.cisMR_cML.R  --run {wildcards.run} \
        --gwasX_path {params.gwasX_path} --gwasY_path {params.gwasY_path} --cojo_exp_path {params.cojo_exp_path} \
        --cojo_out_path {params.cojo_out_path} --ld_file {input.ld_file} --numCausalX {wildcards.numCausalX} \
        --numCausalY {wildcards.numCausalY} --af_file {input.af_file} --N_exposure {wildcards.N_exposure} --output {output}"


###################################################################################
# Simulation 3: misspecified LD. The summary statistics are simulated with the resampled LD,
# but finemappingMR, cisMR-cML, MR-link-2 and GCTA use LD from an independently simulated reference panel.
rule sim_finemappingMR_misspecifiedLD:
    input:
        ld = "00.inputs/{gene}/{gene}_LD_resampled.rds",
        af = "00.inputs/{gene}/{gene}_af_resampled.tsv",
        ld_orig = "00.inputs/{gene}/{gene}_LD.rds",
        af_orig = "00.inputs/{gene}/{gene}_af.tsv"
    output:
        res = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.BayesianRes.gz",
        elbo_conv = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.ELBORes.gz",
        trad_MR = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.tradMR.gz",
        singleVar = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.singleVar.gz",
        priorVar = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.priorVar.gz", 
        posteriorMean = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.posteriorMean.gz",
        expectedLD = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.expectedLD.gz",
        MRLink_exp_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam01 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam01 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        MRLink_exp_gam02 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        MRLink_out_gam02 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        cojo_exp_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam01 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam01 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gam02 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_out_gam02 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        bed = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bed",
        bim = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bim",
        fam = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.fam",
        ld_panel = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/external_ld.rds"
    params:
        MRLink_exp_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        MRLink_out_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_exp_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_out_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        bed_prefix = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno"
    shell:
        "Rscript scripts/03_01.sim_randomCausal_misspecifiedLD.R --run {wildcards.run} --N_exposure {wildcards.N_exposure} --N_outcome {wildcards.N_outcome} \
        --output_res {output.res} --output_elboConv {output.elbo_conv} --output_tradMR {output.trad_MR} --output_singleVar {output.singleVar} \
        --output_priorVar {output.priorVar} --output_posteriorMean {output.posteriorMean} --output_MRlink2_exp_path {params.MRLink_exp_path}  --output_MRlink2_out_path {params.MRLink_out_path} \
        --output_expectedLD {output.expectedLD} --num_causal {wildcards.numCausalX} --num_pleio {wildcards.numCausalY} \
        --ld_file {input.ld} --af_file {input.af} --ld_file_orig {input.ld_orig} --af_file_orig {input.af_orig} \
        --output_cojo_exp_path {params.cojo_exp_path}  --output_cojo_out_path {params.cojo_out_path} --output_bed_prefix {params.bed_prefix} \
        --ld_file_panel {output.ld_panel}"
        
#bed = temp("03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bed"),
#        bim = temp("03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bim"),
#        fam = temp("03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.fam")

#Rule to run MR-link-2
rule python_mr_link2_misspecifiedLD:
    input:
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bed",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bim",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.fam",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_exp.gz",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.MRLink_out.gz"
    output:
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_MRLink.res.txt",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_MRLink.res.txt",
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_MRLink.res.txt"
    params:
        bed_prefix = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno",
        region = lambda wc: gene_to_region[wc.gene]
    shell: 
        """
        for g in 0 1 2; do
            exp_gz="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_exp.gz"
            out_gz="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.MRLink_out.gz"

            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            out_tmp="${{out_gz%.gz}}_tmp.tsv"

            out_res="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_MRLink.res.txt"

            zcat $exp_gz > $exp_tmp
            zcat $out_gz > $out_tmp

            python3 {MRLINK2} \
                --reference_bed {params.bed_prefix} \
                --sumstats_exposure $exp_tmp \
                --sumstats_outcome $out_tmp \
                --out $out_res \
                --maf 0.00000001 \
                --prespecified_regions {params.region} \
                --max_correlation 0.99 \
                --maf_threshold 0.000000001 

            rm -f $exp_tmp $out_tmp
        done
    """
    
rule gcta_exposure_misspecifiedLD: 
    input:
        bed_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bed",
        bim_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bim",
        fam_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.fam",
        cojo_exp_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        cojo_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo"
    params:
        bed_prefix = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno"
    shell:
        """
        for g in 0 1 2; do
            
            exp_gz="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_exp.tsv"
            out_path="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}"
            
            exp_tmp="${{exp_gz%.gz}}_tmp.tsv"
            
            zcat $exp_gz > $exp_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $exp_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
                
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $exp_tmp
        done
    """
    
rule gcta_outcome_misspecifiedLD:
    input:
        bed_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bed",
        bim_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.bim",
        fam_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno.fam",
        cojo_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz" ## Stopped here
    output:
        cojo_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo"
    params:
        bed_prefix = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/geno"
    shell:
        """
        for g in 0 1 2; do
            
            out_gz="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.cojo_out.tsv"
            out_path="03.sim_misspecified_LD/{wildcards.gene}/{wildcards.N_exposure}/{wildcards.N_outcome}/{wildcards.numCausalX}/{wildcards.numCausalY}/{wildcards.run}/cojo/gam0${{g}}_exposureSize_{wildcards.numCausalX}_outcomeSize_{wildcards.numCausalY}_simNum_{wildcards.run}.out"
            
            out_tmp="${{out_gz%.gz}}_tmp.tsv"
            
            zcat $out_gz > $out_tmp

            gcta \
                --bfile {params.bed_prefix} \
                --cojo-file $out_tmp \
                --cojo-slct \
                --cojo-p 1e-6 \
                --maf 0.00001 \
                --out $out_path
            
            if [ ! -f ${{out_path}}.jma.cojo ]; then
                echo -e "Chr\tSNP\tbp\tfreq\trefA\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r" > ${{out_path}}.jma.cojo
            fi
            
            rm -f $out_tmp
        done
    """
    
rule cisMR_cML_misspecifiedLD:
    input:
        ld_file = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/external_ld.rds",
        af_file = "00.inputs/{gene}/{gene}_af_resampled.tsv", #Note that this is not the right AF file but it only uses it to match the variants with the LD file so it should be fine
        cojo_exp_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_exp_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.jma.cojo",
        cojo_out_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.out.jma.cojo",
        cojo_out_gwas_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_out_gwas_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_out.tsv.gz",
        cojo_exp_gwas_gam0 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam00_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam1 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam01_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz",
        cojo_exp_gwas_gam2 = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/gam02_exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cojo_exp.tsv.gz"
    output:
        "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/exposureSize_{numCausalX}_outcomeSize_{numCausalY}_simNum_{run}.cisMRcML.res.tsv.gz"
    params:
        gwasX_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        gwasY_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/",
        cojo_exp_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/",
        cojo_out_path = "03.sim_misspecified_LD/{gene}/{N_exposure}/{N_outcome}/{numCausalX}/{numCausalY}/{run}/cojo/"
    shell:
        "Rscript scripts/01_02.cisMR_cML.R  --run {wildcards.run} \
        --gwasX_path {params.gwasX_path} --gwasY_path {params.gwasY_path} --cojo_exp_path {params.cojo_exp_path} \
        --cojo_out_path {params.cojo_out_path} --ld_file {input.ld_file} --numCausalX {wildcards.numCausalX} \
        --numCausalY {wildcards.numCausalY} --af_file {input.af_file} --N_exposure {wildcards.N_exposure} --output {output}"

###################################################################################
# Analysis 4: PanUKBB. UKB-PPP protein cis-pQTLs (exposure) and Pan-UKBB lipid traits (outcome).
# Outputs are in 04.PanUKBB_analysis/. Note that these rules read the UKB-PPP summary statistics and
# UKBB LD matrices from their locations on the cluster (see the scripts).
wildcard_constraints:
    outcome = "|".join(TRAITS)

# Not part of the default target. Run with: snakemake panukbb
rule panukbb:
    input:
        expand("04.PanUKBB_analysis/MR/finemappingMR/{outcome}/{exposure}/finemappingMR.res.tsv.gz", exposure = EXPOSURE_PROTEINS, outcome = TRAITS),
        expand("04.PanUKBB_analysis/MR/tradMR/{outcome}/{exposure}/tradMR.res.tsv.gz", exposure = EXPOSURE_PROTEINS, outcome = TRAITS),
        expand("04.PanUKBB_analysis/IVs/{outcome}/{exposure}/FinemappingMR_IVs.txt.gz", exposure = EXPOSURE_PROTEINS, outcome = TRAITS)

#This rule calculates the cross-trait correlation between the protein and trait of interest
rule cross_trait_corr:
    input:
        trait_file = lambda wildcards: f"{PANUKBB_DIR}/biomarkers-{outcome_to_pheno[wildcards.outcome]}-both_sexes-irnt.tsv.bgz"
    output:
        "04.PanUKBB_analysis/ldsc/{exposure}/{outcome}/{exposure}_{outcome}.ldsc_rho_est.tsv"
    params:
        N_outcome = lambda wildcards: outcome_to_n[wildcards.outcome]
    shell:
        """
        Rscript scripts/04_01.cross_trait_correlation_ldsc.R --exposure_protein {wildcards.exposure} \
        --input_gwas {input.trait_file} --N_outcome {params.N_outcome} --outcome {wildcards.outcome} --output {output}
        """

#This rule runs finemappingMR (initialized from SuSiE and GSMR) and the traditional MR methods, and writes
#out the instruments used by the traditional methods, GSMR and finemappingMR
rule analysis:
    input:
        ldsc = "04.PanUKBB_analysis/ldsc/{exposure}/{outcome}/{exposure}_{outcome}.ldsc_rho_est.tsv",
        trait_file = lambda wildcards: f"{PANUKBB_DIR}/biomarkers-{outcome_to_pheno[wildcards.outcome]}-both_sexes-irnt.tsv.bgz"
    output:
        cs_x = "04.PanUKBB_analysis/MR/finemappingMR/{outcome}/{exposure}/finemappingMR.cs_x.rds",
        cs_y = "04.PanUKBB_analysis/MR/finemappingMR/{outcome}/{exposure}/finemappingMR.cs_y.rds",
        finemappingMR = "04.PanUKBB_analysis/MR/finemappingMR/{outcome}/{exposure}/finemappingMR.res.tsv.gz",
        tradMR = "04.PanUKBB_analysis/MR/tradMR/{outcome}/{exposure}/tradMR.res.tsv.gz",
        iv_trad = "04.PanUKBB_analysis/IVs/{outcome}/{exposure}/tradMR_IVs.txt.gz",
        iv_gsmr = "04.PanUKBB_analysis/IVs/{outcome}/{exposure}/gsmr_IVs.txt.gz",
        iv_fmr = "04.PanUKBB_analysis/IVs/{outcome}/{exposure}/FinemappingMR_IVs.txt.gz"
    params:
        N_outcome = lambda wildcards: outcome_to_n[wildcards.outcome]
    shell:
        """
        Rscript scripts/04_02.analysis.R --exposure_protein {wildcards.exposure} --outcome {wildcards.outcome} --outcome_ss {input.trait_file} \
        --ldsc_file {input.ldsc} --N_outcome {params.N_outcome} --cs_x {output.cs_x} --cs_y {output.cs_y} --output_finemappingMR {output.finemappingMR} \
        --output_tradMR {output.tradMR} --output_IVs_tradMR {output.iv_trad} --output_IVs_gsmr {output.iv_gsmr} --output_IVs_fmr {output.iv_fmr}
        """

