library("argparser")
library("data.table")
library("stringr")
library("finemappingMR")
library("reticulate")
library("GenomicRanges")
library("GFA")
library("dplyr")

p <- arg_parser("Script that uses the GFA R package to estimate the cross-trait
                LD-score regression intercept, using protein from UKB-PPP and total
                cholesterol from the Neale lab GWAS.")

p <- add_argument(p, "--exposure_protein", help = "Name of protein to use")
p <- add_argument(p, "--outcome", help = "Name of outcome to use")
p <- add_argument(p, "--input_gwas", help = "Name of the GWAS file to use")
p <- add_argument(p, "--N_outcome", help = "Sample size of the outcome")
p <- add_argument(p, "--output", help = "Name of the file to output data frame
                  containing the estimated correlation parameter to.")

argv <- parse_args(p)

exposure <- argv$exposure_protein
outcome <- argv$outcome
N_outcome <- as.numeric(argv$N_outcome)

#Find the exposure summary statistic file
df_lists <- fread("/net/1000g/hmkang/etc/ukb/ppp/data/merged/lists/EURv2.all.list.tsv",
                  header = FALSE,
                  data.table = FALSE)

prot_lists <- unlist(strsplit(df_lists[[1]], split = ":", fixed = TRUE))[c(TRUE, FALSE, FALSE)]
idx_prot_curr <- which(prot_lists == exposure)
file_exposure <- df_lists[idx_prot_curr, 2]

df_exposure_full <- fread(cmd = str_glue("zcat {file_exposure}"),
                          header = TRUE,
                          data.table = FALSE)

df_exposure_full$ID <- gsub(":imp:v1", "", df_exposure_full$ID, fixed = TRUE)

#Read in the LD-scores (note these are on build 37)
df_ldscore <- fread(cmd = "zcat /net/1000g/hmkang/data/ldsc/UKBB/UKBB.ALL.ldscore/UKBB.EUR.25LDMS.l2.ldscore.gz",
                    header = TRUE,
                    data.table = FALSE)

ld_size <- nrow(df_ldscore) #not sure about this - think we discussed it and its fine (think it is meant to be the number it was computed on)

#Remove the MHC region (build 37 coordinates, as the LD-scores are on build 37)
df_ldscore <- df_ldscore[!(df_ldscore$CHR == 6 & df_ldscore$BP >= 28477797 & df_ldscore$BP <= 33448354),]

#Now reduce df_exposure_full to reduce memory usage
common_vars <- intersect(df_ldscore$SNP, df_exposure_full$ID)

df_ldscore <- df_ldscore[df_ldscore$SNP %in% common_vars,]
df_exposure_full <- df_exposure_full[df_exposure_full$ID %in% common_vars,]

#Get chromosome ranges to read in the outcome data
chr_ranges <- df_ldscore %>%
  group_by(CHR) %>%
  summarise(
    start = min(BP, na.rm = TRUE),
    end   = max(BP, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(chr_start_end = paste0(CHR, ":", start, "-", end))

file_gwas <- argv$input_gwas
df_outcome <- data.frame()

for(i in 1:nrow(chr_ranges)){
  print
  range_curr <- chr_ranges$chr_start_end[i]
  df_outcome_curr <- fread(cmd = str_glue("tabix -h {file_gwas} {range_curr}"),
                           header = FALSE,
                           data.table = FALSE)
  
  df_outcome_curr$snp <- paste(df_outcome_curr[[1]], df_outcome_curr[[2]], df_outcome_curr[[3]], df_outcome_curr[[4]], sep = ":")
  df_outcome_curr <- df_outcome_curr[df_outcome_curr$snp %in% common_vars,]
  df_outcome <- rbind(df_outcome, df_outcome_curr)
}

colnames(df_outcome) <-  c(
  "chr", "pos", "ref", "alt", "af_meta_hq",
  "beta_meta_hq", "se_meta_hq", "neglog10_pval_meta_hq",
  "neglog10_pval_heterogeneity_hq", "af_meta", "beta_meta",
  "se_meta", "neglog10_pval_meta",
  "neglog10_pval_heterogeneity", "af_AFR", "af_AMR",
  "af_CSA", "af_EAS", "af_EUR", "af_MID",
  "beta_AFR", "beta_AMR", "beta_CSA", "beta_EAS",
  "beta_EUR", "beta_MID", "se_AFR", "se_AMR",
  "se_CSA", "se_EAS", "se_EUR", "se_MID",
  "neglog10_pval_AFR", "neglog10_pval_AMR",
  "neglog10_pval_CSA", "neglog10_pval_EAS",
  "neglog10_pval_EUR", "neglog10_pval_MID",
  "low_confidence_AFR", "low_confidence_AMR",
  "low_confidence_CSA", "low_confidence_EAS",
  "low_confidence_EUR", "low_confidence_MID", "snp"
)

df_outcome <- df_outcome[,c("chr", "pos", "ref", "alt", "snp", "af_EUR",
                            "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR")]

#Now remove variants of low confidence (outcome) and with MAF < 0.05 in both data sets
df_outcome <- df_outcome[!is.na(df_outcome$low_confidence_EUR) & !df_outcome$low_confidence_EUR,]
df_outcome <- df_outcome[pmin(df_outcome$af_EUR, 1-df_outcome$af_EUR) > 0.05,]
df_exposure_full <- df_exposure_full[pmin(df_exposure_full$A1FREQ, 1 - df_exposure_full$A1FREQ) > 0.05,]


#Intersect the variants in both data frames (note doing it this way might delete some where the alleles are in the opposite order but this should be OK)
common_vars <- Reduce(intersect, list(df_ldscore$SNP, df_outcome$snp, df_exposure_full$ID))

length(common_vars) #995,436 for PCSK9

df_ldscore <- df_ldscore[df_ldscore$SNP %in% common_vars,]
df_outcome <- df_outcome[df_outcome$snp %in% common_vars,]
df_exposure_full <- df_exposure_full[df_exposure_full$ID %in% common_vars,]

#Note that at some point I was getting rid of duplicated variants but I'm not sure that was necessary

#Match the data frames 
df_exposure_full <- df_exposure_full[match(df_outcome$snp, df_exposure_full$ID),]
df_ldscore <- df_ldscore[match(df_outcome$snp, df_ldscore$SNP),]

all.equal(df_exposure_full$ID, df_ldscore$SNP) #TRUE for PCSK9
all.equal(df_outcome$snp, df_ldscore$SNP) #TRUE for PCSK9

#Make matrix of Z-scores
Z_hat <- matrix(c(df_exposure_full$BETA/df_exposure_full$SE, df_outcome$beta_EUR/df_outcome$se_EUR), ncol = 2, byrow = FALSE) ## Check this of course
ldscores <- df_ldscore$baseL2
N <- as.numeric(c(df_exposure_full$N[1], N_outcome)) ##

#Get rid of the NA rows in the Z_hat matrix
idx_na <- unique(c(which(is.na(Z_hat[,1])), which(is.na(Z_hat[,2]))))

if(length(idx_na) > 0){
  Z_hat <- Z_hat[-idx_na,]
  ldscores <- ldscores[-idx_na]
}

#Now run LDSC - looks like N needs to be numeric not integer
ldsc_run <- R_ldsc(
  Z_hat,
  ldscores,
  ld_size,
  N,
  return_gencov = FALSE,
  make_well_conditioned = TRUE,
  cond_num = 1e+05 - 1,
  blocks = NULL,
  ncores = 1
)

to_return <- ldsc_run$Se[1,2]

df_to_return <- data.frame(exposure = exposure, outcome = outcome, rho = to_return)

fwrite(df_to_return, file = argv$output, sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

