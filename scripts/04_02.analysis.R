library("argparser")
library("data.table")
library("stringr")
library("finemappingMR")
library("reticulate")
library("dplyr")
library("GenomicRanges")
library("susieR")
library("gsmr2")
library("TwoSampleMR")

p <- arg_parser("Script that runs finemappingMR, GSMR, SMR, IVW, median, and RAPS
                on a given protein-trait combination, and writes out the instruments
                used by the traditional methods, GSMR and finemappingMR.")

p <- add_argument(p, "--exposure_protein", help = "Name of protein to use")
p <- add_argument(p, "--outcome", help = "Name of outcome trait to use")
p <- add_argument(p, "--outcome_ss", help = "Name of outcome summary stat file")
p <- add_argument(p, "--N_outcome", help = "Sample size of the outcome study")
p <- add_argument(p, "--ldsc_file", help = "Name of the LDSC file")
p <- add_argument(p, "--cs_x", help = "Name of .rds file to output the exposure
                  credible sets to")
p <- add_argument(p, "--cs_y", help = "Name of .rds file to output the outcome 
                  credible sets to")
p <- add_argument(p, "--output_finemappingMR", help = "Name of gzipped finemappingMR output file")
p <- add_argument(p, "--output_tradMR", help = "Name of gzipped tradMR output file")
p <- add_argument(p, "--output_IVs_tradMR", help = "Name of gzipped file to output the instruments used by the
                  traditional MR methods to")
p <- add_argument(p, "--output_IVs_gsmr", help = "Name of gzipped file to output the instruments used by GSMR to
                  (the highest PIP variant from each exposure SuSiE credible set)")
p <- add_argument(p, "--output_IVs_fmr", help = "Name of gzipped file to output the highest PIP variant from each
                  finemappingMR exposure credible set to")

argv <- parse_args(p)

#Set a seed so that everything using random sampling is reproducible (the bootstrap SE of the
#weighted median in TwoSampleMR, and the samples drawn by finemappingMR)
set.seed(1)

#Modified MR function that fixes issue for for MR RAPS
mr_modified <- function (dat, 
                         parameters = default_parameters(), 
                         method_list = subset(mr_method_list(), use_by_default)$obj){
  
  mr_raps_modified <- function (b_exp, b_out, se_exp, se_out,parameters) 
  {
    out <- try(suppressMessages(mr.raps::mr.raps(b_exp, b_out, se_exp, se_out,
                                                 over.dispersion = parameters$over.dispersion, 
                                                 loss.function = parameters$loss.function,
                                                 diagnosis = FALSE)),
               silent = T)
    
    # The estimated overdispersion parameter is very small. Consider using the simple model without overdispersion
    # When encountering such warning, change the over.dispersion as 'FASLE'
    
    if ('try-error' %in% class(out))
    {
      output = list(b = NA, se = NA, pval = NA, nsnp = NA)
    }
    else
    {
      output = list(b = out$beta.hat, se = out$beta.se, 
                    pval = pnorm(-abs(out$beta.hat/out$beta.se)) * 2, nsnp = length(b_exp))
    }
    return(output)
  }
  
  method_list_modified <- stringr::str_replace_all(method_list, "mr_raps","mr_raps_modified")
  
  mr_tab <- plyr::ddply(dat, c("id.exposure", "id.outcome"),function(x1)
  {
    x <- subset(x1, mr_keep)
    
    if (nrow(x) == 0) {
      message("No SNPs available for MR analysis of '", x1$id.exposure[1], "' on '", x1$id.outcome[1], "'")
      return(NULL)
    }
    else {
      message("Analysing '", x1$id.exposure[1], "' on '", x1$id.outcome[1], "'")
    }
    res <- lapply(method_list_modified, function(meth)
    {
      get(meth)(x$beta.exposure, x$beta.outcome, x$se.exposure, x$se.outcome, parameters)
    }
    )
    
    methl <- mr_method_list()
    mr_tab <- data.frame(outcome = x$outcome[1], exposure = x$exposure[1], 
                         method = methl$name[match(method_list, methl$obj)], 
                         nsnp = sapply(res, function(x) x$nsnp), 
                         b = sapply(res, function(x) x$b), 
                         se = sapply(res, function(x) x$se), 
                         pval = sapply(res, function(x) x$pval))
    
    mr_tab <- subset(mr_tab, !(is.na(b) & is.na(se) & is.na(pval)))
    
    return(mr_tab)
  }
  )
  return(mr_tab)
}

#LD pruning function written by ChatGPT
ld_prune <- function(df, cor_mat, r2_thresh = 0.01, p_thresh = 5e-8,
                     p_col = "pval", z_col = "z") {
  
  # Checks
  if (!is.matrix(cor_mat))
    stop("cor_mat must be a matrix")
  
  if (nrow(df) != nrow(cor_mat) || nrow(cor_mat) != ncol(cor_mat))
    stop("Dimensions of df and cor_mat do not match")
  
  if (!p_col %in% names(df))
    stop(sprintf("Column '%s' not found in df", p_col))
  
  # Original indices
  orig_idx <- seq_len(nrow(df))
  
  # Filter by p-value threshold
  keep_idx <- which(df[[p_col]] < p_thresh)
  
  if (length(keep_idx) == 0)
    return(integer(0))
  
  df_sub <- df[keep_idx, , drop = FALSE]
  cor_sub <- cor_mat[keep_idx, keep_idx, drop = FALSE]
  orig_sub <- orig_idx[keep_idx]
  
  # Order by descending |z| (equivalent to ascending p-value). Do not order by the
  # p-value itself: for strong signals (|z| > ~37) 2*pnorm(-|z|) underflows to 0 (or to
  # denormals, depending on the R build), which makes the order position-dependent and
  # R-version-dependent.
  ord <- order(-abs(df_sub[[z_col]]))
  
  df_sub <- df_sub[ord, , drop = FALSE]
  cor_sub <- cor_sub[ord, ord, drop = FALSE]
  orig_sub <- orig_sub[ord]
  
  kept <- logical(nrow(df_sub))
  removed <- logical(nrow(df_sub))
  
  for (i in seq_len(nrow(df_sub))) {
    
    if (removed[i])
      next
    
    kept[i] <- TRUE
    
    # prune variants in LD
    ld_hits <- which((cor_sub[i, ]^2) > r2_thresh)
    
    removed[ld_hits] <- TRUE
    
    # keep self
    removed[i] <- FALSE
  }
  
  # Return original row indices
  orig_sub[kept]
}

use_python(Sys.which("python3"), required = TRUE)

exposure <- argv$exposure_protein
outcome_n <- as.numeric(argv$N_outcome)
file_outcome <- argv$outcome_ss

df_res <- fread(cmd = "zcat /net/1000g/hmkang/etc/ukb/ppp/finemapping/sentinel/EURv2_merged_sentinel.cis_trans.wgs.tsv.gz",
                header = TRUE,
                data.table = FALSE)

#Filter to only the exposure
df_res <- df_res[df_res$GENE == exposure,]

#Keep only the cis SNP
df_res <- df_res[df_res$TYPE == "cis",, drop = FALSE]

#Remove HLA variants 
idx_hla <- which(df_res[[1]] == 6 & ((df_res$POS >= 28510120 & df_res$POS <= 33480577)))

if(length(idx_hla) > 0){
  df_res <- df_res[-idx_hla, ]
}

#Now remove variants with p-value < 5e-8
df_res <- df_res[df_res$LOG10P > -log10(5e-8),]

#Now create regions +- 500kb of these signals:
df_res$START <- pmax(df_res$POS - 500000, 1)
df_res$END <- df_res$POS + 500000

myranges <- GRanges(seqnames = df_res[[1]],
                    ranges = IRanges(start = df_res$START,
                                     end = df_res$END))

myranges_red <- reduce(myranges)
myranges_red_df <- data.frame(chr = as.character(seqnames(myranges_red)),
                              start = start(myranges_red),
                              end = end(myranges_red))

##################################################
#Now get a list of the ranges of the LD files that Hyun has at /net/1000g/hmkang/data/UKBB_LD/

#Note that some of the LD files end in the prefix ".npz2"
#According to the Alkes Price group (https://github.com/omerwe/polyfun/issues/17),
#These files contain regions where there was extremely long LD, and both SuSiE and 
#FINEMAP reported many false positives. Potentially it might be a good idea to delete
#them? For now I will halt the program when one appears, and manually go to examples
#where this is an issue

ld_files_gz <- system("ls /net/1000g/hmkang/data/UKBB_LD/", intern = TRUE)
ld_files_gz <- ld_files_gz[!(ld_files_gz %in% c("baselineLF_v2.2.UKB.polyfun.tar.gz", "baselineLF_v2.2.UKB.tar.gz", "readme_ld.txt"))]

#Now get the ranges
ld_files_gz <- ld_files_gz[grepl("\\.gz$", ld_files_gz)]
ld_files_gz <- gsub(".gz", "", ld_files_gz)
tmp_vec <- unlist(strsplit(ld_files_gz, split = "_", fixed = TRUE))
chr_ld <- as.numeric(gsub("chr", "", tmp_vec[c(TRUE, FALSE, FALSE)]))
start_ld <- as.numeric(tmp_vec[c(FALSE, TRUE, FALSE)])
end_ld <- as.numeric(tmp_vec[c(FALSE, FALSE, TRUE)])

#Import Python function that reads in the LD matrix
source_python("scripts/04_00.python_scripts.py")

#Read in the summary statistics for cholesterol
#df_outcome <- fread("zcat /net/dumbo/home/balr/MR_Project/Data/UKBB/30690_irnt.gwas.imputed_v3.both_sexes.varorder.tsv.bgz",
#                    header = TRUE,
#                    data.table = FALSE)

#Read in the outcome summary statistics in the for loop as its too large of a file

exposure_xty <- list()
outcome_xty <- list()
exposure_xtx <- list()
outcome_xtx <- list()

if(nrow(myranges_red_df) > 1){
  stop("More than one region")
}

for(i in 1:nrow(myranges_red_df)){
  print(i)
  
  chr_curr <- as.integer(as.character(myranges_red_df$chr))[i] #For some reason this was a factor and was converting 15 to 9?? - should check that this doesn't happen in the other analysis
  reg_start <- as.integer(as.character(myranges_red_df$start))[i]
  reg_end <- as.integer(as.character(myranges_red_df$end))[i]
  
  #Read in the protein data
  df_full_sum_stat <- fread(cmd = str_glue("tabix -h /net/1000g/hmkang/etc/ukb/ppp/data/merged/EURv2.merged.{chr_curr}.tsv.gz {chr_curr}:{reg_start}-{reg_end}"),
                            header = TRUE,
                            data.table = FALSE)
  
  #Get range in hg37 to read in 
  id_hg37 <- gsub(":imp:v1", "", df_full_sum_stat$ID, fixed = TRUE)
  pos_hg37_range <- as.numeric(unlist(strsplit(id_hg37, split = ":", fixed = TRUE))[c(FALSE, TRUE, FALSE, FALSE)])
  
  #Before continuing, remove SNPs which moved >1Mb from hg38 to hg37
  #This was well intentioned but sometimes the entire region is moved that far
  #So check that there is only one or two and switch it only then
  dif_hg38_hg37 <- abs(df_full_sum_stat$POS - pos_hg37_range)
  idx_flag <- which(dif_hg38_hg37 > 1000000)

  if(length(idx_flag) > 0 & length(idx_flag) < 100){
    df_full_sum_stat <- df_full_sum_stat[-idx_flag,]
    id_hg37 <- id_hg37[-idx_flag]
    pos_hg37_range <- pos_hg37_range[-idx_flag]
  }
  
  #Note that BPIFB2 was an outlier in that the entire region got moved far, but
  #one variant was likely lifted over incorrectly, so fix it:
  if(exposure == "BPIFB2"){
    idx_flag <- which(pos_hg37_range == 37007589)
    df_full_sum_stat <- df_full_sum_stat[-idx_flag,]
    id_hg37 <- id_hg37[-idx_flag]
    pos_hg37_range <- pos_hg37_range[-idx_flag]
  }
  
  reg_start_hg37 <- min(pos_hg37_range)
  reg_end_hg37 <- max(pos_hg37_range)
  
  #Read in the outcome data
  df_outcome_red <- fread(cmd = str_glue("tabix -h {file_outcome} {chr_curr}:{reg_start_hg37}-{reg_end_hg37}"),
                          header = FALSE,
                          data.table = FALSE)
  
  colnames(df_outcome_red) <- c(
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
    "low_confidence_EUR", "low_confidence_MID"
  )
  
  #Find the genes in the protein data corresponding to the exposure of interest
  genes_full <- unlist(strsplit(colnames(df_full_sum_stat)[seq(from = 11, to = ncol(df_full_sum_stat), by = 6)], split = ":", fixed = TRUE))[c(TRUE, FALSE, FALSE, FALSE)]
  idx_exposure <- which(genes_full == exposure) 
  
  df_exposure <- df_full_sum_stat[,c(1:5, (idx_exposure*6):(idx_exposure*6 + 5))]
  
  #Remove all of the non-European columns of the outcome data
  df_outcome_red <- df_outcome_red[,c("chr", "pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR")]
  
  #Remove duplicated positions
  df_exposure <- anti_join(df_exposure, df_exposure[duplicated(df_exposure[,2]),], by = "POS")
  df_outcome_red <- anti_join(df_outcome_red, df_outcome_red[duplicated(df_outcome_red[,2]),], by = "pos")
  
  #Get rid of the rows with NA
  df_exposure <- df_exposure[complete.cases(df_exposure),]
  df_outcome_red <- df_outcome_red[complete.cases(df_outcome_red),]
  
  #Get rid of low confidence outcome variants and those with MAC < 50
  df_outcome_red <- df_outcome_red[!df_outcome_red$low_confidence_EUR,]
  df_outcome_red <- df_outcome_red[2*outcome_n*df_outcome_red$af_EUR > 50,]
  
  #Get rid of the indels
  idx_indel_exposure <- which(nchar(df_exposure$ALLELE0) > 1 | nchar(df_exposure$ALLELE1) > 1)
  idx_indel_outcome <- which(nchar(df_outcome_red$ref) > 1 | nchar(df_outcome_red$alt) > 1)
  
  if(length(idx_indel_exposure) > 0){
    df_exposure <- df_exposure[-idx_indel_exposure,]
  }
  
  if(length(idx_indel_outcome) > 0){
    df_outcome_red <- df_outcome_red[-idx_indel_outcome,]
  }
  
  #Add in SNP column and SNP_rev column for the outcome
  df_outcome_red$snp <- paste(df_outcome_red$chr, df_outcome_red$pos, df_outcome_red$ref, df_outcome_red$alt, sep = ":") #Check ref and alt meaning
  
  #Add in hg37 IDs for exposure study
  df_exposure$ID_hg37 <- gsub(":imp:v1", "", df_exposure$ID, fixed = TRUE)
  
  #Note that the alleles could be switched
  tmp_var_hg37 <- unlist(strsplit(df_exposure$ID_hg37, split = ":", fixed = TRUE))
  chr_hg37 <- tmp_var_hg37[c(TRUE, FALSE, FALSE, FALSE)]
  pos_hg37 <- tmp_var_hg37[c(FALSE, TRUE, FALSE, FALSE)]
  ref_hg37 <- tmp_var_hg37[c(FALSE, FALSE, TRUE, FALSE)]
  alt_hg37 <- tmp_var_hg37[c(FALSE, FALSE, FALSE, TRUE)]
  
  id_exposure <- df_exposure$ID_hg37
  id_exposure_rev <- paste(chr_hg37, pos_hg37, 
                           alt_hg37, ref_hg37, sep = ":")
  
  #If there are any SNPs that are reversed in the outcome data set, switch it
  snps_rev <- intersect(df_outcome_red$snp, id_exposure_rev)
  
  if(length(snps_rev) > 0){
    idx_rev <- which(df_outcome_red$snp %in% snps_rev)
    alt_tmp <- df_outcome_red$alt[idx_rev]
    df_outcome_red$alt[idx_rev] <- df_outcome_red$ref[idx_rev]
    df_outcome_red$ref[idx_rev] <- alt_tmp
    df_outcome_red$af_EUR[idx_rev] <- 1 - df_outcome_red$af_EUR[idx_rev]
    df_outcome_red$beta_EUR[idx_rev] <- -df_outcome_red$beta_EUR[idx_rev]
    df_outcome_red$snp[idx_rev] <- paste(df_outcome_red$chr[idx_rev], 
                                         df_outcome_red$pos[idx_rev],
                                         df_outcome_red$ref[idx_rev],
                                         df_outcome_red$alt[idx_rev], sep = ":")
  }
  
  #Now match exposure and outcome sNPs
  snps_common <- intersect(df_outcome_red$snp, id_exposure)
  
  df_exposure <- df_exposure[id_exposure %in% snps_common,]
  df_outcome_red <- df_outcome_red[df_outcome_red$snp %in% snps_common,]
  
  #Put the variants in the same order
  pos_hg37 <- unlist(strsplit(df_exposure$ID_hg37, split = ":", fixed = TRUE))[c(FALSE, TRUE, FALSE, FALSE)]
  df_exposure$pos_hg37 <- as.numeric(pos_hg37)
  
  df_exposure <- df_exposure[order(df_exposure$pos_hg37),]
  df_outcome_red <- df_outcome_red[match(df_exposure$ID_hg37, df_outcome_red$snp),]
  
  if(!isTRUE(all.equal(df_exposure$ID_hg37, df_outcome_red$snp))){
    stop("Mismatched variants!")
  }
  
  #Now adjust the z-scores as in the SuSiE code (i.e. PVE-adjusted Z-scores):
  exposure_n <- as.numeric(df_exposure[1,7])
  exposure_adj <- (exposure_n - 1)/(df_exposure[,10]^2 + exposure_n - 2)
  z_exposure   <- sqrt(exposure_adj) * df_exposure[,10]
  df_exposure$z_adj <- z_exposure
  
  #Note we are probably supposed to do some correction for case-control ratio but its not done here
  outcome_z <- as.numeric(df_outcome_red$beta_EUR)/as.numeric(df_outcome_red$se_EUR)
  outcome_adj <- (outcome_n - 1)/(outcome_z^2 + outcome_n - 2)
  z_outcome   <- sqrt(outcome_adj) * outcome_z
  df_outcome_red$z_adj <- z_outcome
  
  #Removed the xty from here
  
  #Now try to match the LD
  lower_b37 <- min(df_exposure$pos_hg37)
  upper_b37 <- max(df_exposure$pos_hg37)
  
  idx_ld <- which(chr_ld == chr_curr & lower_b37 >= start_ld & upper_b37 <= end_ld)
  
  if(length(idx_ld) == 0){
    stop(str_glue("No matching LD file for i = {i}, hg37 region may be >3Mb"))
  }
  
  #Now read in the LD
  #Note that there could be multiple LD files containing the region, so just choose 
  #the first one
  reg_start_b37 <- start_ld[idx_ld[1]]
  reg_end_b37 <- end_ld[idx_ld[1]]
  
  ld_pos <- fread(cmd = str_glue("zcat /net/1000g/hmkang/data/UKBB_LD/chr{chr_curr}_{reg_start_b37}_{reg_end_b37}.gz"),
                  header = TRUE,
                  data.table = FALSE)
  
  
  #Some positions may not appear in the LD matrix, so check that first:
  ld_pos_id <- paste(ld_pos$chromosome, ld_pos$position, ld_pos$allele1, ld_pos$allele2, sep = ":")
  ld_pos_id_rev <- paste(ld_pos$chromosome, ld_pos$position, ld_pos$allele2, ld_pos$allele1, sep = ":")
  
  #If there are any variants in the LD file which are flipped, change them in 
  #the exposure and outcome data frames
  snps_ld_rev <- intersect(df_exposure$ID_hg37, ld_pos_id_rev)
  
  if(length(snps_ld_rev) > 0){ #Note that if ALLELE0 and ALLELE1 do not match the hg37 ALLELE0 and ALLELE1 we might be falsely flipping some? - They were all equal for PCSK9 though
    idx_to_switch <- which(df_exposure$ID_hg37 %in% snps_ld_rev)
    
    #Switch the outcome data - note that the exposure and outcome data should be in the same order
    alt_tmp <- df_outcome_red$alt[idx_to_switch]
    df_outcome_red$alt[idx_to_switch] <- df_outcome_red$ref[idx_to_switch]
    df_outcome_red$ref[idx_to_switch] <- alt_tmp
    df_outcome_red$af_EUR[idx_to_switch] <- 1 - df_outcome_red$af_EUR[idx_to_switch]
    df_outcome_red$beta_EUR[idx_to_switch] <- -df_outcome_red$beta_EUR[idx_to_switch]
    df_outcome_red$snp[idx_to_switch] <- paste(df_outcome_red$chr[idx_to_switch], 
                                               df_outcome_red$pos[idx_to_switch],
                                               df_outcome_red$ref[idx_to_switch],
                                               df_outcome_red$alt[idx_to_switch], sep = ":")
    
    #Switch the exposure data
    alt_exp_tmp <- df_exposure$ALLELE1[idx_to_switch]
    df_exposure$ALLELE1[idx_to_switch] <- df_exposure$ALLELE0[idx_to_switch]
    df_exposure$ALLELE0[idx_to_switch] <- alt_exp_tmp
    df_exposure[idx_to_switch, 6] <- 1 - df_exposure[idx_to_switch, 6]
    df_exposure[idx_to_switch, 8] <- -df_exposure[idx_to_switch, 8]
    df_exposure[idx_to_switch, 10] <- -df_exposure[idx_to_switch, 10]
    df_exposure$z_adj[idx_to_switch] <- -df_exposure$z_adj[idx_to_switch]
    
    ref_b37 <- unlist(strsplit(df_exposure$ID, split = ":", fixed = TRUE))[c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)]
    alt_b37 <- unlist(strsplit(df_exposure$ID, split = ":", fixed = TRUE))[c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE)]
    
    df_exposure$ID_hg37[idx_to_switch] <- paste(df_exposure[idx_to_switch, 1],
                                                df_exposure$pos_hg37[idx_to_switch],
                                                alt_b37[idx_to_switch],
                                                ref_b37[idx_to_switch], sep = ":")
    
    df_exposure$ID[idx_to_switch] <- paste(df_exposure[idx_to_switch, 1],
                                           df_exposure$pos_hg37[idx_to_switch],
                                           alt_b37[idx_to_switch],
                                           ref_b37[idx_to_switch],
                                           "imp",
                                           "v1",
                                           sep = ":")
    
  }
  
  
  common_snps_ld <- intersect(df_exposure$ID_hg37, ld_pos_id)
  
  #Now get indices:
  idx_to_output_ld <- which(ld_pos_id %in% common_snps_ld) #Should be OK now but check (note I should no longer be leaving out allele flips)
  
  #Now reduce the data frames to only include the variants in the LD
  idx_common_sumstat <- which(df_exposure$ID_hg37 %in% common_snps_ld)
  df_exposure <- df_exposure[idx_common_sumstat,]
  df_outcome_red <- df_outcome_red[idx_common_sumstat,]
  
  if(!isTRUE(all.equal(ld_pos_id[idx_to_output_ld], df_exposure$ID_hg37))){
    stop("LD variants still don't match exposure variants!")
  }
  
  #Python indices start at 0 so subtract one from each index: 
  idx_to_output_ld <- idx_to_output_ld - 1 #Should probably double check this
  ld_name_curr <- str_glue("/net/1000g/hmkang/data/UKBB_LD/chr{chr_curr}_{reg_start_b37}_{reg_end_b37}.npz")
  
  #Check to see if the .npz2 file exist
  if(!file.exists(ld_name_curr)){
    ld_name_curr <- str_glue("/net/1000g/hmkang/data/UKBB_LD/chr{chr_curr}_{reg_start_b37}_{reg_end_b37}.npz2")
    if(file.exists(ld_name_curr)){
      stop(str_glue("LD file {i} is in a .npz2 file")) 
    }else{
      stop(str_glue("LD file {i} does not match any .npz file"))
    }
  }
  
  ld_mat_red <- sparse_ld_subset(ld_name_curr, idx_to_output_ld)
  
  #Note that all of the sample sizes within the exposure and outcome studies 
  #respectively should be equal
  exposure_xtx[[i]] <- (exposure_n - 1)*ld_mat_red
  outcome_xtx[[i]] <- (outcome_n - 1)*ld_mat_red
  
  #Results given on standardized scale if var(y) unknown(?) - again taken from SuSiE code
  exposure_xty[[i]] <- sqrt(exposure_n - 1)*df_exposure$z_adj
  outcome_xty[[i]] <- sqrt(outcome_n - 1)*df_outcome_red$z_adj
  
  
  ################################################################################
  #Now get the summary statistics for the traditional methods and run all of them
  #Note that all of the following only works when i = 1 (i.e. no trans regions)
  
  ref_b37 <- unlist(strsplit(df_exposure$ID, split = ":", fixed = TRUE))[c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)]
  alt_b37 <- unlist(strsplit(df_exposure$ID, split = ":", fixed = TRUE))[c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE)]
  
  gwasResultsX <- data.frame(chr = df_exposure[,1], 
                             pos = df_exposure$pos_hg37, 
                             SNP = df_exposure$ID_hg37, 
                             pval = 2*pnorm(-abs(df_exposure$z_adj)),
                             z = df_exposure$z_adj,
                             eaf = df_exposure[,6],
                             beta = df_exposure[,8],
                             se = df_exposure[,9],
                             effect_allele = alt_b37,
                             other_allele = ref_b37) #Could add in other_allele to remove palindromic SNPs?
  
  gwasResultsY <- data.frame(chr = df_outcome_red$chr, 
                             pos = df_outcome_red$pos, 
                             SNP = df_outcome_red$snp, 
                             pval = 2*pnorm(-abs(df_outcome_red$z_adj)),
                             z = df_outcome_red$z_adj,
                             eaf = df_outcome_red$af_EUR,
                             beta = df_outcome_red$beta_EUR,
                             se = df_outcome_red$se_EUR,
                             effect_allele = df_outcome_red$alt,
                             other_allele = df_outcome_red$ref)
  
  pruned_vars <- ld_prune(gwasResultsX, ld_mat_red, r2_thresh = 0.01, p_thresh = 5e-8, p_col = "pval")
  
  #Need to make sure the betas are on the same scale - this puts them on per-allele scale
  #(effect per copy of the effect allele, in trait SD units; Zhu et al. 2016). Both the
  #exposure and outcome betas/SEs are overwritten below, and everything that follows
  #(IVW, median, Egger, RAPS, SMR, GSMR) uses gwasResultsX/gwasResultsY, so all of the
  #MR methods are on this same scale. finemappingMR uses only the (PVE-adjusted) Z-scores.
  #The Zhu et al. conversion expects the raw (unadjusted) Z-scores, so use those here rather
  #than the PVE-adjusted Z-scores in gwasResultsX$z/gwasResultsY$z (the PVE adjustment already
  #converts the Z-score to sqrt(n - 1) times the correlation). The signs of these have been
  #flipped above along with the alleles.
  z_x_orig <- as.numeric(df_exposure[, 10])
  z_y_orig <- as.numeric(df_outcome_red$beta_EUR)/as.numeric(df_outcome_red$se_EUR)
  
  af_x_orig <- gwasResultsX$eaf
  af_y_orig <- gwasResultsY$eaf
  
  ss_x_orig <- df_exposure[1, 7]
  ss_y_orig <- outcome_n
  
  b_hat_exposure <- z_x_orig/(sqrt(2*af_x_orig*(1-af_x_orig)*(ss_x_orig + z_x_orig^2)))
  se_exposure <- 1/(sqrt(2*af_x_orig*(1-af_x_orig)*(ss_x_orig + z_x_orig^2)))
  
  b_hat_outcome <- z_y_orig/(sqrt(2*af_y_orig*(1-af_y_orig)*(ss_y_orig + z_y_orig^2)))
  se_outcome <- 1/(sqrt(2*af_y_orig*(1-af_y_orig)*(ss_y_orig + z_y_orig^2)))
  
  gwasResultsX$beta <- b_hat_exposure
  gwasResultsX$se <- se_exposure
  
  gwasResultsY$beta <- b_hat_outcome
  gwasResultsY$se <- se_outcome
  
  #Instruments used by the traditional methods (stays empty if there are none)
  df_iv_trad <- data.frame()
  
  if(length(pruned_vars) > 0){
    gwasResultsX_MR <- gwasResultsX[pruned_vars, , drop = FALSE]
    gwasResultsY_MR <- gwasResultsY[pruned_vars, , drop = FALSE]
    
    df_exposure_final <- format_data(gwasResultsX_MR, type = "exposure")
    df_outcome_final <- format_data(gwasResultsY_MR, type = "outcome")
    
    #Note that action is left at the default of 2: palindromic SNPs are kept unless their
    #allele frequency is too close to 0.5 (0.42-0.58) to infer the strand, in which case
    #they are dropped (mr_keep = FALSE). Use action = 1 to ignore palindromic SNPs entirely.
    dat_mr <- harmonise_data(
      exposure_dat = df_exposure_final, 
      outcome_dat = df_outcome_final
    )
    
    #Store the instruments used by the traditional methods
    cols_to_keep <- c("SNP", "effect_allele.exposure", "other_allele.exposure",
                      "effect_allele.outcome", "other_allele.outcome", "beta.exposure",
                      "beta.outcome", "eaf.exposure", "eaf.outcome",
                      "remove", "palindromic", "ambiguous", "chr.outcome",
                      "pos.outcome", "pval.outcome", "z.outcome", "se.outcome",
                      "mr_keep.outcome", "chr.exposure",
                      "pos.exposure", "pval.exposure", "z.exposure", "se.exposure", 
                      "mr_keep.exposure", "SNP_index", "mr_keep", "samplesize.outcome")
    
    df_iv_trad <- dat_mr[,cols_to_keep]
    df_iv_trad$SNP <- toupper(df_iv_trad$SNP)
    
    #Add the build 38 position, matching on the build 37 ID
    df_iv_trad$POS_hg38 <- df_exposure$POS[pruned_vars][match(df_iv_trad$SNP, df_exposure$ID_hg37[pruned_vars])]
    
    if(sum(dat_mr$mr_keep) > 0){
      if(dim(dat_mr)[1] > 1){
        df_mr <- mr(dat_mr, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression"))
        df_raps <- mr_modified(dat_mr, method_list = c("mr_raps"), 
                               parameters = list(over.dispersion = TRUE, loss.function = "huber"))
        
        df_final <- rbind(df_mr, df_raps)
        
      }else{
        df_mr <- mr_singlesnp(dat_mr)
        df_mr$nsnp <- 1
        df_mr$method = "Wald ratio"
        names(df_mr)[names(df_mr) == "p"] <- "pval"
        df_mr <- subset(df_mr, select = c("id.exposure", "id.outcome", "outcome",
                                          "exposure", "method", "nsnp", "b", "se",
                                          "pval"))
        df_raps <- mr_modified(dat_mr, method_list = c("mr_raps"),
                               parameters = list(over.dispersion = TRUE, loss.function = "huber"))
        
        df_final <- rbind(df_mr[1,], df_raps)
      }
      
      df_final <- df_final[,5:9]
      
      #Perform SMR
      max_snp <- which.max(abs(gwasResultsX_MR$z)) #largest |z| = smallest p-value (avoids p-value underflow)
      test_stat <- (gwasResultsX_MR$z[max_snp]^2 * gwasResultsY_MR$z[max_snp]^2)/(gwasResultsX_MR$z[max_snp]^2 + gwasResultsY_MR$z[max_snp]^2)
      p_smr <- pchisq(test_stat, 1, lower.tail = FALSE)
      
      smr_est <- gwasResultsY_MR$beta[max_snp]/gwasResultsX_MR$beta[max_snp]
      smr_est_var <- ((gwasResultsY_MR$beta[max_snp]^2)/(gwasResultsX_MR$beta[max_snp]^2)) * (gwasResultsY_MR$se[max_snp]^2/gwasResultsY_MR$beta[max_snp]^2 + gwasResultsX_MR$se[max_snp]^2/gwasResultsX_MR$beta[max_snp]^2)
      
      df_final <- rbind(df_final, data.frame(method = "SMR",
                                             nsnp = 1, 
                                             b = smr_est,
                                             se = sqrt(smr_est_var),
                                             pval = p_smr))
      
      df_final$exposure <- exposure
      df_final$outcome <- argv$outcome
    }else{
      df_final <- data.frame(method = NA, 
                             nsnp = 0,
                             b = NA,
                             se = NA,
                             pval = NA,
                             exposure,
                             argv$outcome)
    }
    
  }else{
    df_final <- data.frame(method = NA, 
                           nsnp = 0,
                           b = NA,
                           se = NA,
                           pval = NA,
                           exposure,
                           argv$outcome)
    
  } #Note that Egger here may not work because I haven't oriented the betas all in the same direction
  
}

#################################################################################
#Now run GSMR
#First run SuSiE on the exposure
susie_exp_list <- list()

for(i in 1:length(exposure_xtx)){
  susie_exp <- susieR::susie_suff_stat(XtX = exposure_xtx[[i]], 
                                       Xty = exposure_xty[[i]], 
                                       yty = exposure_n - 1,
                                       n = exposure_n,
                                       estimate_residual_variance = FALSE)
  
  susie_exp_list[[i]] <- susie_exp
}

#First need to pick out the variants to use
#From each credible set, take highest PIP var
#Note that sets$cs is NULL when there are no credible sets, giving num_cs = 0
num_cs <- length(susie_exp_list[[1]]$sets$cs)

#Note also that the credible sets are not necessarily in order 
#Need to gsub out the L and get the index
idx_sets <- as.numeric(gsub("L", "", names(susie_exp_list[[1]]$sets$cs)))

#Keep track of which variants to include
idx_to_use <- c()
for(j in seq_len(num_cs)){
  set_curr <- idx_sets[j]
  idx_curr <- susie_exp_list[[1]]$sets$cs[[j]]
  pip_curr <- susie_exp_list[[1]]$alpha[set_curr, idx_curr]
  idx_to_include <- idx_curr[which.max(pip_curr)]
  idx_to_use <- c(idx_to_use, idx_to_include)
}

#Very occasionally we would select the same variant twice. Keep it only once if so:
idx_to_use <- unique(idx_to_use)

ldrho <- ld_mat_red[idx_to_use, idx_to_use, drop = FALSE]

df_exposure_gsmr <- gwasResultsX[idx_to_use,] 
df_outcome_gsmr <- gwasResultsY[idx_to_use,] 

#Store the instruments used by GSMR
df_iv_gsmr_exp <- df_exposure_gsmr
df_iv_gsmr_out <- df_outcome_gsmr
names(df_iv_gsmr_exp) <- paste0(names(df_iv_gsmr_exp), ".exposure")
names(df_iv_gsmr_out) <- paste0(names(df_iv_gsmr_out), ".outcome")

cols_to_keep_outcome <- c("pval.outcome", "z.outcome", "eaf.outcome", "beta.outcome",
                          "se.outcome")

df_iv_gsmr <- cbind(df_iv_gsmr_exp, df_iv_gsmr_out[, cols_to_keep_outcome, drop = FALSE])
df_iv_gsmr$POS_hg38 <- df_exposure$POS[idx_to_use]

#Name the columns of the LD matrix
colnames(ldrho) <- rownames(ldrho) <- df_exposure_gsmr$SNP


#If more than 1 SNP, run GSMR
if(length(idx_to_use) > 1){
  #Now set the parameters for GSMR
  bzx <- df_exposure_gsmr$beta
  bzx_se <- df_exposure_gsmr$se
  bzx_pval <- df_exposure_gsmr$pval
  
  bzy <- df_outcome_gsmr$beta
  bzy_se <- df_outcome_gsmr$se
  bzy_pval <- df_outcome_gsmr$pval
  
  n_ref <- 337000 ## This is the sample size of the reference panel
  
  gwas_thresh <- 1
  single_snp_heidi_thresh <- 1
  multi_snps_heidi_thresh <- 1
  nsnps_thresh <- 1
  heidi_outlier_flag <- F
  ld_r2_thresh <- 1
  ld_fdr_thresh <- 1.01
  gsmr2_beta <- 0
  
  snp_coeff_id <- df_exposure_gsmr$SNP
  
  gsmr_results <- tryCatch(expr = gsmr(bzx, bzx_se, bzx_pval, bzy, bzy_se, bzy_pval, ldrho, snp_coeff_id, n_ref, heidi_outlier_flag, gwas_thresh,
                                       single_snp_heidi_thresh, multi_snps_heidi_thresh, nsnps_thresh, ld_r2_thresh, ld_fdr_thresh, gsmr2_beta),
                           
                           error = function(cond){
                             res_gsmr <- list()
                             res_gsmr$bxy <- NA
                             res_gsmr$bxy_se <- NA
                             res_gsmr$bxy_pval <- NA
                             #Report the number of instruments that were passed to GSMR
                             #(num_snps is the length of used_index, so this must be a vector)
                             res_gsmr$used_index <- seq_len(nrow(ldrho))
                             
                             res_gsmr
                           })
  
  
  num_snps <- length(gsmr_results$used_index)
  
}else if(length(idx_to_use) == 1){
  #Run SMR instead if only 1 SNP, using the highest PIP variant from the credible set
  #(same SMR formulas as above, but on that variant rather than the lowest p-value one)
  gsmr_results <- list()
  
  bzx_smr <- df_exposure_gsmr$beta
  bzy_smr <- df_outcome_gsmr$beta
  zx_smr <- df_exposure_gsmr$z
  zy_smr <- df_outcome_gsmr$z
  
  test_stat_smr <- (zx_smr^2 * zy_smr^2)/(zx_smr^2 + zy_smr^2)
  
  gsmr_results$bxy <- bzy_smr/bzx_smr
  gsmr_results$bxy_se <- sqrt(((bzy_smr^2)/(bzx_smr^2)) * (df_outcome_gsmr$se^2/bzy_smr^2 + df_exposure_gsmr$se^2/bzx_smr^2))
  gsmr_results$bxy_pval <- pchisq(test_stat_smr, 1, lower.tail = FALSE)
  num_snps <- 1
}else{
  #There are no credible sets so return NA
  gsmr_results <- list()
  
  gsmr_results$bxy <- NA
  gsmr_results$bxy_se <- NA
  gsmr_results$bxy_pval <- NA
  num_snps <- 0
}

df_final <- rbind(df_final, c("GSMR_pack",
                              num_snps,
                              gsmr_results$bxy,
                              gsmr_results$bxy_se,
                              gsmr_results$bxy_pval,
                              exposure,
                              argv$outcome))

##################################################################################
#Run finemappingMR
Z_x <- gwasResultsX$z
Z_y <- gwasResultsY$z

#Before running finemappingMR, get the kriging lambda value
lambda_kriging <- estimate_s_rss(Z_x, ld_mat_red, n = exposure_n)

file_ldsc <- argv$ldsc_file
df_ldsc <- fread(file_ldsc, header = TRUE, data.table = FALSE)
rho_fmr <- as.numeric(df_ldsc$rho[1])

#May need to project to positive semi-definite eig <- eigen(R, symmetric = TRUE) - this doesn't seem to cause an issue

#Now run finemappingMR using the GSMR initialization instead 
gam_init <- ifelse(!is.na(gsmr_results$bxy), gsmr_results$bxy, 0)
gam2_init <- ifelse(!is.na(gsmr_results$bxy), gsmr_results$bxy_se^2 + gsmr_results$bxy^2, 0)

res_ourMeth_sampleOverlap <- tryCatch(expr = finemappingMR_sampleOverlap(Z_x = Z_x, Z_y = Z_y, R = ld_mat_red, rho = rho_fmr,
                                                                         n_x = exposure_n, n_y = outcome_n,
                                                                         L_x = 10, L_y = 10,
                                                                         scaled_prior_variance_x = 0.2,
                                                                         scaled_prior_variance_y = 0.2,
                                                                         estimate_prior_variance_x = TRUE,
                                                                         estimate_prior_variance_y = TRUE,
                                                                         residual_variance_x = NULL,
                                                                         residual_variance_y = NULL,
                                                                         estimate_residual_variance_x = FALSE,
                                                                         estimate_residual_variance_y = FALSE,
                                                                         tol = 1e-3,
                                                                         max_iter = 1000,
                                                                         calc_cs_x = TRUE,
                                                                         calc_cs_y = TRUE,
                                                                         verbose = TRUE,
                                                                         susie_init = susie_exp_list,
                                                                         susie_init_y = NULL,
                                                                         mu_gamma_init = gam_init,
                                                                         mu2_gamma_init = gam2_init,
                                                                         sigma2_gamma_prior = 10^6,
                                                                         num_samples = 1000,
                                                                         beta_gamma_alpha = FALSE,
                                                                         include_pleiotropy = TRUE),
                                      error = function(cond){
                                        to_return <- list()
                                        to_return$res <- data.frame(gamma = NA,
                                                                    gamma_var = NA, 
                                                                    gamma_total_var = NA,
                                                                    iter = NA) #Note that before gamma_total_var didn't exist here and caused issues so check the others
                                        to_return$elbo <- NA
                                        to_return$V_x <- matrix(rep(0, 10), nrow = 10, ncol = 1)
                                        to_return$V_y <- matrix(rep(0, 10), nrow = 10, ncol = 1)
                                        to_return$alpha_a <- to_return$alpha_b <- to_return$mu_a <- to_return$mu_b <- list(matrix(0, nrow = 10, ncol = length(Z_x)))
                                        to_return$cs_x <- to_return$cs_y <- list()
                                        
                                        return(to_return)
                                      })


#Now save the credible sets as .rds 
cs_x <- res_ourMeth_sampleOverlap$cs_x
cs_y <- res_ourMeth_sampleOverlap$cs_y

saveRDS(cs_x, file = argv$cs_x)
saveRDS(cs_y, file = argv$cs_y)

#Identify the highest PIP variant for b (the exposure effects) in each finemappingMR credible set
#(cs_x_idx has one element per region; there is only one region here)
idx_sets_fmr <- res_ourMeth_sampleOverlap$cs_x_idx[[1]]
idx_to_use_fmr <- c()
for(j in seq_along(idx_sets_fmr)){
  set_curr <- idx_sets_fmr[j]
  idx_curr <- res_ourMeth_sampleOverlap$cs_x[[1]][[j]]
  pip_curr <- res_ourMeth_sampleOverlap$alpha_b[[1]][set_curr, idx_curr]
  idx_to_use_fmr <- c(idx_to_use_fmr, idx_curr[which.max(pip_curr)])
}

#Very occasionally we would select the same variant twice. Keep it only once if so:
idx_to_use_fmr <- unique(idx_to_use_fmr)

df_iv_fmr_exp <- gwasResultsX[idx_to_use_fmr,, drop = FALSE]
df_iv_fmr_out <- gwasResultsY[idx_to_use_fmr,, drop = FALSE]
names(df_iv_fmr_exp) <- paste0(names(df_iv_fmr_exp), ".exposure")
names(df_iv_fmr_out) <- paste0(names(df_iv_fmr_out), ".outcome")

df_iv_fmr <- cbind(df_iv_fmr_exp, df_iv_fmr_out[, cols_to_keep_outcome, drop = FALSE])
df_iv_fmr$POS_hg38 <- df_exposure$POS[idx_to_use_fmr]

#Make output for our method
#Note that cs_x[[1]] is NA (not an empty list) when there are no credible sets
if(length(cs_x) > 0 && is.list(cs_x[[1]])){
  num_cs_fmr <- length(cs_x[[1]])
}else{
  num_cs_fmr <- 0
}

res_ourMeth_sampleOverlap$res <- cbind(res_ourMeth_sampleOverlap$res, data.frame(num_cs = num_cs_fmr, elbo_monotonic = !is.unsorted(res_ourMeth_sampleOverlap$elbo), kriging_lambda = lambda_kriging, exposure = exposure))
out_file <- sub(".gz", "", argv$output_finemappingMR)
fwrite(res_ourMeth_sampleOverlap$res, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
system(sprintf("bgzip -f %s", out_file))

#Now output the traditional methods
out_file <- sub(".gz", "", argv$output_tradMR, fixed = T)
fwrite(df_final, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
system(sprintf("bgzip -f %s", out_file))

#Now output the instruments
out_file <- sub(".gz", "", argv$output_IVs_tradMR, fixed = T)
fwrite(df_iv_trad, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
system(sprintf("bgzip -f %s", out_file))

out_file <- sub(".gz", "", argv$output_IVs_gsmr, fixed = T)
fwrite(df_iv_gsmr, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
system(sprintf("bgzip -f %s", out_file))

out_file <- sub(".gz", "", argv$output_IVs_fmr, fixed = T)
fwrite(df_iv_fmr, file = out_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
system(sprintf("bgzip -f %s", out_file))
