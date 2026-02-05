# ==============================================================================
# DNA Methylation Deconvolution Tool using Non-Negative Least Squares (NNLS)
#
# This script performs cell-type deconvolution of DNA methylation data from a 
# mixture sample using a reference atlas of cell-type-specific methylation profiles.
# It supports single or multiple samples and outputs estimated proportions,
# residuals, and optionally tumor-derived cfDNA concentration.
#
# Dependencies:
#   nnls      - for non-negative least squares fitting
#   dplyr     - for data manipulation
#   argparse  - for command-line argument parsing
# ==============================================================================

suppressPackageStartupMessages(library(nnls))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(argparse))

# Validate input CSV: existence, extension, header, and content
validate_csv_file <- function(csv_path) {
  err_msg <- FALSE
  if (!file.exists(csv_path)) {
    err_msg <- paste0("no such file : ", csv_path)
  } else if (!grepl("\\.csv$|\\.csv\\.gz$", csv_path)) {
    err_msg <- paste0("file must end with '.csv[.gz]': ", csv_path)
  } else {
    input_head <- read.csv(csv_path, nrows = 4, check.names = F)

    if (ncol(input_head) < 2) {
      err_msg <- "file must contain at least 2 columns (accessions and a values)."
    } else if (!grepl("^cg", input_head[1, 1])) {
      err_msg <- "invalid Illumina ID column"
    } else if (grepl("^[0-9]", names(input_head)[2])) {
      err_msg <- "input files should have headers"
    }
  }

  if (!(err_msg == FALSE)) {
    err_msg <- paste0(basename(csv_path), " : ", err_msg)
    stop(err_msg, call. = FALSE)
  }
}

# Load and clean reference atlas
load_atlas <- function(atlas_path) {
  validate_csv_file(atlas_path)

  df <- read.csv(atlas_path, encoding = "UTF-8", check.names = F)
  names(df)[1] <- "CpGs"
  unique_CpGs <- unique(df$CpGs)
  df <- df[match(unique_CpGs, df$CpGs), ]
  df <- df[order(unique_CpGs), ]
  df[, -1] <- suppressWarnings(sapply(df[, -1], as.numeric))
  return(df)
}

# Load samples, match with atlas CpGs
load_samples <- function(atlas, samp_path) {
  validate_csv_file(samp_path)

  df <- read.csv(samp_path, encoding = "UTF-8", check.names = F)
  names(df)[1] <- "CpGs"
  unique_CpGs <- unique(df$CpGs)
  if (length(unique_CpGs) < length(df$CpGs)) {
    df <- df[match(unique_CpGs, df$CpGs), ]
  }
  df <- df %>% filter(df$CpGs %in% atlas$CpGs)
  df[, -1] <- suppressWarnings(sapply(df[, -1], as.numeric))
  return(df)
}

# Deconvolve one sample using nnls
deconv_single_samp <- function(samp, atlas) {
  name <- names(samp)[2]
  data <- merge(samp, atlas, by = "CpGs")
  data <- na.omit(data)

  if (nrow(data) == 0) {
    warning(paste0("skipping an empty sample : ", name, "\n"), immediate. = TRUE)
    return(NA)
  }
  cat(paste(name, ": ", nrow(data), "sites\n"), file = stderr())

  data <- data[, -1]
  samp <- as.vector(data[, 1])
  red_atlas <- as.matrix(data[, 2:ncol(data)])
  result <- nnls(red_atlas, samp)

  mixture <- result$x / sum(result$x)
  residual <- sqrt(result$deviance)
  result_list <- list(mixture = mixture, residual = residual)
  return(result_list)
}

# Process all samples
deconv_multiple_samp <- function(atlas_path, samp_path, out_path, resid ,concentration) {
  raw_atlas <- load_atlas(atlas_path)
  samples <- load_samples(raw_atlas, samp_path)

  smp_names <- names(samples)[-1]
  dec_res <- list()
  dec_resid <- list()
  dec_res[["Tissue"]] <- colnames(raw_atlas)[-1]
  for (smp_name in smp_names) {
    params <- list(samples[, c("CpGs", smp_name)], raw_atlas)
    temp_dec_res <- deconv_single_samp(params[[1]], params[[2]])
    dec_res[[smp_name]] <- temp_dec_res[[1]]
    dec_resid[[smp_name]] <- temp_dec_res[[2]]
  }
  dec_res <- as.data.frame(dec_res)
  dec_resid <- as.data.frame(dec_resid)
  dec_res[, -1] <- round(dec_res[, -1], 3)
  dec_resid <- round(dec_resid, 3)

  # Save proportions
  write.table(dec_res, out_path, col.names = T, row.names = F, sep = ",", quote = F)

  # Save residuals
  if (resid) {
    out_path_resid <- gsub("deconvolution\\.csv$", "residuals.csv", out_path)
    write.table(dec_resid, out_path_resid, col.names = T, row.names = F, sep = ",", quote = F)
  }

  # Save HMS = concentration * HCC proportion
  if (concentration != -1) {
    out_path_HMS <- gsub("deconvolution\\.csv$", "HMS.csv", out_path)
    HMS <- data.frame(sample = smp_names, HMS = concentration*dec_res[which(dec_res[,1]=="HCC"),2])
    write.table(HMS, out_path_HMS, col.names = T, row.names = F, sep = ",", quote = F)
  }

  return(dec_res)
}

# CLI interface
main <- function() {
  parser <- ArgumentParser(formatter_class = "argparse.RawTextHelpFormatter")
  parser$add_argument("-i", "--input", action = "store", help = "Single sample's methylome for deconvolution.")
  parser$add_argument("-o", "--output", action = "store", help = "Single sample's deconvolution result.")
  parser$add_argument("-a", "--atlas", action = "store", help = "Reference atlas.")
  parser$add_argument("-r", "--residuals", action = "store_true", help = "Output residuals to a separate file.", default = FALSE)
  parser$add_argument("-c", "--concentration", action = "store", type = "numeric" , help = "cfDNA concentration value.", default = -1)

  args <- parser$parse_args()

  deconv_multiple_samp(
    atlas_path = args$atlas,
    samp_path = args$input,
    out_path = args$output,
    resid = args$residuals,
    concentration = args$concentration
  )
}

if (exists("main", inherits = FALSE)) main()
