# ==============================================================================
# Methylation Profile Builder for 450K Array
#
# This script constructs a sample-specific methylation profile (methylome) from 
# a BEDGraph file (e.g., WGBS or targeted bisulfite sequencing), aligning CpG 
# sites to the Illumina 450K manifest. Missing CpGs are added with NA values.
#
# Output is a CSV table suitable for downstream deconvolution tools.
#
# Dependencies:
#   data.table - fast file reading/writing
#   argparse   - command-line argument parsing
#   R.utils    - supports .gz file reading via fread
# ==============================================================================

suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(R.utils))

# Parse command-line arguments
parser <- ArgumentParser(formatter_class = "argparse.RawTextHelpFormatter")

parser$add_argument("-i", "--input", action = "store", help = "Input file for create the methylome.")
parser$add_argument("-o", "--output", action = "store", help = "Output file : single sample's methylome for deconvolution.")
parser$add_argument("-c", "--cgs", action = "store", help = "CpGs Infinium HumanMethylation450k manifests")

args <- parser$parse_args()

# Load reference CpG list from 450K manifest
list_of_cpgs <- read.csv(args$cgs, header = F, sep = "\t")[, 4]
if (!grepl("cg", list_of_cpgs[1])) {
  list_of_cpgs <- sub("^", "cg", list_of_cpgs)
}

# Extract relevant columns and standardize CpG names
cur_sample <- data.frame(fread(args$input, colClasses = c("V4" = "character"))[, c(4, 5, 6, 7, 8)])
colnames(cur_sample) <- c("CpGs", "chr", "start", "end", sub(".bedgraph.gz", "", basename(args$input)))

# Fix CpG naming if needed
if (!grepl("cg", cur_sample$CpGs[1])) {
  cur_sample$CpGs <- sub("^", "cg", cur_sample$CpGs)
}

# Compute average methylation per CpG site (handle duplicates)
# Keep only CpG and methylation columns
samp_methylonme <- aggregate(
  . ~ CpGs,
  data = cur_sample[, -c(2, 3, 4)],
  FUN = mean,
  na.rm = TRUE,
  na.action = na.pass
)
# Add missing CpGs from 450K manifest (set to NA)
all_cpgs_not_in_methylonme <- data.frame(CpGs = setdiff(list_of_cpgs, samp_methylonme$CpGs))
samp_methylonme <- merge(samp_methylonme, data.frame(all_cpgs_not_in_methylonme), by = "CpGs", all = T)

fwrite(samp_methylonme, args$output)
message(paste0("File name: ", args$output, " was created"))
