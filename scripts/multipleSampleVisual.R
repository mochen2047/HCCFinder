# ==============================================================================
# Stacked Bar Plot Generator for Multi-Sample Deconvolution Results
#
# This script reads a deconvolution result file containing multiple samples
# and generates a stacked bar plot showing tissue contribution across all samples.
# Zero-contribution bars are filtered out for clarity.
#
# Dependencies:
#   argparse - command-line argument parsing
#   ggplot2  - plotting
#   tidyr    - data reshaping (wide to long format)
#   dplyr    - data manipulation (filtering, selection)
# ==============================================================================

suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(tidyr))
suppressPackageStartupMessages(library(dplyr))

# Parse command-line arguments
parser <- ArgumentParser(formatter_class = "argparse.RawTextHelpFormatter")

parser$add_argument("-i", "--input", action = "store", help = "All sample’s deonvolution result.")
parser$add_argument("-o", "--output", action = "store", help = "All sample's bar plot.")

args <- parser$parse_args()

# Define custom color palette
my_colour <- c(
  "#7FC97F", "#BEAED4", "#FDC086", "#386CB0", "#F0027F", "#BF5B17",
  "#666666", "#1B9E77", "#7570B3", "#66A61E", "#E6AB02", "#A6761D",
  "#A6CEE3", "#B2DF8A", "#FB9A99", "#E31A1C", "#FF7F00", "#6A3D9A",
  "#8DA0CB", "#4DAF4A", "#FC8D62", "#c6c386", "#999999", "#66C2A5",
  "#984EA3", "#A6D854", "#FFD92F", "#BEBADA", "#FB8072", "#80B1D3",
  "#FDB462", "#BC80BD", "#B3B3B3", "#33A02C", "#B3DE69", "#4038b0",
  "#ee7576", "#e94749", "#E78AC3", "#ff0000", "#A65628", "#d80172",
  "#F781BF", "#D95F02", "#E7298A", "#1F78B4", "#FDBF6F", "#CAB2D6",
  "#B15928", "#FBB4AE", "#B3CDE3", "#0173b2", "#de8f05", "#029e73",
  "#d55e00", "#cc78bc", "#ca9161", "#fbafe4", "#949494", "#ece133",
  "#56b4e9", "#00AFBB", "#E7B800", "#FC4E07", "#FFDB6D", "#C4961A",
  "#F4EDCA", "#D16103", "#C3D7A4", "#52854C", "#4E84C4", "#293352"
)

# Load and prepare deconvolution data
data <- read.csv(args$input, encoding = "UTF-8", check.names = F)
colnames(data)[1] <- "Tissue"
data$Tissue <- factor(data$Tissue, levels = data$Tissue)

# Reshape data from wide to long format
data_long <- tidyr::pivot_longer(
  data,
  cols = -Tissue,
  names_to = "Sample",
  values_to = "Value"
)
# Filter out zero contributions for cleaner visualization
data_long_nonzero <- data_long[data_long$Value > 0, ]

font_size <- 10

# Create stacked bar plot
p <- ggplot(data_long_nonzero, aes(x = Sample, y = Value, fill = Tissue)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(x = "", y = "Tissue contribution", title = "") +
  theme_minimal() +
  theme_classic() +
  theme(
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = font_size, angle = 90, hjust = 1, vjust = 0.5),
    axis.title.y = element_text(size = font_size + 3),
    axis.text = element_text(size = font_size),
    legend.text = element_text(size = font_size),
  ) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = my_colour[1:nrow(data)], breaks = data$Tissue, labels = data$Tissue, name = NULL) +
  theme(panel.grid = element_blank()) +
  theme(panel.border = element_blank())

ggsave(args$output, width = 4 + 0.2 * (ncol(data) - 1), height = 6, plot = p)
