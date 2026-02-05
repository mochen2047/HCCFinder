# ==============================================================================
# Pie Chart Generator for Methylation Deconvolution Results
#
# This script reads a deconvolution result CSV (tissue proportions) and generates
# a pie chart using ggplot2. The plot is saved as an image.
#
# Dependencies:
#   argparse - for parsing command-line arguments
#   ggplot2 - for creating circular barplot (pie chart)
# ==============================================================================

suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(ggplot2))

# Parse command-line arguments
parser <- ArgumentParser(formatter_class = "argparse.RawTextHelpFormatter")

parser$add_argument("-i", "--input", action = "store", help = "Single sample’s deonvolution result.")
parser$add_argument("-o", "--output", action = "store", help = "Single sample's pie plot.")

args <- parser$parse_args()

# Define custom color palette
# Use up to N colors based on number of tissues in the result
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

# Load deconvolution data
# Assume first column is tissue name, second is proportion
data <- read.csv(args$input, encoding = "UTF-8", check.names = F)

# Prepare data for plotting
sample_name <- colnames(data)[2]
colnames(data) <- c("Tissue", "Contribution")
data$Tissue <- factor(data$Tissue, levels = data$Tissue)

# Generate percentage labels
lbls <- paste0("(", round(data[, 2] * 100 / sum(data[, 2]), 2), "%)")
mylabels <- paste0(data[, 1], " ", lbls)

p <- ggplot(data, aes(x = "", y = Contribution, fill = Tissue)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_bw() +
  theme(axis.ticks = element_blank()) +
  theme(axis.text.x = element_blank()) +
  labs(x = "", y = "", title = paste0("Tissue contribution of ", sample_name)) +
  theme(plot.title = element_text(hjust = 0.5, size = 15)) +
  theme(legend.title = element_blank(), legend.position = "right") +
  scale_fill_manual(values = my_colour[1:nrow(data)], breaks = data$Tissue, labels = mylabels) +
  theme(panel.grid = element_blank()) +
  theme(panel.border = element_blank())

ggsave(args$output, width = 8, height = 4, plot = p)
