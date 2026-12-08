#!/usr/bin/env Rscript
# Adapted from the analysis script for the bulk lineage-marker panel.
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript identity_panel.R ESTIMATES.tsv OUTPUT.pdf")
if (file.exists(args[[2]])) stop("Output already exists")

fig1_panel <- list(
  "Pluripotency" = c("POU5F1", "NANOG", "SOX2", "LIN28A"),
  "Pan-endothelial" = c("PECAM1", "CDH5", "CLDN5", "VWF", "KDR", "ERG"),
  "Venous-associated" = c("NR2F2", "EPHB4", "NRP2", "ACKR1"),
  "Arterial-associated" = c("EFNB2", "DLL4", "HEY1", "HEY2", "SOX17", "GJA5"),
  "Microvascular-associated" = c("CA4", "RGCC", "EMCN", "PLVAP")
)
fig1_genes <- unlist(fig1_panel, use.names = FALSE)
fig1_df <- read.delim(args[[1]], check.names = FALSE)
stopifnot(all(c("symbol", "stage", "genotype", "log2FC_shrunk") %in% names(fig1_df)))
fig1_df <- subset(fig1_df, symbol %in% fig1_genes &
                    stage %in% c("D5", "D10", "D21") &
                    genotype %in% c("WT", "PIK"))

fig1_df$stage <- as.character(fig1_df$stage)
fig1_df$stage <- factor(fig1_df$stage, levels = c("D21", "D10", "D5"))
fig1_df$genotype <- factor(fig1_df$genotype, levels = c("WT", "PIK"))
fig1_df$symbol <- factor(fig1_df$symbol, levels = fig1_genes)
fig1_module <- rep(names(fig1_panel), lengths(fig1_panel))
fig1_df$module <- factor(fig1_module[as.integer(fig1_df$symbol)],
                         levels = names(fig1_panel))

fig1_counts <- with(fig1_df, table(symbol, stage, genotype))
if (any(fig1_counts != 1L)) {
  print(subset(as.data.frame(fig1_counts), Freq != 1L))
  stop("Expected one row per gene, stage, and genotype. Check entries printed above.")
}

# Use a single, symmetric scale that contains every finite value in the panel.
fig1_values <- fig1_df$log2FC_shrunk
fig1_finite <- fig1_values[is.finite(fig1_values)]
stopifnot(length(fig1_finite) > 0L)
fig1_colour_limit <- max(1, ceiling(max(abs(fig1_finite))))
fig1_limits <- c(-fig1_colour_limit, fig1_colour_limit)
fig1_breaks <- pretty(fig1_limits, n = 6)
fig1_breaks <- fig1_breaks[fig1_breaks > fig1_limits[1] & fig1_breaks < fig1_limits[2]]
fig1_breaks <- sort(unique(c(fig1_limits, fig1_breaks, 0)))
fig1_colours <- c("#183C68", "#548CC0", "#AFD1E5", "#FFFFFF",
                  "#F7BE8D", "#DB7051", "#811F3D")

p_fig1_bulk <- ggplot(fig1_df, aes(symbol, stage, fill = log2FC_shrunk)) +
  geom_tile(colour = "white", linewidth = 0.19) +
  facet_grid(genotype ~ module, switch = "y", scales = "free_x", space = "free_x") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(colours = fig1_colours,
                       limits = fig1_limits, breaks = fig1_breaks, na.value = "grey85",
                       name = expression("Shrunken " * log[2] * "FC vs hESC")) +
  guides(fill = guide_colourbar(barwidth = grid::unit(36, "mm"),
                                barheight = grid::unit(2, "mm"))) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        strip.placement = "outside",
        strip.text.x = element_text(size = 8, lineheight = 0.92, colour = "black"),
        strip.text.y.left = element_text(angle = 0, face = "bold", size = 9),
        axis.text.y = element_text(size = 7.4, colour = "black"),
        axis.text.x = element_text(angle = 0, hjust = 0.5, size = 6.9, face = "italic",
                                   colour = "black", margin = margin(t = 2)),
        panel.spacing.x = grid::unit(1.5, "mm"),
        panel.spacing.y = grid::unit(2.5, "mm"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_text(size = 7.3), legend.text = element_text(size = 6.8),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(3, 4, 3, 3))
ggsave(args[[2]], plot = p_fig1_bulk, width = 245, height = 60, units = "mm", device = "pdf")
