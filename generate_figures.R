# =============================================================================
# Figures 1 to 3 — PBC Molecular Mimicry Analysis
# Generates:
#   - Figure 1: BLASTp local alignment scatter plot
#   - Figure 2: Clustal Omega global sequence identity heatmap
#   - Figure 3: BepiPred-2.0 linear B-cell epitope score plots
# =============================================================================

# ---- 1. Install and load required packages ----------------------------------
required_packages <- c("readxl", "ggplot2", "dplyr", "reshape2", "readr", "patchwork")
new_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

library(readxl)
library(ggplot2)
library(dplyr)
library(reshape2)
library(readr)
library(patchwork)

# Set working directory to the folder containing the input data files
# setwd("path/to/your/data_folder")

# =============================================================================
# FIGURE 1: BLASTp local alignment scatter plot
# Input: PBC_Blast_Analysis.xlsx
# =============================================================================
blast_raw <- read_excel("PBC_Blast_Analysis.xlsx", sheet = 1)

# Note: "% Identity" and "Coverage" are stored as proportions (0-1) in the Excel file
blast_clean <- blast_raw %>%
  filter(!is.na(`% Identity`) & !is.na(`E-value`) & !is.na(Coverage)) %>%
  mutate(
    `% Identity` = as.numeric(`% Identity`) * 100,
    Coverage_pct = as.numeric(Coverage) * 100,
    Evalue       = as.numeric(`E-value`),
    neg_log10_E  = -log10(Evalue),
    Autoantigen_short = case_when(
      grepl("P10515", `Human Autoantigen`) ~ "PDC-E2 (P10515)",
      grepl("P11182", `Human Autoantigen`) ~ "BCOADC-E2 (P11182)",
      grepl("P36957", `Human Autoantigen`) ~ "OGDC-E2 (P36957)",
      TRUE ~ `Human Autoantigen`
    ),
    Autoantigen_short = factor(
      Autoantigen_short,
      levels = c("PDC-E2 (P10515)", "BCOADC-E2 (P11182)", "OGDC-E2 (P36957)")
    )
  )

fig1 <- ggplot(blast_clean, aes(x = `% Identity`, y = neg_log10_E)) +
  geom_point(aes(size = Coverage_pct, color = Coverage_pct), alpha = 0.85) +
  scale_color_gradient(low = "#6BAED6", high = "#08306B", name = "Coverage (%)",
                       limits = c(40, 90), breaks = seq(40, 90, 10)) +
  scale_size_continuous(range = c(2, 8), name = "Coverage (%)",
                        limits = c(40, 90), breaks = seq(40, 90, 10)) +
  guides(color = guide_legend(), size = guide_legend()) +
  facet_wrap(~ Autoantigen_short, nrow = 1) +
  labs(
    title = "Sequence similarity between human autoantigens and bacterial homologs",
    x = "% Sequence Identity",
    y = expression(-log[10] * "(E-value)")
  ) +
  theme_bw(base_size = 16) +
  theme(
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave("Figure1_BLASTp_Scatterplot.tiff", plot = fig1,
       width = 15, height = 10, units = "in", dpi = 700, bg = "white")

# =============================================================================
# FIGURE 2: Clustal Omega global sequence identity heatmap
# Input: clustal_omega_identity.csv
# =============================================================================
clustal <- read_csv("clustal_omega_identity.csv", show_col_types = FALSE)

order_ref <- clustal %>%
  filter(grepl("PDC-E2", Human_Autoantigen)) %>%
  arrange(desc(Percent_Identity)) %>%
  pull(Bacterial_Homolog)

remaining <- setdiff(unique(clustal$Bacterial_Homolog), order_ref)
homolog_order <- c(order_ref, remaining)
clustal$Bacterial_Homolog <- factor(clustal$Bacterial_Homolog, levels = rev(homolog_order))

antigen_order <- c(
  "Pyruvate Dehydrogenase Complex E2 Subunit (PDC-E2) (P10515)",
  "Branched-Chain 2-Oxo-Acid Dehydrogenase Complex E2 Subunit (BCOADC-E2) (P11182)",
  "2-Oxoglutarate Dehydrogenase Complex E2 Subunit (OGDC-E2) (P36957)"
)
clustal$Human_Autoantigen <- factor(clustal$Human_Autoantigen, levels = antigen_order)

fig2 <- ggplot(clustal, aes(x = Human_Autoantigen, y = Bacterial_Homolog, fill = Percent_Identity)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient(low = "#FDE1DD", high = "#7A0177", name = "% Identity") +
  labs(
    title = "Multiple Sequence Alignment",
    x = "Human Autoantigen",
    y = "Bacterial Homolog"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1, face = "italic", size = 10),
    axis.text.y = element_text(face = "italic", size = 12),
    panel.grid = element_blank()
  )

ggsave("Figure2_ClustalOmega_Heatmap.tiff", plot = fig2,
       width = 14, height = 10, units = "in", dpi = 700, bg = "white")

# =============================================================================
# FIGURE 3: BepiPred-2.0 linear B-cell epitope score plots
# Inputs: P10515_bepipred_scores.csv, P11182_bepipred_scores.csv, P36957_bepipred_scores.csv
# =============================================================================
build_panel <- function(csv_path, title, letter) {
  df <- read_csv(csv_path, show_col_types = FALSE)

  interp <- approx(df$Position, df$Score, n = length(df$Position) * 4)
  dense <- data.frame(Position = interp$x, Score = interp$y)

  avg  <- round(mean(df$Score), 3)
  minv <- round(min(df$Score), 3)
  maxv <- round(max(df$Score), 3)

  ggplot(dense, aes(x = Position, y = Score)) +
    geom_ribbon(aes(ymin = 0.5, ymax = pmax(Score, 0.5), fill = "Epitope (>=0.5)"),
                data = subset(dense, Score >= 0.5)) +
    geom_ribbon(aes(ymin = pmin(Score, 0.5), ymax = 0.5, fill = "Non-epitope (<0.5)"),
                data = subset(dense, Score < 0.5)) +
    geom_line(color = "#2166AC", linewidth = 0.35) +
    geom_hline(yintercept = 0.5, color = "grey40", linewidth = 0.4) +
    scale_fill_manual(
      values = c("Epitope (>=0.5)" = "#FFFF00", "Non-epitope (<0.5)" = "#32CD32"),
      guide = "none"
    ) +
    labs(
      title = paste0(letter, ". ", title),
      subtitle = paste0("Average: ", avg, "   Minimum: ", minv, "   Maximum: ", maxv),
      x = "Position",
      y = "Score"
    ) +
    coord_cartesian(ylim = c(min(df$Score) - 0.02, max(df$Score) + 0.02)) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 9, color = "grey30")
    )
}

panel_A <- build_panel("P10515_bepipred_scores.csv",
                       "Pyruvate Dehydrogenase Complex E2 Subunit (PDC-E2) (P10515)", "A")
panel_B <- build_panel("P11182_bepipred_scores.csv",
                       "Branched-Chain 2-Oxo-Acid Dehydrogenase Complex E2 Subunit (BCOADC-E2) (P11182)", "B")
panel_C <- build_panel("P36957_bepipred_scores.csv",
                       "2-Oxoglutarate Dehydrogenase Complex E2 Subunit (OGDC-E2) (P36957)", "C")

fig3 <- panel_A / panel_B / panel_C

ggsave("Figure3_BepiPred_Epitope_Scores.tiff", plot = fig3,
       width = 8, height = 11, units = "in", dpi = 700, bg = "white")
