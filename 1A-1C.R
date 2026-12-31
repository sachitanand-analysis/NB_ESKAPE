# =====================================================================
# COMPLETE STANDALONE ESKAPE ANALYSIS
# FIGURES 1A, 1B AND 1C
#
# Starting phyloseq object: ps_new.src
#
# Control  = 44
# Diseased = 39
# Total    = 83
#
# Figure 1A: Firth logistic regression
# Figure 1B: Genus-specific relative abundance
# Figure 1C: Cumulative relative abundance
#
# Both bubble corrections embedded.
# All participants retained.
# No external file selection required.
# No automatic saving or exporting.
# =====================================================================


# =====================================================================
# 1. LOAD REQUIRED PACKAGES
# =====================================================================

library(phyloseq)
library(dplyr)
library(ggplot2)
library(logistf)

set.seed(123)


# =====================================================================
# 2. VALIDATE STARTING PHYLOSEQ OBJECT
# =====================================================================

stopifnot(
  exists("ps_new.src"),
  inherits(ps_new.src, "phyloseq"),
  nsamples(ps_new.src) == 83
)

print(ps_new.src)


# =====================================================================
# 3. DEFINE ANALYSIS SETTINGS
# =====================================================================

eskape_genera <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

group_levels <- c("Control", "Diseased")

# Figure 1B colours

group_colors <- c(
  Control = "#619CFF",
  Diseased = "#F8766D"
)

# Figure 1C colours

ECB_colors <- c(
  Control = "#00A4A9",
  Diseased = "#FE786F"
)

# Figure 1A colour

forest_colour <- "#A66B36"

# Pseudocount for Figure 1B visualization only

pseudocount <- 1e-6

# TRUE reproduces historical rounded-FDR significance stars.
# FALSE uses full-precision FDR values.

reproduce_reference_stars <- TRUE


# =====================================================================
# 4. EXTRACT ORIGINAL ASV ABUNDANCE MATRIX
# =====================================================================

otu <- as(
  otu_table(ps_new.src),
  "matrix"
)

if (taxa_are_rows(ps_new.src)) {
  otu <- t(otu)
}

stopifnot(
  nrow(otu) == 83,
  all(is.finite(otu)),
  all(otu >= 0),
  all(otu == round(otu)),
  !anyDuplicated(rownames(otu)),
  !anyDuplicated(colnames(otu))
)

print(dim(otu))


# =====================================================================
# 5. EXTRACT AND VALIDATE METADATA
# =====================================================================

metadata <- as.data.frame(
  as(
    sample_data(ps_new.src),
    "data.frame"
  )
)

stopifnot(
  "Group" %in% colnames(metadata),
  setequal(
    rownames(otu),
    rownames(metadata)
  )
)

metadata <- metadata[
  rownames(otu),
  ,
  drop = FALSE
]

metadata$Group <- trimws(
  as.character(metadata$Group)
)

metadata$Group[
  metadata$Group == "Controls"
] <- "Control"

metadata$Group <- factor(
  metadata$Group,
  levels = group_levels
)

stopifnot(
  !anyNA(metadata$Group),
  identical(
    as.integer(table(metadata$Group)),
    c(44L, 39L)
  ),
  identical(
    rownames(otu),
    rownames(metadata)
  ),
  "D42" %in% rownames(otu)
)

cat("\nParticipant distribution:\n")

print(table(metadata$Group))


# =====================================================================
# 6. EXTRACT AND ALIGN TAXONOMY
# =====================================================================

taxonomy <- as.data.frame(
  as(
    tax_table(ps_new.src),
    "matrix"
  ),
  stringsAsFactors = FALSE
)

stopifnot(
  "Genus" %in% colnames(taxonomy),
  setequal(
    colnames(otu),
    rownames(taxonomy)
  )
)

taxonomy <- taxonomy[
  colnames(otu),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(otu),
    rownames(taxonomy)
  )
)

taxonomy$Genus <- sub(
  "^g__",
  "",
  trimws(as.character(taxonomy$Genus))
)

known_genus <-
  !is.na(taxonomy$Genus) &
  nzchar(taxonomy$Genus)

keep_eskape <-
  known_genus &
  taxonomy$Genus %in% eskape_genera

stopifnot(any(keep_eskape))


# =====================================================================
# 7. CALCULATE RELATIVE ABUNDANCE DENOMINATORS
#
# Figure 1B:
# Total reads assigned to a genus.
#
# Figure 1C:
# Total microbiome reads in ps_new.src.
# =====================================================================

sample_totals <- rowSums(otu)

genus_assigned_totals <- rowSums(
  otu[
    ,
    known_genus,
    drop = FALSE
  ]
)

stopifnot(
  all(sample_totals > 0),
  all(genus_assigned_totals > 0),
  all(genus_assigned_totals <= sample_totals)
)


# =====================================================================
# 8. EXTRACT ESKAPE-ASSOCIATED ASVs
# =====================================================================

otu_eskape <- otu[
  ,
  keep_eskape,
  drop = FALSE
]

eskape_taxonomy <- taxonomy[
  keep_eskape,
  ,
  drop = FALSE
]

print(dim(otu_eskape))

print(table(eskape_taxonomy$Genus))


# =====================================================================
# 9. AGGREGATE ASV ABUNDANCES TO GENUS LEVEL
# =====================================================================

aggregated <- t(
  rowsum(
    t(otu_eskape),
    group = eskape_taxonomy$Genus,
    reorder = FALSE
  )
)

genus_counts <- matrix(
  0,
  nrow = nrow(otu),
  ncol = length(eskape_genera),
  dimnames = list(
    rownames(otu),
    eskape_genera
  )
)

genus_counts[
  ,
  colnames(aggregated)
] <- aggregated

stopifnot(
  identical(
    dim(genus_counts),
    c(83L, 7L)
  ),
  all(
    rowSums(genus_counts) ==
      rowSums(otu_eskape)
  )
)

cat("\nFinal ESKAPE genus abundance matrix:\n")
print(dim(genus_counts))

cat("\nTotal ESKAPE reads:\n")
print(sum(genus_counts))

cat("\nZero ESKAPE participants:\n")
print(sum(rowSums(genus_counts) == 0))

cat("\nZero ESKAPE participant IDs:\n")
print(
  rownames(genus_counts)[
    rowSums(genus_counts) == 0
  ]
)


# =====================================================================
# 10. CONSTRUCT COMMON PARTICIPANT-GENUS DATASET
#
# 83 participants x 7 genera = 581 observations.
# =====================================================================

abundance_long <- expand.grid(
  SampleID = rownames(genus_counts),
  Genus = eskape_genera,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

i <- match(
  abundance_long$SampleID,
  rownames(genus_counts)
)

j <- match(
  abundance_long$Genus,
  colnames(genus_counts)
)

abundance_long$Group <- metadata$Group[i]

abundance_long$Abundance <- genus_counts[
  cbind(i, j)
]

abundance_long$Presence <- as.integer(
  abundance_long$Abundance > 0
)

abundance_long$Total_Reads <- unname(
  sample_totals[i]
)

abundance_long$Genus_Assigned_Reads <- unname(
  genus_assigned_totals[i]
)


# =====================================================================
# 11. CALCULATE RELATIVE ABUNDANCES
# =====================================================================

# Whole-microbiome relative abundance

abundance_long$Relative_Abundance <-
  abundance_long$Abundance /
  abundance_long$Total_Reads

# Genus-assigned relative abundance

abundance_long$Relative_Abundance_1B <-
  abundance_long$Abundance /
  abundance_long$Genus_Assigned_Reads

# Log10 transformation for visualization only

abundance_long$Log10_Relative_Abundance <- log10(
  abundance_long$Relative_Abundance_1B +
    pseudocount
)

abundance_long$Genus <- factor(
  abundance_long$Genus,
  levels = eskape_genera
)

abundance_long$Group <- factor(
  abundance_long$Group,
  levels = group_levels
)

stopifnot(
  nrow(abundance_long) == 581,
  !anyDuplicated(
    abundance_long[c("SampleID", "Genus")]
  ),
  all(
    is.finite(
      abundance_long$Log10_Relative_Abundance
    )
  )
)

print(dim(abundance_long))

print(head(abundance_long))

print(
  table(
    abundance_long$Genus,
    abundance_long$Group
  )
)


# =====================================================================
# =====================================================================
#
# FIGURE 1A
# ESKAPE GENUS PRESENCE/ABSENCE FOREST PLOT
#
# =====================================================================
# =====================================================================


# =====================================================================
# 12. FIRTH PENALIZED LOGISTIC REGRESSION
# =====================================================================

calculate_logistic <- function(dat) {
  
  dat <- as.data.frame(dat)
  
  dat$Group <- factor(
    dat$Group,
    levels = c("Control", "Diseased")
  )
  
  stopifnot(
    length(unique(dat$Presence)) == 2
  )
  
  model <- logistf::logistf(
    Presence ~ Group,
    data = dat,
    pl = TRUE
  )
  
  k <- match(
    "GroupDiseased",
    names(coef(model))
  )
  
  stopifnot(!is.na(k))
  
  out <- data.frame(
    OR = exp(unname(coef(model)[k])),
    CI_low = exp(unname(model$ci.lower[k])),
    CI_high = exp(unname(model$ci.upper[k])),
    P_value = unname(model$prob[k]),
    Model_Status = "Firth penalised logistic regression"
  )
  
  stopifnot(
    all(is.finite(unlist(out[1:4]))),
    out$CI_low > 0,
    out$CI_high > out$CI_low
  )
  
  return(out)
}


# =====================================================================
# 13. PERFORM LOGISTIC REGRESSION FOR ALL SEVEN GENERA
# =====================================================================

logistic_results <- bind_rows(
  lapply(
    eskape_genera,
    function(g) {
      
      genus_data <- abundance_long[
        abundance_long$Genus == g,
        ,
        drop = FALSE
      ]
      
      result <- calculate_logistic(
        genus_data
      )
      
      result$Genus <- g
      
      result
    }
  )
)

logistic_results$Genus <- factor(
  logistic_results$Genus,
  levels = eskape_genera
)


# =====================================================================
# 14. BENJAMINI-HOCHBERG FDR CORRECTION
# =====================================================================

logistic_results$FDR <- p.adjust(
  logistic_results$P_value,
  method = "BH"
)


# =====================================================================
# 15. PREPARE FOREST PLOT LABELS
# =====================================================================

logistic_results$OR_label <- sprintf(
  "OR = %.3f",
  logistic_results$OR
)

logistic_results$P_label <- ifelse(
  logistic_results$P_value < 0.001,
  "P = < 0.001",
  sprintf(
    "P = %.5f",
    logistic_results$P_value
  )
)

plot_data_1A <- logistic_results

cat("\nFIGURE 1A: LOGISTIC REGRESSION RESULTS\n")

print(logistic_results)


# =====================================================================
# 16. GENERATE FIGURE 1A
# =====================================================================

figure_1A <- ggplot(
  plot_data_1A,
  aes(
    x = OR,
    y = Genus
  )
) +
  
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "#7F7F7F",
    linewidth = 0.7
  ) +
  
  geom_errorbar(
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    orientation = "y",
    width = 0.15,
    linewidth = 0.9,
    colour = forest_colour
  ) +
  
  geom_point(
    size = 4,
    colour = forest_colour
  ) +
  
  geom_text(
    aes(label = OR_label),
    nudge_y = 0.22,
    fontface = "bold",
    size = 3.7
  ) +
  
  geom_text(
    aes(label = P_label),
    nudge_y = -0.22,
    size = 3.4
  ) +
  
  scale_x_log10(
    breaks = c(
      0.001,
      0.01,
      0.1,
      1,
      10
    ),
    labels = function(x) {
      formatC(
        x,
        format = "e",
        digits = 0
      )
    }
  ) +
  
  scale_y_discrete(
    limits = rev(eskape_genera)
  ) +
  
  labs(
    x = "Odds Ratio (95% Confidence Interval)",
    y = NULL
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    axis.title.x = element_text(
      face = "bold",
      size = 16
    ),
    axis.text.x = element_text(
      size = 12,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 13,
      face = "italic",
      colour = "black"
    ),
    axis.line = element_line(
      linewidth = 0.7
    ),
    axis.ticks = element_line(
      linewidth = 0.6
    ),
    plot.margin = margin(
      12, 16, 12, 12
    )
  )

Figure_1A.src <- figure_1A

print(Figure_1A.src)


# =====================================================================
# =====================================================================
#
# FIGURE 1B
# GENUS-SPECIFIC RELATIVE ABUNDANCE
#
# =====================================================================
# =====================================================================


# =====================================================================
# 17. WILCOXON RANK-SUM TEST
#
# Untransformed relative abundances used.
# All 83 participants retained.
# =====================================================================

abundance_stats <- abundance_long %>%
  
  group_by(Genus) %>%
  
  summarise(
    
    Control_Median = median(
      Relative_Abundance_1B[
        Group == "Control"
      ]
    ),
    
    Diseased_Median = median(
      Relative_Abundance_1B[
        Group == "Diseased"
      ]
    ),
    
    P_value = if (
      length(unique(Relative_Abundance_1B)) == 1
    ) {
      
      1
      
    } else {
      
      wilcox.test(
        Relative_Abundance_1B[
          Group == "Control"
        ],
        Relative_Abundance_1B[
          Group == "Diseased"
        ],
        exact = FALSE,
        correct = TRUE
      )$p.value
    },
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    FDR = p.adjust(
      P_value,
      method = "BH"
    )
  )


# =====================================================================
# 18. DEFINE SIGNIFICANCE LABELS
# =====================================================================

star_code <- function(p) {
  
  ifelse(
    p <= 0.0001,
    "****",
    ifelse(
      p <= 0.001,
      "***",
      ifelse(
        p <= 0.01,
        "**",
        ifelse(
          p <= 0.05,
          "*",
          ""
        )
      )
    )
  )
}

abundance_stats$Significance <- star_code(
  abundance_stats$FDR
)

abundance_stats$Reference_Stars <- star_code(
  signif(
    abundance_stats$FDR,
    3
  )
)

abundance_stats$P_label <- sprintf(
  "Wilcoxon p = %.2e",
  abundance_stats$P_value
)

abundance_stats$FDR_label <- sprintf(
  "FDR = %.2e",
  abundance_stats$FDR
)

cat("\nFIGURE 1B: RELATIVE ABUNDANCE RESULTS\n")

print(abundance_stats)


# =====================================================================
# 19. PREPARE FIGURE 1B ANNOTATIONS
# =====================================================================

annotation_data_1B <- abundance_stats

annotation_data_1B$Plot_Stars <- if (
  reproduce_reference_stars
) {
  
  annotation_data_1B$Reference_Stars
  
} else {
  
  annotation_data_1B$Significance
}

if (
  reproduce_reference_stars &&
  any(
    abundance_stats$Reference_Stars !=
    abundance_stats$Significance
  )
) {
  warning(
    paste(
      "Historical rounded-FDR stars are displayed.",
      "Use reproduce_reference_stars <- FALSE",
      "for strict full-precision significance."
    ),
    call. = FALSE
  )
}

annotation_data_1B$bracket_y <- 7.2

annotation_data_1B$bracket_bottom <- 6.6

annotation_data_1B$p_y <- 12.8

annotation_data_1B$fdr_y <- 10.2

annotation_data_1B$star_y <- 8.6


# =====================================================================
# 20. GENERATE ORIGINAL FIGURE 1B
# =====================================================================

figure_1B <- ggplot(
  abundance_long,
  aes(
    x = Group,
    y = Log10_Relative_Abundance,
    fill = Group
  )
) +
  
  geom_violin(
    trim = TRUE,
    scale = "width",
    width = 0.8,
    alpha = 0.85,
    colour = "black",
    linewidth = 0.55
  ) +
  
  geom_point(
    aes(colour = Group),
    position = position_jitter(
      width = 0.08,
      height = 0,
      seed = 123
    ),
    size = 1.5,
    alpha = 0.75,
    show.legend = FALSE
  ) +
  
  geom_text(
    data = annotation_data_1B,
    aes(
      x = 1.5,
      y = p_y,
      label = P_label
    ),
    inherit.aes = FALSE,
    size = 3.4,
    fontface = "bold"
  ) +
  
  geom_text(
    data = annotation_data_1B,
    aes(
      x = 1.5,
      y = fdr_y,
      label = FDR_label
    ),
    inherit.aes = FALSE,
    size = 3.4,
    fontface = "bold"
  ) +
  
  geom_text(
    data = annotation_data_1B,
    aes(
      x = 1.5,
      y = star_y,
      label = Plot_Stars
    ),
    inherit.aes = FALSE,
    size = 3.4,
    fontface = "bold"
  ) +
  
  geom_segment(
    data = annotation_data_1B,
    aes(
      x = 1,
      xend = 2,
      y = bracket_y,
      yend = bracket_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  
  geom_segment(
    data = annotation_data_1B,
    aes(
      x = 1,
      xend = 1,
      y = bracket_bottom,
      yend = bracket_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  
  geom_segment(
    data = annotation_data_1B,
    aes(
      x = 2,
      xend = 2,
      y = bracket_bottom,
      yend = bracket_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.6
  ) +
  
  facet_wrap(
    ~ Genus,
    ncol = 3,
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = group_colors,
    drop = FALSE
  ) +
  
  scale_colour_manual(
    values = group_colors,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    limits = group_levels,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    breaks = c(-10, 0, 10, 20),
    expand = expansion(mult = 0)
  ) +
  
  coord_cartesian(
    ylim = c(-10, 20)
  ) +
  
  labs(
    x = NULL,
    y = expression(
      Log[10] *
        " (Relative abundance + " *
        10^{-6} *
        ")"
    )
  ) +
  
  theme_bw(
    base_size = 12
  ) +
  
  theme(
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6
    ),
    
    strip.background = element_rect(
      fill = "#E5E5E5",
      colour = "black",
      linewidth = 0.6
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 12,
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      size = 13
    ),
    
    legend.position = "bottom",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 11
    ),
    
    panel.spacing = grid::unit(
      0.8,
      "lines"
    ),
    
    plot.margin = margin(
      8, 8, 8, 8
    )
  )

Figure_1B.src <- figure_1B


# =====================================================================
# =====================================================================
#
# FIGURE 1B: CORRECTED EMBEDDED BUBBLE CORRECTION
#
# Reference: Fig1B(20261203-085403).tiff
# Dimensions: 2737 x 2296 pixels
#
# All reference masks embedded as character vectors.
# No external TIFF required.
# Only horizontal jitter positions modified.
#
# =====================================================================
# =====================================================================


# =====================================================================
# 20A. CORRECTED REFERENCE MASK DECODING FUNCTION
# =====================================================================

mask_1B <- function(
    x0,
    y0,
    xlo,
    ylo,
    zero_lo,
    zero_hi,
    rows,
    encoded
) {
  
  alphabet <- strsplit(
    "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz!#$%&()*+,-./:;<=>?",
    "",
    fixed = TRUE
  )[[1L]]
  
  bits <- character(length(rows))
  
  if (length(rows) > 0L) {
    
    runs <- encoded
    
    if (length(runs) != length(rows)) {
      
      stop(
        sprintf(
          paste(
            "Reference mask at (%.1f, %.1f):",
            "expected %d rows, found %d."
          ),
          x0,
          y0,
          length(rows),
          length(runs)
        ),
        call. = FALSE
      )
    }
    
    bits <- vapply(
      
      runs,
      
      function(s) {
        
        positions <- match(
          strsplit(
            s,
            "",
            fixed = TRUE
          )[[1L]],
          alphabet
        )
        
        stopifnot(
          !anyNA(positions),
          length(positions) %% 2L == 0L
        )
        
        b <- rep("0", 81L)
        
        for (
          i in seq(
            1L,
            length(positions),
            by = 2L
          )
        ) {
          
          b[
            seq.int(
              positions[i],
              positions[i + 1L]
            )
          ] <- "1"
        }
        
        paste0(
          b,
          collapse = ""
        )
      },
      
      character(1)
    )
  }
  
  list(
    x0 = x0,
    y0 = y0,
    xlo = xlo,
    ylo = ylo,
    zero_lo = zero_lo,
    zero_hi = zero_hi,
    rows = rows,
    bits = unname(bits)
  )
}


# =====================================================================
# 20B. EMBEDDED REFERENCE PIXEL MASKS
#
# All 14 genus-group combinations.
# Do not modify these reference vectors.
# =====================================================================

Reference_Jitter_1B.src <- list(
  
  # ==========================================================
  # Acinetobacter: Control
  # ==========================================================
  
  "Acinetobacter|Control" = mask_1B(
    426.5, 598, 386, 476,
    c(-27.5), c(26.5),
    seq.int(4, 84),
    c(
      "!!", "z#", "y$", "Vaz#", "Uby$", "Tcx%", "Sdx%", "Sew%",
      "Rev%", "Reu$", "Sevxz#", "Seww!!", "Sd", "Tc", "Ubyy$$", "Vaxz#%",
      "w&", "x(", "w(", "w(", "w&", "w#%%", "x#", "x$",
      "ILy#", "HMz!", "GN", "EO", "DP", "CP", "CP", "CP",
      "DP", "DO", "DO", "EN", "DM", "CN", "COQV", "CW",
      "BX", "BYw!", "BYv$", "CZu%", "CZt&", "DZs&", "EYs*", "HJNYs+",
      "NXs,", "OWs-", "PVs.", "t.", "u.", "v.", "y-", "Xaz-",
      "Vc!,", "KOUd#+", "JQTejo$*", "Iehp", "Hq", "Gr", "Gr", "Gy",
      "Gz", "G!", "GSUdg#", "HRVcg#", "IQVbg#", "JPUch$", "MNTdi$", "Teh#",
      "Seh#", "Sfh!", "Sfhz", "Seiy", "Seit", "Tejs", "Udkr", "Vcno",
      "Wb"
    )
  ),
  
  # ==========================================================
  # Acinetobacter: Diseased
  # ==========================================================
  
  "Acinetobacter|Diseased" = mask_1B(
    788, 598, 748, 476,
    c(-24), c(27),
    seq.int(10, 74),
    c(
      "CCEIKK", "BL", "AM&&", "AN#*", "AM!+", "AMz,", "BNy,", "BOy-",
      "CPy-", "DPagy-", "DPZhy-", "DPYiy-", "DPXiy,", "DPXjz+", "EPXj!*", "EOWj$)",
      "FNXj", "GMXj", "Xi", "EHUh", "CJTg", "BKSf", "ALRd", "ALQd",
      "9OQd", "9d", "9d", "9d", "9d", "9cww", "9bt!", "9as#",
      "Aap$", "Aao$", "Ban$", "CZn%", "DYn%", "LVm%", "LVm$", "Kbm$",
      "Kdl#", "Jek!", "Jfjy", "Jfix", "Ifiy", "Igiz", "Igiz", "Jfiz",
      "Jfiz", "Kfjz", "Lek!", "Ndl$", "EJQbo%", "DKQap&", "CLRZq(", "BMSYs(",
      "BMt(", "ANt(", "ANt(", "ANt(", "BNu&", "BMv%", "CLw$", "DKy!",
      "EJ"
    )
  ),
  
  # ==========================================================
  # Enterobacter: Control
  # ==========================================================
  
  "Enterobacter|Control" = mask_1B(
    1275.5, 598, 1236, 476,
    c(-24.5), c(26.5),
    c(32:41, 47:71),
    c(
      "x!", "w#", "v$", "w$", "w$", "x%", "y&", "x&",
      "y%", "z$", "FGWW", "EHVZ", "DITa", "EHSb", "BBDIKKRc", "ALRd",
      "9MRd", "ALRd", "BBDIKKRd", "EHRd", "Rd", "Sc", "Tb", "Ua",
      "IIWY", "HJ##", "GK!&", "HJz(", "EEGKy)", "DLz(", "CM!&", "CM",
      "DL", "EEGK", "IJ"
    )
  ),
  
  # ==========================================================
  # Enterobacter: Diseased
  # ==========================================================
  
  "Enterobacter|Diseased" = mask_1B(
    1637.5, 598, 1598, 476,
    c(-27.5), c(22.5),
    integer(),
    character(0)
  ),
  
  # ==========================================================
  # Enterococcus: Control
  # ==========================================================
  
  "Enterococcus|Control" = mask_1B(
    2124.5, 598, 2084, 476,
    c(-27.5), c(22.5),
    c(11:19, 34:51, 56:73, 76:86),
    c(
      "XXcc", "WYad", "Ve", "Ve", "Wf", "Xe", "Zd", "ac",
      "bb", "XZ", "Wb", "Vc", "Wd", "TTVd", "Se", "Re",
      "EGSe", "DHTd", "CIUd", "BHTd", "CIKKUc", "DLVb", "CMWY", "CM",
      "DL", "EIKK", "FG", "xx", "wz", "v!", "u#", "u!",
      "u!", "VVtz", "UWsy", "TXsz", "SYty", "OOQQTYux", "NRUZ", "MSUZ",
      "NRUZ", "OOQQTY", "TY", "UX", "VW", "yz", "uuw!", "t#",
      "s$", "s$", "t#", "uuw!", "xz", "w!", "xz", "yy"
    )
  ),
  
  # ==========================================================
  # Enterococcus: Diseased
  #
  # CORRECTED MASK: EXACTLY 65 ENCODED ROWS
  # Extra DORd entry removed.
  # ==========================================================
  
  "Enterococcus|Diseased" = mask_1B(
    2486.5, 598, 2446, 476,
    c(-27.5, 14.5),
    c(-0.5, 26.5),
    seq.int(7, 71),
    c(
      "&&", "%(", "CCLLz!$)", "BDFIKMwwy+", "ANv,", "AOu-", "AOu-", "APu-",
      "APu-", "BPv-", "BQv-", "CPw,", "DPw,", "EPw+", "FOw+", "GNw+",
      "HMw+", "x*", "y)", "ddz(", "ag#$", "Zh", "Yi", "Xj",
      "GMXj", "FNXj", "EOXj", "DOXj", "DPXj", "CPXi", "CPVh", "DPTg",
      "DPSf", "DORc", "ENRc", "FMQd", "GLQd", "MMQd", "Jd", "Ic",
      "Hc", "Eb", "Ca", "BY", "AZ", "AZ", "Aa", "Aa",
      "Ab", "Ab", "Ab", "Aaru", "Bapw", "CNPZox", "DMQYny", "ELSXnz",
      "FKnz", "nz", "nz", "nz", "nz", "ny", "ox", "pw",
      "su"
    )
  ),
  
  # ==========================================================
  # Escherichia-Shigella: Control
  # ==========================================================
  
  "Escherichia-Shigella|Control" = mask_1B(
    426.5, 1292, 386, 1170,
    c(-27.5), c(26.5),
    c(23:43, 54:67, 72:83),
    c(
      "TTVZbb", "Sc", "Rd", "EHRe", "BBDIKKRd", "ALRexz", "9MSdtuw!", "ALTcs#",
      "BBDIKKUbr#", "EHVZr$", "DIq$", "EHq$", "FGq%", "r&", "r(", "r&",
      "s&", "t%", "u!$$", "vz", "wy", "IIKN", "HO", "GP",
      "GP", "HP", "IIKP", "LO", "NNuw", "tx", "sy", "rz",
      "sy", "tx", "uw", "lm", "kn", "jo", "ip", "iqss",
      "ht", "hmou", "hmpt", "inqqss", "in", "jm", "kl"
    )
  ),
  
  # ==========================================================
  # Escherichia-Shigella: Diseased
  # ==========================================================
  
  "Escherichia-Shigella|Diseased" = mask_1B(
    788, 1292, 748, 1170,
    c(-24, 11),
    c(-4, 26),
    seq.int(7, 66),
    c(
      "$%((", "CDHIUUbbww#*", "BEGLNNTVacvy!+", "AOSdu,", "APReu-", "APRfu-", "9gt.", "Ahu-",
      "Aiv-", "Bjv-", "Cjv,", "Djw+", "Ejw+", "Fjw*", "Eiw*", "Dix)",
      "Dhy(", "Cg#$", "Cd", "Cc", "Cd", "Cdru", "Bcpw", "Acox",
      "Acny", "9bny", "9amz", "9alz", "Aakz", "Aajz", "Aciy", "Bdiy",
      "Ceix", "Efiw", "Jfiu", "Kgiu", "Lgju$)", "MRTgkt#+", "Tflv!,", "Ufmxz-",
      "Ueo-", "Sdo-", "Rcn.", "Qdn-", "Qej-", "Peh-", "Peg-", "EJP,",
      "DKP+", "CLP(", "BMQ(", "BMRdf(", "ANScfru&", "ANTbgrv%", "ANXZhqw$", "BNip",
      "BMjo", "CM", "DL", "EK"
    )
  ),
  
  # ==========================================================
  # Klebsiella: Control
  # ==========================================================
  
  "Klebsiella|Control" = mask_1B(
    1275.5, 1292, 1236, 1170,
    c(-27.5), c(26.5),
    seq.int(39, 76),
    c(
      "FG", "EH", "DI", "EK#$", "DLSTVZbb!%", "DMRcz&", "CNQdy%", "CNQdx&",
      "DOQfw(**", "CORgw+", "BPRhv,", "BPSiv,", "CPTiv,", "COViv+", "DOWiv+", "ENWiv*",
      "FMWiw&))", "GLXhx%", "IIYgy$", "Zf!#", "JJae", "IL", "HM", "IN",
      "HNTZ", "GOSa", "FPRb", "FOQc", "FNQc", "FKMMQc", "GJQd", "HHQc",
      "Qc", "Rc", "Sb", "Ta", "UZ", "YY"
    )
  ),
  
  # ==========================================================
  # Klebsiella: Diseased
  # ==========================================================
  
  "Klebsiella|Diseased" = mask_1B(
    1637.5, 1292, 1598, 1170,
    c(-25.5), c(26.5),
    seq.int(26, 34),
    c(
      "y!", "x#", "w$", "w$", "w$", "w%", "x&", "yy!%",
      "#$"
    )
  ),
  
  # ==========================================================
  # Pseudomonas: Control
  # ==========================================================
  
  "Pseudomonas|Control" = mask_1B(
    2124.5, 1292, 2084, 1170,
    c(-27.5), c(25.5),
    seq.int(4, 88),
    c(
      "!!", "z#", "y$", "z#", "y$", "x%", "w%", "v%",
      "u%", "XZu$", "Vbvx!#", "Ucww!$", "Tdz%", "Se!$", "Se#%", "Se!&",
      "Sey%", "Sex$", "Sgw#", "Shw!%%", "Tiw!$&", "Ujw(", "Wjw(", "Xjw&",
      "Xjx%", "Xjy$", "Xjz#", "Xj!!", "Yi", "Zh", "SXag", "RY",
      "QZ", "Pa", "Pb", "Ob", "Ob", "Ob", "Pb", "Pawy",
      "Qau!", "RZt#", "SYs$", "r%", "r%", "r%", "r%", "r%",
      "r%", "r$", "OQs#", "MSm!", "LTlsvz", "KUkt", "JVXdju", "Jeju",
      "Jfiv", "Jfiv", "Jgiv", "Jgiv", "Kgju", "Lgkt", "Mgls", "OQUfmr$+",
      "Verw#,", "Wdqx!-", "Tcp-", "Sao.", "Rbn.", "Qbn-", "Qcn.", "Pcn.",
      "Pcn-", "Pdo,", "Qeoz#+", "Qepy$*", "Rfqx", "Rf", "Sf", "Tf",
      "Te", "Te", "Ud", "Vc", "YZ"
    )
  ),
  
  # ==========================================================
  # Pseudomonas: Diseased
  # ==========================================================
  
  "Pseudomonas|Diseased" = mask_1B(
    2486.5, 1292, 2446, 1170,
    c(-27.5), c(26.5),
    seq.int(11, 63),
    c(
      "GH", "FI", "EJ", "FI", "CCEJLL$)", "BM!*", "ANz+", "ANy,",
      "AOx-", "BPy-", "BPy-", "CPy-", "DQy-", "DPy-", "DPz,", "DP!+",
      "DPVZ#*", "CPUb", "CPTc", "DPSd", "DORd", "DORd", "CPRd", "Bd",
      "Ad", "Ad", "9d", "9c", "9c", "9b", "Aa", "ASVY",
      "AR", "BQ", "CO", "DM", "ELru", "GKPVpw", "OWo#", "NXn$",
      "NYn%", "MYn&", "LYn&", "KZn&", "KYn&", "KYn&", "KYn&", "KXo&",
      "KWp%", "KWr$", "LVw#", "MU", "OS"
    )
  ),
  
  # ==========================================================
  # Staphylococcus: Control
  # ==========================================================
  
  "Staphylococcus|Control" = mask_1B(
    426.5, 1986, 386, 1864,
    c(-27.5), c(25.5),
    seq.int(11, 92),
    c(
      "CCLL", "BDFIKMXY", "ANUb", "ANTc", "AOSd", "APSe", "Af", "Be",
      "Be", "Ce", "De", "Dd", "Dd", "Cd", "Cd", "Cd",
      "Cd", "Bd", "Ad", "Acuz", "Abt#", "Aas$", "AZl%", "AVk&",
      "AVj&", "BWj&", "CXi(", "DZi&", "FGIai&", "Jci&", "Jdi%", "Jej$",
      "Jek#", "Ifl!", "Gfmz", "Efl#", "Deh$", "Ceg%", "B&", "B(",
      "B(", "B)", "B*", "B*", "B*", "C*", "C*", "C*",
      "C*", "Cjo)", "Cjn(", "Cjn&", "Djn$", "Ein#", "Fin!", "Ghn!",
      "Hgn!", "Hfo!", "GSUao!", "DRo!", "CPp!", "BOqz", "BPry", "BQsw",
      "BR", "BR", "BRz$", "BRx&", "BUw(", "CWv)", "DXv*", "FYv*",
      "HYu*", "JYu*", "MZv*", "MZv*", "MYv)", "NYw(", "NYx&", "OXz$",
      "PW", "RU"
    )
  ),
  
  # ==========================================================
  # Staphylococcus: Diseased
  # ==========================================================
  
  "Staphylococcus|Diseased" = mask_1B(
    788, 1986, 748, 1864,
    c(-27), c(26),
    seq.int(6, 62),
    c(
      "z!", "y#", "x$", "w#", "v$&&", "u(", "u)", "u)",
      "bet*", "afu+", "Zgv,", "Yhv-", "Xiw-", "Xjw-", "Xjv-", "Wjw-",
      "Xjw,", "DHXjw,", "COXix+", "BQYhy*", "ARZgz(", "9SUVaf", "9X", "9Y",
      "9Z", "9aqv", "Aapw", "Aaox", "Bany", "Bbnz", "Bdmz#*", "Bem+",
      "Cfm,", "Cfn-", "Dfn-", "ELNgo-", "GJOgp-", "Pfj-", "Tfi-", "Ufh-",
      "V,", "JPU+", "IQT*", "H(", "G(", "G&", "G%", "F$",
      "F#", "F#", "F!", "FSUcez", "FRWbeqtx", "GRfp", "HQgo", "IPhn",
      "JOim"
    )
  )
)


# =====================================================================
# 20C. VALIDATE ALL 14 REFERENCE MASKS
# =====================================================================

Reference_Mask_Audit_1B.src <- data.frame(
  
  Mask = names(
    Reference_Jitter_1B.src
  ),
  
  Expected_Rows = vapply(
    Reference_Jitter_1B.src,
    function(z) length(z$rows),
    integer(1)
  ),
  
  Decoded_Rows = vapply(
    Reference_Jitter_1B.src,
    function(z) length(z$bits),
    integer(1)
  ),
  
  row.names = NULL
)

stopifnot(
  length(Reference_Jitter_1B.src) == 14L,
  
  all(
    Reference_Mask_Audit_1B.src$Expected_Rows ==
      Reference_Mask_Audit_1B.src$Decoded_Rows
  )
)

cat("\nReference mask validation:\n")

print(Reference_Mask_Audit_1B.src)


# =====================================================================
# 20D. PRESERVE ORIGINAL FIGURE AND PLOTTING DATA
# =====================================================================

stopifnot(
  exists("Figure_1B.src"),
  length(Figure_1B.src$layers) >= 2L
)

Figure_1B_Original.src <- Figure_1B.src

Jitter_Data_1B.src <- as.data.frame(
  Figure_1B.src$data
)

stopifnot(
  
  all(
    c(
      "SampleID",
      "Group",
      "Genus",
      "Log10_Relative_Abundance",
      "Relative_Abundance_1B"
    ) %in% names(Jitter_Data_1B.src)
  ),
  
  nrow(Jitter_Data_1B.src) == 581L,
  
  !anyDuplicated(
    Jitter_Data_1B.src[
      c("SampleID", "Genus")
    ]
  ),
  
  all(
    is.finite(
      Jitter_Data_1B.src$Log10_Relative_Abundance
    )
  )
)

Jitter_Data_1B.src$Jitter_X <- NA_real_

Jitter_Data_1B.src$Reference_Match <- NA_character_

Jitter_Data_1B.src$Reference_Dot_Fit <- NA_real_


# =====================================================================
# 20E. FIT POSITIVE ABUNDANCE POINTS TO REFERENCE MASKS
# =====================================================================

fit_reference_1B.src <- function(y, ref) {
  
  target <- matrix(
    FALSE,
    nrow = 134L,
    ncol = 81L
  )
  
  if (length(ref$rows)) {
    
    target[ref$rows, ] <- do.call(
      rbind,
      lapply(
        ref$bits,
        function(s) {
          strsplit(
            s,
            "",
            fixed = TRUE
          )[[1L]] == "1"
        }
      )
    )
  }
  
  xs <- seq(
    -30,
    30,
    by = 0.5
  )
  
  px <- rep(
    ref$xlo + 0:80,
    each = 134L
  )
  
  py <- rep(
    ref$ylo + 0:133,
    times = 81L
  )
  
  weights <- ifelse(
    as.vector(target),
    1,
    -1
  )
  
  # Convert original abundance values to reference pixels
  
  ypix <- ref$y0 -
    (y + 6) * 18.75
  
  cells <- lapply(
    
    ypix,
    
    function(cy) {
      
      dy2 <- (py - cy)^2
      
      nearby <- which(
        dy2 <= 6.4^2
      )
      
      lapply(
        
        xs,
        
        function(dx) {
          
          nearby[
            (
              px[nearby] -
                (ref$x0 + dx)
            )^2 +
              dy2[nearby] <= 6.4^2
          ]
        }
      )
    }
  )
  
  coverage <- integer(
    length(weights)
  )
  
  chosen <- integer(
    length(y)
  )
  
  individual <- lapply(
    
    cells,
    
    function(candidates) {
      
      vapply(
        candidates,
        function(j) {
          sum(weights[j])
        },
        numeric(1)
      )
    }
  )
  
  best <- vapply(
    individual,
    max,
    numeric(1)
  )
  
  visit <- order(
    -best,
    -y
  )
  
  # Initial point fitting
  
  for (i in visit) {
    
    gain <- vapply(
      
      cells[[i]],
      
      function(j) {
        
        sum(
          weights[j][
            coverage[j] == 0L
          ]
        )
      },
      
      numeric(1)
    )
    
    score <- gain +
      0.06 * individual[[i]]
    
    k <- which.max(score)
    
    chosen[i] <- k
    
    j <- cells[[i]][[k]]
    
    coverage[j] <- coverage[j] + 1L
  }
  
  # Refine horizontal positions
  
  for (pass in seq_len(8L)) {
    
    changed <- FALSE
    
    for (i in visit) {
      
      j <- cells[[i]][[chosen[i]]]
      
      coverage[j] <- coverage[j] - 1L
      
      gain <- vapply(
        
        cells[[i]],
        
        function(j) {
          
          sum(
            weights[j][
              coverage[j] == 0L
            ]
          )
        },
        
        numeric(1)
      )
      
      score <- gain +
        0.06 * individual[[i]]
      
      k <- if (
        score[chosen[i]] >=
        max(score) - 1e-9
      ) {
        
        chosen[i]
        
      } else {
        
        which.max(score)
      }
      
      if (k != chosen[i]) {
        changed <- TRUE
      }
      
      chosen[i] <- k
      
      j <- cells[[i]][[k]]
      
      coverage[j] <- coverage[j] + 1L
    }
    
    if (!changed) break
  }
  
  # Assess reference agreement
  
  fit <- vapply(
    
    seq_along(chosen),
    
    function(i) {
      
      j <- cells[[i]][[chosen[i]]]
      
      if (!length(j)) return(0)
      
      mean(
        as.vector(target)[j]
      )
    },
    
    numeric(1)
  )
  
  list(
    offset = xs[chosen] / 362,
    fit = fit
  )
}


# =====================================================================
# 20F. RECONSTRUCT ZERO-ABUNDANCE JITTER POSITIONS
#
# Zero abundance corresponds to log10(1e-6) = -6.
# =====================================================================

zero_reference_1B.src <- function(n, ref) {
  
  if (!n) return(numeric())
  
  lo <- ref$zero_lo
  
  hi <- pmax(
    lo,
    ref$zero_hi
  )
  
  lens <- pmax(
    hi - lo,
    1
  )
  
  quota <- n * lens / sum(lens)
  
  count <- floor(quota)
  
  rem <- n - sum(count)
  
  if (rem > 0L) {
    
    j <- order(
      quota - count,
      decreasing = TRUE
    )[seq_len(rem)]
    
    count[j] <- count[j] + 1L
  }
  
  out <- unlist(
    
    lapply(
      
      seq_along(lo),
      
      function(j) {
        
        if (count[j] == 0L) {
          return(numeric())
        }
        
        if (count[j] == 1L) {
          return(
            (lo[j] + hi[j]) / 2
          )
        }
        
        seq(
          lo[j],
          hi[j],
          length.out = count[j]
        )
      }
    ),
    
    use.names = FALSE
  )
  
  out / 362
}


# =====================================================================
# 20G. MATCH ALL SEVEN GENERA TO REFERENCE POSITIONS
# =====================================================================

for (key in names(Reference_Jitter_1B.src)) {
  
  parts <- strsplit(
    key,
    "|",
    fixed = TRUE
  )[[1L]]
  
  genus <- parts[1L]
  
  group <- parts[2L]
  
  ref <- Reference_Jitter_1B.src[[key]]
  
  idx <- which(
    as.character(
      Jitter_Data_1B.src$Genus
    ) == genus &
      as.character(
        Jitter_Data_1B.src$Group
      ) == group
  )
  
  stopifnot(
    length(idx) == if (
      group == "Control"
    ) 44L else 39L
  )
  
  base_x <- match(
    group,
    c("Control", "Diseased")
  )
  
  # Separate zero and positive abundance observations
  
  zero <- idx[
    Jitter_Data_1B.src$Relative_Abundance_1B[idx] == 0
  ]
  
  pos <- idx[
    Jitter_Data_1B.src$Relative_Abundance_1B[idx] > 0
  ]
  
  # Deterministic ordering
  
  zero <- zero[
    order(
      Jitter_Data_1B.src$SampleID[zero]
    )
  ]
  
  pos <- pos[
    order(
      -Jitter_Data_1B.src$Log10_Relative_Abundance[pos],
      Jitter_Data_1B.src$SampleID[pos]
    )
  ]
  
  # Zero abundance correction
  
  Jitter_Data_1B.src$Jitter_X[zero] <-
    base_x +
    zero_reference_1B.src(
      length(zero),
      ref
    )
  
  Jitter_Data_1B.src$Reference_Match[zero] <-
    "Overlapping baseline: estimated"
  
  # Positive abundance correction
  
  if (length(pos)) {
    
    fitted <- fit_reference_1B.src(
      Jitter_Data_1B.src$Log10_Relative_Abundance[pos],
      ref
    )
    
    Jitter_Data_1B.src$Jitter_X[pos] <-
      base_x + fitted$offset
    
    Jitter_Data_1B.src$Reference_Dot_Fit[pos] <-
      fitted$fit
    
    Jitter_Data_1B.src$Reference_Match[pos] <- ifelse(
      fitted$fit >= 0.5,
      "Visible-mask match",
      "Weak or overlapping match"
    )
  }
}


# =====================================================================
# 20H. VERIFY ORIGINAL FIGURE 1B ABUNDANCE VALUES
# =====================================================================

stopifnot(
  
  nrow(Jitter_Data_1B.src) == 581L,
  
  all(
    is.finite(
      Jitter_Data_1B.src$Jitter_X
    )
  ),
  
  identical(
    Jitter_Data_1B.src$Log10_Relative_Abundance,
    Figure_1B_Original.src$data$Log10_Relative_Abundance
  ),
  
  identical(
    Jitter_Data_1B.src$Relative_Abundance_1B,
    Figure_1B_Original.src$data$Relative_Abundance_1B
  ),
  
  identical(
    Jitter_Data_1B.src$SampleID,
    Figure_1B_Original.src$data$SampleID
  )
)

print(
  table(
    Jitter_Data_1B.src$Genus,
    Jitter_Data_1B.src$Group
  )
)


# =====================================================================
# 20I. CREATE FIGURE 1B JITTER AUDIT TABLE
# =====================================================================

Jitter_Audit_1B.src <- Jitter_Data_1B.src[
  c(
    "SampleID",
    "Genus",
    "Group",
    "Relative_Abundance_1B",
    "Log10_Relative_Abundance",
    "Jitter_X",
    "Reference_Match",
    "Reference_Dot_Fit"
  )
]

print(
  table(
    Jitter_Audit_1B.src$Reference_Match
  )
)

if (
  any(
    Jitter_Audit_1B.src$Reference_Dot_Fit < 0.5,
    na.rm = TRUE
  )
) {
  
  warning(
    paste(
      "Some reference points overlap or fit weakly.",
      "Inspect Jitter_Audit_1B.src.",
      "No abundance values changed."
    ),
    call. = FALSE
  )
}


# =====================================================================
# 20J. REPLACE ONLY ORIGINAL FIGURE 1B POINT LAYER
# =====================================================================

Figure_1B_Candidate.src <- Figure_1B_Original.src

Figure_1B_Candidate.src$layers[[2L]] <-
  
  ggplot2::geom_point(
    
    data = Jitter_Data_1B.src,
    
    aes(
      x = Jitter_X,
      y = Log10_Relative_Abundance,
      colour = Group
    ),
    
    inherit.aes = FALSE,
    
    position = "identity",
    
    size = 1.5,
    
    alpha = 0.75,
    
    show.legend = FALSE
  )


# =====================================================================
# 20K. VERIFY ORIGINAL AND CORRECTED FIGURE 1B POINTS
# =====================================================================

old <- ggplot2::ggplot_build(
  Figure_1B_Original.src
)$data[[2L]]

new <- ggplot2::ggplot_build(
  Figure_1B_Candidate.src
)$data[[2L]]

check_points_1B.src <- function(d) {
  
  sort(
    paste(
      as.character(d$PANEL),
      d$colour,
      sprintf("%.17g", d$y),
      sep = "|"
    )
  )
}

stopifnot(
  
  nrow(old) == 581L,
  
  nrow(new) == 581L,
  
  identical(
    check_points_1B.src(old),
    check_points_1B.src(new)
  )
)


# =====================================================================
# 20L. ASSIGN FINAL CORRECTED FIGURE 1B
# =====================================================================

Figure_1B.src <- Figure_1B_Candidate.src

figure_1B <- Figure_1B.src

print(Figure_1B.src)


# =====================================================================
# =====================================================================
#
# FIGURE 1C
# CUMULATIVE RELATIVE ABUNDANCE
# ESKAPE COLONISATION BURDEN
#
# =====================================================================
# =====================================================================


# =====================================================================
# 21. CALCULATE CUMULATIVE RELATIVE ABUNDANCE
#
# Numerator: Total reads across seven ESKAPE genera.
# Denominator: Total microbiome reads in ps_new.src.
#
# All 83 participants retained.
# No pseudocount introduced.
# =====================================================================

ECB_data <- data.frame(
  
  SampleID = rownames(genus_counts),
  
  Group = metadata$Group,
  
  ECB = unname(
    rowSums(genus_counts) /
      sample_totals
  )
)

ECB_data$Group <- factor(
  ECB_data$Group,
  levels = group_levels
)

stopifnot(
  
  nrow(ECB_data) == 83,
  
  all(is.finite(ECB_data$ECB)),
  
  all(ECB_data$ECB >= 0),
  
  all(ECB_data$ECB <= 1),
  
  all(
    ECB_data$ECB[
      rowSums(genus_counts) == 0
    ] == 0
  )
)

cat("\nFigure 1C participant distribution:\n")

print(table(ECB_data$Group))

head(ECB_data)


# =====================================================================
# 22. DESCRIPTIVE STATISTICS
# =====================================================================

ECB_summary <- ECB_data %>%
  
  group_by(Group) %>%
  
  summarise(
    
    N = n(),
    
    Mean = mean(ECB),
    
    SD = sd(ECB),
    
    Median = median(ECB),
    
    IQR = IQR(ECB),
    
    Minimum = min(ECB),
    
    Maximum = max(ECB),
    
    .groups = "drop"
  )

cat("\nCumulative relative abundance statistics:\n")

print(ECB_summary)


# =====================================================================
# 23. WILCOXON RANK-SUM TEST
# =====================================================================

ECB_test <- wilcox.test(
  ECB ~ Group,
  data = ECB_data,
  exact = FALSE,
  correct = TRUE
)

ECB_p <- ECB_test$p.value

print(ECB_test)


# =====================================================================
# 24. CALCULATE CLIFF'S DELTA
#
# Direction: Control minus Diseased.
# Negative values indicate higher abundance in Diseased.
# =====================================================================

control_ECB <- ECB_data$ECB[
  ECB_data$Group == "Control"
]

diseased_ECB <- ECB_data$ECB[
  ECB_data$Group == "Diseased"
]

ECB_cliff_delta <- mean(
  
  sign(
    
    outer(
      control_ECB,
      diseased_ECB,
      "-"
    )
  )
)

cat("\nCliff's delta:\n")

print(ECB_cliff_delta)


# =====================================================================
# 25. PREPARE STATISTICAL ANNOTATIONS
# =====================================================================

ECB_p_label <- sprintf(
  "Wilcoxon p = %.6f",
  ECB_p
)

ECB_cliff_label <- sprintf(
  "Cliff's \u03b4 = %.2f",
  ECB_cliff_delta
)

ECB_annotation <- data.frame(
  
  x = 1.5,
  
  y = 1.14,
  
  label = paste(
    ECB_p_label,
    ECB_cliff_label,
    sep = "\n"
  )
)

cat("\nFigure 1C annotations:\n")

print(ECB_annotation)


# =====================================================================
# 26. GENERATE ORIGINAL FIGURE 1C
# =====================================================================

figure_1C <- ggplot(
  
  ECB_data,
  
  aes(
    x = Group,
    y = ECB,
    fill = Group
  )
  
) +
  
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.65,
    colour = "grey20",
    linewidth = 0.7
  ) +
  
  geom_point(
    aes(colour = Group),
    position = position_jitter(
      width = 0.12,
      height = 0,
      seed = 123
    ),
    size = 2.4,
    alpha = 0.7
  ) +
  
  geom_text(
    data = ECB_annotation,
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 4.1,
    lineheight = 1.15
  ) +
  
  scale_fill_manual(
    values = ECB_colors
  ) +
  
  scale_colour_manual(
    values = ECB_colors
  ) +
  
  scale_y_continuous(
    breaks = c(
      0,
      0.3,
      0.6,
      0.9
    ),
    expand = expansion(mult = 0)
  ) +
  
  coord_cartesian(
    ylim = c(-0.057, 1.195)
  ) +
  
  labs(
    title = "ESKAPE Colonisation Burden",
    x = NULL,
    y = "Cumulative Relative Abundance"
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 18
    ),
    
    axis.text = element_text(
      size = 12,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 15
    ),
    
    legend.position = "none",
    
    plot.margin = margin(
      6, 8, 6, 6
    )
  )

Figure_1C.src <- figure_1C


# =====================================================================
# =====================================================================
#
# FIGURE 1C: EMBEDDED BUBBLE CORRECTION
#
# Reference: Fig1C(1).tiff
# Dimensions: 3140 x 2277 pixels
#
# All reference point coordinates embedded.
# No external TIFF upload required.
# Only horizontal jitter positions modified.
#
# =====================================================================
# =====================================================================


# =====================================================================
# 26A. EMBEDDED FIGURE 1C REFERENCE COORDINATES
# =====================================================================

Reference_Jitter_1C.src <- rbind(
  
  data.frame(
    
    Group = "Control",
    
    Pixel_X = c(
      899, 979, 1016, 894, 902,
      1119, 871, 1044, 996, 1076,
      1106, 994, 937, 1094, 939,
      952, 893, 985, 1099, 1092,
      1133, 992, 1020, 902, 855,
      887, 872, 1097, 1096, 844,
      1043, 1066, 838, 900, 1112,
      1087, 919, 968, 827, 898,
      1025, 887, 896, 1129
    ),
    
    Pixel_Y = c(
      352, 396, 821, 830, 1124,
      1303, 1361, 1487, 1491, 1529,
      1809, 1823, 1855, 1859, 1959,
      1968, 2013, 2021, 2031, 2028,
      2038, 2048, 2048, 2050, 2055,
      2055, 2064, 2072, 2075, 2075,
      2076, 2072, 2079, 2081, 2080,
      2082, 2082, 2083, 2079, 2083,
      2079, 2081, 2082, 2079
    )
  ),
  
  data.frame(
    
    Group = "Diseased",
    
    Pixel_X = c(
      2253, 2191, 2336, 2227, 2396,
      2307, 2222, 2298, 2191, 2181,
      2173, 2273, 2326, 2241, 2184,
      2469, 2469, 2303, 2219, 2311,
      2189, 2202, 2386, 2467, 2320,
      2170, 2309, 2442, 2378, 2246,
      2443, 2300, 2251, 2264, 2412,
      2292, 2262, 2233, 2297
    ),
    
    Pixel_Y = c(
      362, 400, 504, 653, 700,
      747, 746, 762, 880, 1003,
      1033, 1151, 1178, 1294, 1324,
      1355, 1374, 1381, 1388, 1500,
      1912, 1928, 1938, 1968, 1983,
      1981, 2000, 2004, 2006, 2016,
      2019, 2016, 2050, 2060, 2057,
      2074, 2072, 2080, 2083
    )
  )
)


# =====================================================================
# 26B. CONVERT PIXEL COORDINATES TO PLOT COORDINATES
# =====================================================================

Reference_Jitter_1C.src$Reference_ECB <- pmax(
  
  0,
  
  (2081.9 - Reference_Jitter_1C.src$Pixel_Y) /
    1748.8
)

Reference_Jitter_1C.src$Offset <- (
  
  Reference_Jitter_1C.src$Pixel_X -
    
    ifelse(
      Reference_Jitter_1C.src$Group == "Control",
      975.5,
      2311.5
    )
  
) / 1336


# =====================================================================
# 26C. PRESERVE ORIGINAL FIGURE 1C
# =====================================================================

stopifnot(
  exists("Figure_1C.src")
)

Figure_1C_Original.src <- Figure_1C.src


# =====================================================================
# 26D. EXTRACT ORIGINAL PARTICIPANT-LEVEL DATA
# =====================================================================

Jitter_Data_1C.src <- as.data.frame(
  Figure_1C_Original.src$data
)

stopifnot(
  
  all(
    c(
      "SampleID",
      "Group",
      "ECB"
    ) %in% names(Jitter_Data_1C.src)
  ),
  
  nrow(Jitter_Data_1C.src) == 83L,
  
  !anyDuplicated(
    Jitter_Data_1C.src$SampleID
  ),
  
  all(
    is.finite(
      Jitter_Data_1C.src$ECB
    )
  ),
  
  identical(
    
    as.integer(
      
      table(
        
        factor(
          Jitter_Data_1C.src$Group,
          levels = c(
            "Control",
            "Diseased"
          )
        )
      )
    ),
    
    c(44L, 39L)
  ),
  
  inherits(
    Figure_1C_Original.src$layers[[2L]]$geom,
    "GeomPoint"
  )
)

Jitter_Data_1C.src$Jitter_X <- NA_real_

Jitter_Data_1C.src$Reference_ECB <- NA_real_


# =====================================================================
# 26E. MATCH REFERENCE POINT POSITIONS
# =====================================================================

for (g in c("Control", "Diseased")) {
  
  i <- which(
    
    as.character(
      Jitter_Data_1C.src$Group
    ) == g
  )
  
  i <- i[
    order(
      -Jitter_Data_1C.src$ECB[i],
      Jitter_Data_1C.src$SampleID[i]
    )
  ]
  
  ref <- Reference_Jitter_1C.src[
    Reference_Jitter_1C.src$Group == g,
    ,
    drop = FALSE
  ]
  
  ref <- ref[
    order(
      ref$Pixel_Y,
      ref$Pixel_X
    ),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    length(i) == nrow(ref)
  )
  
  Jitter_Data_1C.src$Jitter_X[i] <-
    
    match(
      g,
      c("Control", "Diseased")
    ) + ref$Offset
  
  Jitter_Data_1C.src$Reference_ECB[i] <-
    ref$Reference_ECB
}


# =====================================================================
# 26F. CREATE FIGURE 1C JITTER AUDIT TABLE
# =====================================================================

Jitter_Audit_1C.src <- Jitter_Data_1C.src[
  c(
    "SampleID",
    "Group",
    "ECB",
    "Reference_ECB",
    "Jitter_X"
  )
]

Jitter_Audit_1C.src$Absolute_Y_Error <- abs(
  
  Jitter_Audit_1C.src$ECB -
    
    Jitter_Audit_1C.src$Reference_ECB
)


# =====================================================================
# 26G. VERIFY REFERENCE COORDINATE CONCORDANCE
# =====================================================================

stopifnot(
  
  all(
    is.finite(
      Jitter_Data_1C.src$Jitter_X
    )
  )
)

if (
  
  max(
    Jitter_Audit_1C.src$Absolute_Y_Error
  ) > 0.01
  
) {
  
  stop(
    paste(
      "Reference abundance mismatch.",
      "Inspect Jitter_Audit_1C.src."
    )
  )
}


# =====================================================================
# 26H. REPLACE ONLY ORIGINAL FIGURE 1C POINT LAYER
# =====================================================================

Figure_1C_Candidate.src <- Figure_1C_Original.src

Figure_1C_Candidate.src$layers[[2L]] <-
  
  geom_point(
    
    data = Jitter_Data_1C.src,
    
    aes(
      x = Jitter_X,
      y = ECB,
      colour = Group
    ),
    
    inherit.aes = FALSE,
    
    position = "identity",
    
    size = 2.4,
    
    alpha = 0.7
  )


# =====================================================================
# 26I. VERIFY ORIGINAL AND CORRECTED FIGURE 1C POINTS
# =====================================================================

old <- ggplot_build(
  Figure_1C_Original.src
)$data[[2L]]

new <- ggplot_build(
  Figure_1C_Candidate.src
)$data[[2L]]

point_key_1C <- function(d) {
  
  sort(
    
    paste(
      d$colour,
      sprintf("%.17g", d$y)
    )
  )
}

stopifnot(
  
  nrow(old) == 83L,
  
  nrow(new) == 83L,
  
  all(is.finite(new$x)),
  
  identical(
    point_key_1C(old),
    point_key_1C(new)
  ),
  
  identical(
    Figure_1C_Candidate.src$data,
    Figure_1C_Original.src$data
  )
)


# =====================================================================
# 26J. ASSIGN FINAL CORRECTED FIGURE 1C
# =====================================================================

Figure_1C.src <- Figure_1C_Candidate.src

figure_1C <- Figure_1C.src

print(Figure_1C.src)


# =====================================================================
# =====================================================================
#
# FINAL STATISTICAL VERIFICATION
#
# Reference values used ONLY for verification.
# Independently calculated statistical results are retained.
#
# =====================================================================
# =====================================================================


# =====================================================================
# 27. VERIFY FIGURE 1A AGAINST ORIGINAL REFERENCE
# =====================================================================

Reference_Check_1A <- data.frame(
  
  Genus = eskape_genera,
  
  Calculated_OR = logistic_results$OR,
  
  Reference_OR = c(
    2.211,
    0.075,
    3.017,
    9.815,
    0.167,
    1.327,
    0.290
  ),
  
  Calculated_p = logistic_results$P_value,
  
  Reference_p_label = c(
    "0.07458",
    "0.01584",
    "0.03518",
    "<0.001",
    "0.02301",
    "0.54073",
    "0.00724"
  )
)

Reference_Check_1A$OR_match <-
  
  sprintf(
    "%.3f",
    Reference_Check_1A$Calculated_OR
  ) ==
  
  sprintf(
    "%.3f",
    Reference_Check_1A$Reference_OR
  )

Reference_Check_1A$P_match <- ifelse(
  
  Reference_Check_1A$Reference_p_label == "<0.001",
  
  Reference_Check_1A$Calculated_p < 0.001,
  
  sprintf(
    "%.5f",
    Reference_Check_1A$Calculated_p
  ) ==
    
    Reference_Check_1A$Reference_p_label
)

cat("\nFIGURE 1A REFERENCE VERIFICATION\n")

print(Reference_Check_1A)


# =====================================================================
# 28. VERIFY FIGURE 1B AGAINST ORIGINAL REFERENCE
# =====================================================================

Reference_Check_1B <- data.frame(
  
  Genus = abundance_stats$Genus,
  
  Calculated_p = sprintf(
    "%.2e",
    abundance_stats$P_value
  ),
  
  Reference_p = c(
    "4.01e-02",
    "1.79e-02",
    "2.37e-02",
    "1.51e-06",
    "2.86e-02",
    "3.57e-01",
    "2.56e-01"
  ),
  
  Calculated_FDR = sprintf(
    "%.2e",
    abundance_stats$FDR
  ),
  
  Reference_FDR = c(
    "5.61e-02",
    "5.00e-02",
    "5.00e-02",
    "1.06e-05",
    "5.00e-02",
    "3.57e-01",
    "2.99e-01"
  )
)

Reference_Check_1B$Match <- with(
  
  Reference_Check_1B,
  
  Calculated_p == Reference_p &
    
    Calculated_FDR == Reference_FDR
)

cat("\nFIGURE 1B REFERENCE VERIFICATION\n")

print(Reference_Check_1B)


# =====================================================================
# 29. VERIFY FIGURE 1C AGAINST ORIGINAL REFERENCE
# =====================================================================

Reference_Check_1C <- data.frame(
  
  W = unname(
    ECB_test$statistic
  ),
  
  P = ECB_p,
  
  Cliff_delta = ECB_cliff_delta,
  
  Match =
    
    sprintf(
      "%.6f",
      ECB_p
    ) == "0.000654" &
    
    sprintf(
      "%.2f",
      ECB_cliff_delta
    ) == "-0.44"
)

cat("\nFIGURE 1C REFERENCE VERIFICATION\n")

print(Reference_Check_1C)


# =====================================================================
# 30. CHECK OVERALL STATISTICAL CONCORDANCE
# =====================================================================

if (
  
  !all(
    Reference_Check_1A$OR_match &
    Reference_Check_1A$P_match
  ) ||
  
  !all(
    Reference_Check_1B$Match
  ) ||
  
  !Reference_Check_1C$Match
  
) {
  
  warning(
    paste(
      "Reference statistics differ;",
      "inspect the source data before publication."
    ),
    call. = FALSE
  )
}


# =====================================================================
# 31. ASSIGN FINAL FIGURE OBJECTS
# =====================================================================

Figure_1A.src <- figure_1A

Figure_1B.src <- figure_1B

Figure_1C.src <- figure_1C


# =====================================================================
# 32. DISPLAY ALL THREE FINAL FIGURES
# =====================================================================

print(Figure_1A.src)

print(Figure_1B.src)

print(Figure_1C.src)


# =====================================================================
# END OF COMPLETE CORRECTED STANDALONE SCRIPT
# =====================================================================