
# ================================================================
# COMPLETE ESKAPE ANALYSIS: FIGURES 2A, 2B AND 2C
#
# Figure 2A: PCA biplot of ESKAPE genera
# Figure 2B: Log-transformed relative-abundance violin plots
# Figure 2C: ESKAPE relative-abundance heatmap
#
# Input: ps.src
# Groups: A, B, C
# ================================================================


# ================================================================
# 1. PACKAGES
# ================================================================

required_packages <- c(
  "phyloseq",
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggrepel",
  "vegan",
  "FSA",
  "ComplexHeatmap",
  "circlize"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  install.packages(
    setdiff(missing_packages, c(
      "ComplexHeatmap"
    ))
  )
  
  if ("ComplexHeatmap" %in% missing_packages) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager")
    }
    
    BiocManager::install("ComplexHeatmap")
  }
}

suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(vegan)
  library(FSA)
  library(ComplexHeatmap)
  library(circlize)
})


# ================================================================
# 2. INPUT CHECK
# ================================================================

if (!exists("ps.src", inherits = TRUE) ||
    !inherits(ps.src, "phyloseq")) {
  stop("Load a valid phyloseq object named ps.src before running.")
}


# ================================================================
# 3. ANALYSIS SETTINGS
# ================================================================

ESKAPE_genera.src <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

group_order.src <- c(
  "A",
  "B",
  "C"
)

genus_order.src <- ESKAPE_genera.src

group_colors.src <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)

pseudocount.src <- 1e-6

arrow_scale.src <- 1.3


# ================================================================
# 4. EXTRACT OTU MATRIX
# ================================================================

otu.src <- as(
  phyloseq::otu_table(ps.src),
  "matrix"
)

if (phyloseq::taxa_are_rows(ps.src)) {
  otu.src <- t(otu.src)
}

otu.src <- as.matrix(otu.src)
storage.mode(otu.src) <- "numeric"

if (is.null(rownames(otu.src)) ||
    is.null(colnames(otu.src))) {
  stop("OTU matrix must have sample and taxon identifiers.")
}

if (anyDuplicated(rownames(otu.src)) ||
    anyDuplicated(colnames(otu.src))) {
  stop("Duplicate sample or taxon identifiers detected.")
}

if (any(!is.finite(otu.src)) ||
    any(otu.src < 0)) {
  stop("OTU matrix contains invalid or negative values.")
}


# ================================================================
# 5. EXTRACT AND ALIGN METADATA
# ================================================================

metadata.src <- base::as.data.frame(
  phyloseq::sample_data(ps.src),
  stringsAsFactors = FALSE
)

if (!"Group" %in% colnames(metadata.src)) {
  stop("The Group column is missing from sample_data(ps.src).")
}

if (is.null(rownames(metadata.src))) {
  stop("Sample IDs are missing from sample metadata.")
}

metadata.src$Sample <- rownames(metadata.src)

metadata.src$Group <- trimws(
  as.character(metadata.src$Group)
)

# Retain only groups A, B and C
valid_samples.src <- (
  !is.na(metadata.src$Group) &
    metadata.src$Group %in% group_order.src
)

metadata.src <- metadata.src[
  valid_samples.src,
  ,
  drop = FALSE
]

common_samples.src <- rownames(otu.src)[
  rownames(otu.src) %in% metadata.src$Sample
]

if (length(common_samples.src) == 0) {
  stop("No matching sample IDs between OTU matrix and metadata.")
}

otu.src <- otu.src[
  common_samples.src,
  ,
  drop = FALSE
]

metadata.src <- metadata.src[
  match(
    common_samples.src,
    metadata.src$Sample
  ),
  ,
  drop = FALSE
]

rownames(metadata.src) <- metadata.src$Sample

if (!identical(
  rownames(otu.src),
  metadata.src$Sample
)) {
  stop("OTU and metadata sample alignment failed.")
}

metadata.src$Group <- factor(
  metadata.src$Group,
  levels = group_order.src
)

if (anyNA(metadata.src$Group)) {
  stop("Unexpected or missing group labels detected.")
}

group_counts.src <- table(
  metadata.src$Group
)

cat("\nSample counts by group:\n")
print(group_counts.src)

if (any(group_counts.src < 3)) {
  stop(
    "Each group needs at least three samples for the requested PCA ellipses."
  )
}


# ================================================================
# 6. EXTRACT AND ALIGN TAXONOMY
# ================================================================

taxonomy.src <- base::as.data.frame(
  phyloseq::tax_table(ps.src),
  stringsAsFactors = FALSE
)

if (!"Genus" %in% colnames(taxonomy.src)) {
  stop("Genus column is missing from the taxonomy table.")
}

if (is.null(rownames(taxonomy.src))) {
  stop("Taxon IDs are missing from the taxonomy table.")
}

if (!all(colnames(otu.src) %in% rownames(taxonomy.src))) {
  stop("Some OTU taxon IDs are missing from taxonomy.")
}

taxonomy.src <- taxonomy.src[
  colnames(otu.src),
  ,
  drop = FALSE
]

if (!identical(
  colnames(otu.src),
  rownames(taxonomy.src)
)) {
  stop("OTU and taxonomy alignment failed.")
}

taxonomy.src$Genus <- trimws(
  as.character(taxonomy.src$Genus)
)

taxonomy.src$Genus <- sub(
  "^g__",
  "",
  taxonomy.src$Genus
)

taxonomy.src$Genus[
  is.na(taxonomy.src$Genus) |
    taxonomy.src$Genus == ""
] <- NA_character_


# ================================================================
# 7. CALCULATE TOTAL SAMPLE READS
# ================================================================

# This denominator is used for Figure 2B.
# It includes all taxa in the original phyloseq object.

sample_totals.src <- rowSums(otu.src)

if (any(!is.finite(sample_totals.src)) ||
    any(sample_totals.src <= 0)) {
  stop("One or more samples have zero or invalid total reads.")
}


# ================================================================
# 8. AGGREGATE ASVs INTO THE SEVEN ESKAPE GENERA
# ================================================================

genus_counts.src <- matrix(
  0,
  nrow = nrow(otu.src),
  ncol = length(ESKAPE_genera.src),
  dimnames = list(
    rownames(otu.src),
    ESKAPE_genera.src
  )
)

for (g in ESKAPE_genera.src) {
  
  taxa_ids.src <- rownames(taxonomy.src)[
    !is.na(taxonomy.src$Genus) &
      taxonomy.src$Genus == g
  ]
  
  taxa_ids.src <- intersect(
    taxa_ids.src,
    colnames(otu.src)
  )
  
  if (length(taxa_ids.src) > 0) {
    genus_counts.src[, g] <- rowSums(
      otu.src[
        ,
        taxa_ids.src,
        drop = FALSE
      ]
    )
  }
}

if (all(colSums(genus_counts.src) == 0)) {
  stop("No reads were found for the seven ESKAPE genera.")
}

cat("\nESKAPE genus total counts:\n")
print(colSums(genus_counts.src))


# ================================================================
# 9. CREATE COMMON SAMPLE METADATA
# ================================================================

sample_metadata.src <- data.frame(
  Sample = rownames(genus_counts.src),
  Group = metadata.src$Group,
  Total_Reads = sample_totals.src[
    rownames(genus_counts.src)
  ],
  stringsAsFactors = FALSE
)

rownames(sample_metadata.src) <- sample_metadata.src$Sample


# ################################################################
# FIGURE 2A: PCA BIPLOT
# ################################################################


# ================================================================
# 10. PREPARE ESKAPE MATRIX FOR PCA
# ================================================================

# Remove samples with zero ESKAPE abundance.
# Hellinger transformation requires a positive row total.

nonzero_samples.src <- rowSums(
  genus_counts.src
) > 0

otu_eskape_pca.src <- genus_counts.src[
  nonzero_samples.src,
  ,
  drop = FALSE
]

if (nrow(otu_eskape_pca.src) < 4) {
  stop("Insufficient nonzero samples for PCA.")
}

# Hellinger transformation
otu_eskape_hellinger.src <- sqrt(
  otu_eskape_pca.src /
    rowSums(otu_eskape_pca.src)
)

if (any(!is.finite(otu_eskape_hellinger.src))) {
  stop("Invalid values in Hellinger-transformed matrix.")
}

# Remove zero-variance genera if present
genus_variance.src <- apply(
  otu_eskape_hellinger.src,
  2,
  stats::var
)

keep_genera_pca.src <- (
  is.finite(genus_variance.src) &
    genus_variance.src > 0
)

otu_eskape_hellinger_pca.src <-
  otu_eskape_hellinger.src[
    ,
    keep_genera_pca.src,
    drop = FALSE
  ]

if (ncol(otu_eskape_hellinger_pca.src) < 2) {
  stop("At least two variable ESKAPE genera are required for PCA.")
}


# ================================================================
# 11. PCA
# ================================================================

pca_eskape.src <- stats::prcomp(
  otu_eskape_hellinger_pca.src,
  center = TRUE,
  scale. = FALSE
)

if (ncol(pca_eskape.src$x) < 2) {
  stop("PCA did not produce two principal components.")
}

pca_variance_eskape.src <- (
  pca_eskape.src$sdev^2 /
    sum(pca_eskape.src$sdev^2)
) * 100

PC1_percent_eskape.src <- round(
  pca_variance_eskape.src[1],
  2
)

PC2_percent_eskape.src <- round(
  pca_variance_eskape.src[2],
  2
)


# ================================================================
# 12. PCA SCORES
# ================================================================

pca_scores_eskape.src <- base::as.data.frame(
  pca_eskape.src$x[, 1:2, drop = FALSE]
)

pca_scores_eskape.src$Sample <- rownames(
  pca_scores_eskape.src
)

pca_scores_eskape.src <- dplyr::left_join(
  pca_scores_eskape.src,
  sample_metadata.src[
    ,
    c("Sample", "Group"),
    drop = FALSE
  ],
  by = "Sample"
)

pca_scores_eskape.src$Group <- factor(
  pca_scores_eskape.src$Group,
  levels = group_order.src
)

if (anyNA(pca_scores_eskape.src$Group)) {
  stop("PCA scores could not be matched to sample groups.")
}


# ================================================================
# 13. ENVFIT GENUS VECTORS
# ================================================================

envfit_eskape.src <- vegan::envfit(
  pca_eskape.src,
  otu_eskape_hellinger_pca.src,
  permutations = 999
)

envfit_vectors_eskape.src <- base::as.data.frame(
  vegan::scores(
    envfit_eskape.src,
    display = "vectors"
  )
)

envfit_vectors_eskape.src$Genus <- rownames(
  envfit_vectors_eskape.src
)

if (!all(c("PC1", "PC2") %in% colnames(
  envfit_vectors_eskape.src
))) {
  stop("Could not extract PC1 and PC2 genus vectors from envfit.")
}

pca_arrows_eskape.src <- envfit_vectors_eskape.src

pca_arrows_eskape.src$Arrow_PC1 <-
  pca_arrows_eskape.src$PC1 *
  arrow_scale.src

pca_arrows_eskape.src$Arrow_PC2 <-
  pca_arrows_eskape.src$PC2 *
  arrow_scale.src

pca_arrows_eskape.src$label <- paste0(
  "italic('",
  pca_arrows_eskape.src$Genus,
  "')"
)


# ================================================================
# 14. PCA BIPLOT
# ================================================================

pca_eskape_biplot.src <- ggplot(
  pca_scores_eskape.src,
  aes(
    x = PC1,
    y = PC2,
    colour = Group,
    fill = Group
  )
) +
  
  stat_ellipse(
    geom = "polygon",
    type = "t",
    level = 0.95,
    alpha = 0.15,
    linewidth = 0.7
  ) +
  
  geom_point(
    size = 1.8,
    alpha = 0.85
  ) +
  
  geom_segment(
    data = pca_arrows_eskape.src,
    aes(
      x = 0,
      y = 0,
      xend = Arrow_PC1,
      yend = Arrow_PC2
    ),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 0.5,
    arrow = grid::arrow(
      length = grid::unit(0.20, "cm"),
      type = "closed"
    )
  ) +
  
  ggrepel::geom_text_repel(
    data = pca_arrows_eskape.src,
    aes(
      x = Arrow_PC1,
      y = Arrow_PC2,
      label = label
    ),
    inherit.aes = FALSE,
    parse = TRUE,
    colour = "black",
    size = 3.5,
    box.padding = 0.4,
    point.padding = 0.2,
    min.segment.length = 0,
    segment.colour = "grey40",
    segment.linewidth = 0.3,
    max.overlaps = Inf
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.4
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.4
  ) +
  
  scale_colour_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  coord_cartesian(
    xlim = c(-1.35, 1.45),
    ylim = c(-1.50, 1.25)
  ) +
  
  labs(
    title = "PCA Biplot of ESKAPE Genera",
    x = paste0(
      "PC1 (",
      PC1_percent_eskape.src,
      "%)"
    ),
    y = paste0(
      "PC2 (",
      PC2_percent_eskape.src,
      "%)"
    ),
    colour = "Group",
    fill = "Group"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )

print(pca_eskape_biplot.src)


# ################################################################
# FIGURE 2B: LOG-TRANSFORMED RELATIVE ABUNDANCE VIOLIN PLOTS
# ################################################################


# ================================================================
# 15. RELATIVE ABUNDANCE USING TOTAL SAMPLE READS
# ================================================================

# Denominator includes ALL taxa, not just ESKAPE genera.

eskape_relative_matrix.src <- sweep(
  genus_counts.src,
  MARGIN = 1,
  STATS = sample_totals.src[
    rownames(genus_counts.src)
  ],
  FUN = "/"
)

if (any(!is.finite(eskape_relative_matrix.src))) {
  stop("Invalid whole-sample relative abundance values.")
}


# ================================================================
# 16. LONG-FORMAT DATA
# ================================================================

eskape_abundance.src <- as.data.frame(
  eskape_relative_matrix.src,
  check.names = FALSE
)

eskape_abundance.src$Sample <- rownames(
  eskape_abundance.src
)

eskape_abundance.src <- eskape_abundance.src %>%
  tidyr::pivot_longer(
    cols = all_of(ESKAPE_genera.src),
    names_to = "Genus",
    values_to = "Relative_Abundance"
  ) %>%
  dplyr::left_join(
    sample_metadata.src[
      ,
      c("Sample", "Group"),
      drop = FALSE
    ],
    by = "Sample"
  )

eskape_abundance.src$Group <- factor(
  eskape_abundance.src$Group,
  levels = group_order.src
)

eskape_abundance.src$Genus <- factor(
  eskape_abundance.src$Genus,
  levels = genus_order.src
)

# Log10 transformation
eskape_abundance.src <- eskape_abundance.src %>%
  mutate(
    Log10_RelAbundance = log10(
      Relative_Abundance + pseudocount.src
    )
  )

if (any(!is.finite(
  eskape_abundance.src$Log10_RelAbundance
))) {
  stop("Invalid log-transformed abundance values.")
}


# ================================================================
# 17. KRUSKAL-WALLIS TESTS
# ================================================================

kw_results_list.src <- lapply(
  ESKAPE_genera.src,
  function(g) {
    
    genus_data <- eskape_abundance.src %>%
      filter(Genus == g)
    
    if (n_distinct(genus_data$Group) != 3) {
      stop(
        paste(
          "All three groups are required for Kruskal-Wallis:",
          g
        )
      )
    }
    
    kw_test <- stats::kruskal.test(
      Log10_RelAbundance ~ Group,
      data = genus_data
    )
    
    data.frame(
      Genus = g,
      KW_p = kw_test$p.value
    )
  }
)

kw_results.src <- dplyr::bind_rows(
  kw_results_list.src
)

kw_results.src$FDR <- p.adjust(
  kw_results.src$KW_p,
  method = "BH"
)

kw_results.src$KW_label <- ifelse(
  kw_results.src$KW_p < 0.001,
  paste0(
    "KW p = ",
    formatC(
      kw_results.src$KW_p,
      format = "e",
      digits = 2
    )
  ),
  paste0(
    "KW p = ",
    formatC(
      kw_results.src$KW_p,
      format = "f",
      digits = 3
    )
  )
)

kw_results.src$FDR_label <- paste0(
  "FDR = ",
  formatC(
    kw_results.src$FDR,
    format = "f",
    digits = 3
  )
)

cat("\nKruskal-Wallis results:\n")
print(kw_results.src)


# ================================================================
# 18. DUNN POST-HOC TESTS
# ================================================================

# Dunn tests are used for pairwise group comparisons.
# BH-adjusted pairwise P-values are used for significance labels.

dunn_results_list.src <- lapply(
  ESKAPE_genera.src,
  function(g) {
    
    genus_data <- eskape_abundance.src %>%
      filter(Genus == g)
    
    dunn_result <- tryCatch(
      FSA::dunnTest(
        Log10_RelAbundance ~ Group,
        data = genus_data,
        method = "bh"
      )$res,
      error = function(e) NULL
    )
    
    if (is.null(dunn_result) ||
        nrow(dunn_result) == 0) {
      return(NULL)
    }
    
    dunn_result$Genus <- g
    
    dunn_result
  }
)

dunn_results.src <- dplyr::bind_rows(
  dunn_results_list.src
)

if (nrow(dunn_results.src) > 0) {
  
  dunn_results.src <- dunn_results.src %>%
    mutate(
      Significance = case_when(
        P.adj < 0.0001 ~ "****",
        P.adj < 0.001 ~ "***",
        P.adj < 0.01 ~ "**",
        P.adj < 0.05 ~ "*",
        TRUE ~ "NS"
      )
    )
  
  cat("\nDunn post-hoc results:\n")
  print(dunn_results.src)
}


# ================================================================
# 19. PREPARE PAIRWISE SIGNIFICANCE ANNOTATIONS
# ================================================================

pairwise_plot.src <- data.frame()

if (nrow(dunn_results.src) > 0) {
  
  significant_dunn.src <- dunn_results.src %>%
    filter(
      is.finite(P.adj),
      P.adj < 0.05
    )
  
  if (nrow(significant_dunn.src) > 0) {
    
    comparison_parts.src <- strsplit(
      significant_dunn.src$Comparison,
      " - ",
      fixed = TRUE
    )
    
    significant_dunn.src$group1 <- vapply(
      comparison_parts.src,
      function(x) x[1],
      character(1)
    )
    
    significant_dunn.src$group2 <- vapply(
      comparison_parts.src,
      function(x) x[2],
      character(1)
    )
    
    significant_dunn.src$x1 <- match(
      significant_dunn.src$group1,
      group_order.src
    )
    
    significant_dunn.src$x2 <- match(
      significant_dunn.src$group2,
      group_order.src
    )
    
    significant_dunn.src$Genus <- factor(
      significant_dunn.src$Genus,
      levels = genus_order.src
    )
    
    # Position significant brackets above the distributions.
    significant_dunn.src <- significant_dunn.src %>%
      group_by(Genus) %>%
      mutate(
        y_position = 11 + (row_number() - 1) * 1.5,
        label = Significance
      ) %>%
      ungroup()
    
    pairwise_plot.src <- significant_dunn.src
  }
}


# ================================================================
# 20. PREPARE KW/FDR ANNOTATIONS
# ================================================================

kw_annotation.src <- kw_results.src %>%
  mutate(
    Genus = factor(
      Genus,
      levels = genus_order.src
    ),
    x = 2,
    y_kw = 18.0,
    y_fdr = 16.0
  )


# ================================================================
# 21. FIGURE 2B VIOLIN PLOT
# ================================================================

violin_eskape.src <- ggplot(
  eskape_abundance.src,
  aes(
    x = Group,
    y = Log10_RelAbundance,
    fill = Group
  )
) +
  
  geom_violin(
    trim = TRUE,
    scale = "area",
    alpha = 0.65,
    colour = "#555555",
    linewidth = 0.5
  ) +
  
  geom_jitter(
    aes(colour = Group),
    width = 0.08,
    height = 0,
    size = 1.5,
    alpha = 0.6
  ) +
  
  # Kruskal-Wallis P-value
  geom_text(
    data = kw_annotation.src,
    aes(
      x = x,
      y = y_kw,
      label = KW_label
    ),
    inherit.aes = FALSE,
    size = 2.8,
    fontface = "bold"
  ) +
  
  # BH FDR
  geom_text(
    data = kw_annotation.src,
    aes(
      x = x,
      y = y_fdr,
      label = FDR_label
    ),
    inherit.aes = FALSE,
    size = 2.8,
    fontface = "bold"
  ) +
  
  # Pairwise Dunn significance brackets
  {
    if (nrow(pairwise_plot.src) > 0) {
      list(
        geom_segment(
          data = pairwise_plot.src,
          aes(
            x = x1,
            xend = x2,
            y = y_position,
            yend = y_position
          ),
          inherit.aes = FALSE,
          linewidth = 0.4
        ),
        geom_text(
          data = pairwise_plot.src,
          aes(
            x = (x1 + x2) / 2,
            y = y_position + 0.35,
            label = label
          ),
          inherit.aes = FALSE,
          size = 3,
          fontface = "bold"
        )
      )
    } else {
      list()
    }
  } +
  
  facet_wrap(
    ~ Genus,
    ncol = 3,
    scales = "free_y",
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_colour_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    limits = group_order.src,
    drop = FALSE
  ) +
  
  coord_cartesian(
    ylim = c(-10, 22)
  ) +
  
  labs(
    title = "Log-transformed relative abundance of ESKAPE-associated genera",
    x = "Group",
    y = expression(
      Log[10] * "(Relative abundance + " * 10^{-6} * ")"
    )
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 12
    ),
    
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.7
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 9
    ),
    
    axis.text = element_text(
      size = 9,
      colour = "black"
    ),
    
    axis.title = element_text(
      face = "bold",
      size = 10
    ),
    
    legend.position = "none",
    
    panel.spacing = grid::unit(
      0.8,
      "lines"
    )
  )

print(violin_eskape.src)


# ################################################################
# FIGURE 2C: ESKAPE RELATIVE-ABUNDANCE HEATMAP
# ################################################################


# ================================================================
# 22. NORMALISE WITHIN THE SEVEN ESKAPE GENERA
# ================================================================

# This is intentionally different from Figure 2B.
# Each sample is normalised by its total abundance across
# the seven ESKAPE genera only.

eskape_totals.src <- rowSums(
  genus_counts.src
)

heat_matrix_samples.src <- matrix(
  0,
  nrow = nrow(genus_counts.src),
  ncol = ncol(genus_counts.src),
  dimnames = dimnames(genus_counts.src)
)

nonzero_eskape.src <- eskape_totals.src > 0

heat_matrix_samples.src[
  nonzero_eskape.src,
] <- sweep(
  genus_counts.src[
    nonzero_eskape.src,
    ,
    drop = FALSE
  ],
  MARGIN = 1,
  STATS = eskape_totals.src[
    nonzero_eskape.src
  ],
  FUN = "/"
)

if (any(!is.finite(heat_matrix_samples.src))) {
  stop("Invalid values in heatmap matrix.")
}


# ================================================================
# 23. ORDER SAMPLES A -> B -> C
# ================================================================

sample_order_heat.src <- order(
  factor(
    sample_metadata.src$Group,
    levels = group_order.src
  ),
  sample_metadata.src$Sample
)

heat_matrix_samples.src <- heat_matrix_samples.src[
  sample_order_heat.src,
  ,
  drop = FALSE
]

heat_metadata.src <- sample_metadata.src[
  sample_order_heat.src,
  ,
  drop = FALSE
]

# Arrange genera in the figure order
heat_matrix_samples.src <- heat_matrix_samples.src[
  ,
  genus_order.src,
  drop = FALSE
]

# ComplexHeatmap requires rows = genera, columns = samples
heat_matrix_final.src <- t(
  heat_matrix_samples.src
)

heat_group.src <- factor(
  heat_metadata.src$Group,
  levels = group_order.src
)

if (!identical(
  colnames(heat_matrix_final.src),
  heat_metadata.src$Sample
)) {
  stop("Heatmap sample annotation alignment failed.")
}


# ================================================================
# 24. GROUP ANNOTATION
# ================================================================

top_anno.src <- ComplexHeatmap::HeatmapAnnotation(
  Group = heat_group.src,
  col = list(
    Group = group_colors.src
  ),
  annotation_name_side = "left",
  annotation_name_gp = grid::gpar(
    fontsize = 9,
    fontface = "bold"
  ),
  simple_anno_size = grid::unit(
    4,
    "mm"
  ),
  show_annotation_name = TRUE
)


# ================================================================
# 25. HEATMAP COLOUR SCALE
# ================================================================

heat_col_fun.src <- circlize::colorRamp2(
  c(
    0,
    0.2,
    0.4,
    0.6,
    0.8,
    1
  ),
  c(
    "#2166AC",
    "#67A9CF",
    "#D1E5F0",
    "#FEE090",
    "#FDAE61",
    "#D73027"
  )
)


# ================================================================
# 26. COMPLEXHEATMAP
# ================================================================

heatmap_eskape.src <- ComplexHeatmap::Heatmap(
  heat_matrix_final.src,
  
  name = "Relative\nabundance",
  
  col = heat_col_fun.src,
  
  top_annotation = top_anno.src,
  
  cluster_rows = FALSE,
  
  row_order = genus_order.src,
  
  row_names_side = "left",
  
  row_names_gp = grid::gpar(
    fontsize = 9,
    fontface = "italic"
  ),
  
  cluster_columns = FALSE,
  
  column_order = colnames(
    heat_matrix_final.src
  ),
  
  column_names_side = "bottom",
  
  column_names_rot = 90,
  
  column_names_gp = grid::gpar(
    fontsize = 6
  ),
  
  rect_gp = grid::gpar(
    col = "#17365D",
    lwd = 0.35
  ),
  
  width = grid::unit(
    ncol(heat_matrix_final.src) * 3.2,
    "mm"
  ),
  
  height = grid::unit(
    35,
    "mm"
  ),
  
  heatmap_legend_param = list(
    title = "Relative abundance",
    at = c(
      0,
      0.2,
      0.4,
      0.6,
      0.8,
      1
    ),
    labels = c(
      "0.0",
      "0.2",
      "0.4",
      "0.6",
      "0.8",
      "1.0"
    ),
    legend_height = grid::unit(
      35,
      "mm"
    )
  ),
  
  column_title = "Relative abundance of ESKAPE genera",
  
  column_title_gp = grid::gpar(
    fontsize = 12,
    fontface = "bold"
  ),
  
  show_row_dend = FALSE,
  
  show_column_dend = FALSE,
  
  use_raster = FALSE
)


# ================================================================
# 27. DISPLAY HEATMAP
# ================================================================

ComplexHeatmap::draw(
  heatmap_eskape.src,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = FALSE
)


# ################################################################
# 28. FINAL SUMMARY
# ################################################################

cat("\n============================================\n")
cat("ESKAPE FIGURES 2A, 2B AND 2C COMPLETED\n")
cat("============================================\n")

cat("\nGroup sample counts:\n")
print(group_counts.src)

cat("\nPCA variance explained:\n")
cat("PC1:", PC1_percent_eskape.src, "%\n")
cat("PC2:", PC2_percent_eskape.src, "%\n")

cat("\nKruskal-Wallis results:\n")
print(kw_results.src)

cat("\nDunn post-hoc results:\n")
print(dunn_results.src)

cat("\nHeatmap matrix dimensions:\n")
print(dim(heat_matrix_final.src))

cat("\nAll three figures have been generated.\n")
group_order.src <- c("A", "B", "C")

group_colors.src <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)

# Reference pairwise bracket positions
bracket_positions.src <- data.frame(
  group1 = c("A", "A", "B"),
  group2 = c("B", "C", "C"),
  x1 = c(1, 1, 2),
  x2 = c(2, 3, 3),
  y = c(1.13, 1.43, 1.28)
)

# ------------------------------------------------
# 2. CHECK INPUT
# ------------------------------------------------

if (!exists("eskape_abundance.src")) {
  stop(
    "eskape_abundance.src is missing. Run the ESKAPE abundance preparation first."
  )
}

required_columns.src <- c(
  "Sample",
  "Group",
  "Relative_Abundance"
)

missing_columns.src <- setdiff(
  required_columns.src,
  names(eskape_abundance.src)
)

if (length(missing_columns.src) > 0) {
  stop(
    paste(
      "Missing columns:",
      paste(missing_columns.src, collapse = ", ")
    )
  )
}

# ------------------------------------------------
#  CLEAN ABUNDANCE DATA
# ------------------------------------------------

abundance_data_2D.src <- eskape_abundance.src %>%
  transmute(
    Sample = as.character(Sample),
    Group = as.character(Group),
    Relative_Abundance = as.numeric(Relative_Abundance)
  ) %>%
  filter(
    !is.na(Sample),
    !is.na(Group),
    Group %in% group_order.src
  )

if (nrow(abundance_data_2D.src) == 0) {
  stop("No valid ESKAPE abundance observations were found.")
}

if (any(!is.finite(
  abundance_data_2D.src$Relative_Abundance
))) {
  stop("Relative abundance contains non-finite values.")
}

if (any(abundance_data_2D.src$Relative_Abundance < 0)) {
  stop("Negative relative abundance values detected.")
}

# Check that each sample belongs to only one group
sample_group_check.src <- abundance_data_2D.src %>%
  distinct(Sample, Group)

if (anyDuplicated(sample_group_check.src$Sample)) {
  stop("A sample is assigned to more than one group.")
}

# ------------------------------------------------
#  CALCULATE TOTAL ESKAPE RELATIVE ABUNDANCE
# ------------------------------------------------

ECB_data.src <- abundance_data_2D.src %>%
  group_by(Sample, Group) %>%
  summarise(
    Total_ESKAPE_Relative_Abundance = sum(
      Relative_Abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Group = factor(
      Group,
      levels = group_order.src
    )
  )

# Check group sample counts
cat("\nSample numbers per group:\n")

print(
  table(ECB_data.src$Group)
)

if (!all(group_order.src %in%
         as.character(unique(ECB_data.src$Group)))) {
  stop("One or more groups are missing.")
}

if (any(table(ECB_data.src$Group) < 2)) {
  stop("At least two samples per group are required.")
}

# ------------------------------------------------
# 5. OVERALL KRUSKAL-WALLIS TEST
# ------------------------------------------------

KW_test_2D.src <- stats::kruskal.test(
  Total_ESKAPE_Relative_Abundance ~ Group,
  data = ECB_data.src
)

KW_p_2D.src <- KW_test_2D.src$p.value

cat("\nOverall Kruskal-Wallis test:\n")
print(KW_test_2D.src)

# ------------------------------------------------
# 6. PAIRWISE WILCOXON TESTS
# BH ADJUSTMENT ACROSS THE THREE COMPARISONS
# ------------------------------------------------

pairwise_combinations.src <- list(
  c("A", "B"),
  c("A", "C"),
  c("B", "C")
)

pairwise_results_2D.src <- lapply(
  pairwise_combinations.src,
  function(comparison) {
    
    dat <- ECB_data.src %>%
      filter(
        Group %in% comparison
      )
    
    test_result <- stats::wilcox.test(
      Total_ESKAPE_Relative_Abundance ~ Group,
      data = dat,
      exact = FALSE
    )
    
    data.frame(
      group1 = comparison[1],
      group2 = comparison[2],
      P_raw = test_result$p.value
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    P_adj = p.adjust(
      P_raw,
      method = "BH"
    )
  )

cat("\nPairwise Wilcoxon tests with BH adjustment:\n")
print(pairwise_results_2D.src)

# ------------------------------------------------
# 7. FORMAT P-VALUE LABELS
# ------------------------------------------------

format_p_2D.src <- function(p) {
  if (is.na(p)) {
    return("p = NA")
  }
  
  paste0(
    "p = ",
    formatC(
      p,
      format = "f",
      digits = 5
    )
  )
}

KW_label_2D.src <- paste0(
  "Kruskal-Wallis p = ",
  formatC(
    KW_p_2D.src,
    format = "f",
    digits = 5
  )
)

pairwise_results_2D.src <- pairwise_results_2D.src %>%
  left_join(
    bracket_positions.src,
    by = c("group1", "group2")
  ) %>%
  mutate(
    P_label = vapply(
      P_adj,
      format_p_2D.src,
      character(1)
    ),
    label_y = y + 0.025
  )

# ------------------------------------------------
# 8. CHECK RESULTS AGAINST REFERENCE PDF
# ------------------------------------------------

reference_stats.src <- data.frame(
  Comparison = c(
    "A vs B",
    "A vs C",
    "B vs C"
  ),
  Reference_P = c(
    0.29292,
    0.00826,
    0.05070
  )
)

comparison_check.src <- pairwise_results_2D.src %>%
  mutate(
    Comparison = paste(
      group1,
      "vs",
      group2
    )
  ) %>%
  select(
    Comparison,
    Calculated_P = P_adj
  ) %>%
  left_join(
    reference_stats.src,
    by = "Comparison"
  ) %>%
  mutate(
    Difference = Calculated_P - Reference_P
  )

cat("\nComparison with Figure 2D reference values:\n")
print(comparison_check.src)

if (any(
  abs(comparison_check.src$Difference) > 0.00001,
  na.rm = TRUE
)) {
  warning(
    paste(
      "Calculated pairwise p-values differ from the reference PDF.",
      "Check the original statistical test and abundance data."
    )
  )
}

if (abs(KW_p_2D.src - 0.00489) > 0.00001) {
  warning(
    paste(
      "Calculated Kruskal-Wallis p-value differs from the reference value 0.00489.",
      "Check the sample-level abundance data."
    )
  )
}

# ------------------------------------------------
#  CREATE FIGURE 2D
# ------------------------------------------------

figure_2D.src <- ggplot(
  ECB_data.src,
  aes(
    x = Group,
    y = Total_ESKAPE_Relative_Abundance,
    fill = Group
  )
) +
  
  # Boxplots
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 1,
    colour = "black",
    linewidth = 0.65
  ) +
  
  # Individual sample observations
  geom_jitter(
    aes(
      colour = Group
    ),
    width = 0.08,
    height = 0,
    size = 2,
    alpha = 0.85
  ) +
  
  # Overall Kruskal-Wallis annotation
  annotate(
    "text",
    x = 2,
    y = 1.63,
    label = KW_label_2D.src,
    size = 4,
    fontface = "bold"
  ) +
  
  # Pairwise comparison brackets
  geom_segment(
    data = pairwise_results_2D.src,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +
  
  geom_segment(
    data = pairwise_results_2D.src,
    aes(
      x = x1,
      xend = x1,
      y = y - 0.025,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +
  
  geom_segment(
    data = pairwise_results_2D.src,
    aes(
      x = x2,
      xend = x2,
      y = y - 0.025,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    colour = "black"
  ) +
  
  # Pairwise p-value labels
  geom_text(
    data = pairwise_results_2D.src,
    aes(
      x = (x1 + x2) / 2,
      y = label_y,
      label = P_label
    ),
    inherit.aes = FALSE,
    size = 3.5,
    colour = "black"
  ) +
  
  # Preserve reference colours
  scale_fill_manual(
    values = group_colors.src,
    limits = group_order.src
  ) +
  
  scale_colour_manual(
    values = group_colors.src,
    limits = group_order.src
  ) +
  
  scale_x_discrete(
    limits = group_order.src
  ) +
  
  # Preserve reference y-axis range and breaks
  scale_y_continuous(
    breaks = seq(0, 2, by = 0.5),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  coord_cartesian(
    ylim = c(-0.08, 2.22),
    clip = "off"
  ) +
  
  labs(
    x = "Group",
    y = "Total ESKAPE relative abundance"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    axis.title = element_text(
      colour = "black",
      size = 12
    ),
    axis.text = element_text(
      colour = "black",
      size = 11
    ),
    axis.line = element_line(
      colour = "black",
      linewidth = 0.6
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.6
    ),
    legend.position = "none",
    plot.margin = margin(
      10, 10, 10, 10
    )
  )

# ------------------------------------------------
#DISPLAY FIGURE
# ------------------------------------------------

print(figure_2D.src)

# ---------------------------------------------
#DISPLAY FINAL STATISTICS
# ------------------------------------------------

cat("\nFIGURE 2D: FINAL SAMPLE-LEVEL DATA\n")
print(ECB_data.src)

cat("\nFIGURE 2D: OVERALL TEST\n")
print(KW_test_2D.src)

cat("\nFIGURE 2D: PAIRWISE TESTS\n")
print(pairwise_results_2D.src)

