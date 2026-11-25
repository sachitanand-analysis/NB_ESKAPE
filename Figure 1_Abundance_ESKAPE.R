
# ================================================================
# COMPLETE ESKAPE ANALYSIS: FIGURES 1A, 1B AND 1C
# Study groups: Control vs Diseased
# Input phyloseq object: ps_new.src
# ================================================================


# ================================================================
# 1. LOAD REQUIRED PACKAGES
# ================================================================

required_packages <- c(
  "phyloseq",
  "dplyr",
  "ggplot2",
  "logistf"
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
  install.packages(missing_packages)
}

library(phyloseq)
library(dplyr)
library(ggplot2)

if (!requireNamespace("logistf", quietly = TRUE)) {
  stop("The logistf package is required.")
}


# ================================================================
# 2. DEFINE ANALYSIS SETTINGS
# ================================================================

eskape_genera <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

group_colors <- c(
  "Control" = "#8DB4F0",
  "Diseased" = "#F28C8C"
)

ECB_colors <- c(
  "Control" = "#59BFC1",
  "Diseased" = "#F5A09B"
)

forest_colour <- "#A66F3F"

pseudocount <- 1e-6


# ================================================================
# 3. CHECK PHYLOSEQ OBJECT
# ================================================================

if (!exists("ps_new.src", inherits = TRUE) ||
    !inherits(ps_new.src, "phyloseq")) {
  stop("A valid phyloseq object named ps_new.src is required.")
}


# ================================================================
# 4. EXTRACT OTU MATRIX
# ================================================================

otu <- as(
  phyloseq::otu_table(ps_new.src),
  "matrix"
)

# Convert to samples x taxa
if (phyloseq::taxa_are_rows(ps_new.src)) {
  otu <- t(otu)
}

otu <- as.matrix(otu)
storage.mode(otu) <- "numeric"

if (is.null(rownames(otu)) ||
    is.null(colnames(otu)) ||
    anyDuplicated(rownames(otu)) ||
    anyDuplicated(colnames(otu))) {
  stop("OTU matrix must have unique sample and taxon IDs.")
}

if (any(!is.finite(otu)) || any(otu < 0)) {
  stop("OTU matrix contains invalid or negative abundance values.")
}


# ================================================================
# 5. EXTRACT AND PREPARE SAMPLE METADATA
# ================================================================

metadata <- as(
  phyloseq::sample_data(ps_new.src),
  "data.frame"
)

metadata <- base::as.data.frame(
  metadata,
  stringsAsFactors = FALSE
)

if (!"Group" %in% names(metadata)) {
  stop("Group column is missing from sample metadata.")
}

if (is.null(rownames(metadata))) {
  stop("Sample IDs are missing from metadata.")
}

metadata$Group <- trimws(
  as.character(metadata$Group)
)

# Standardize group labels
metadata$Group[
  !is.na(metadata$Group) &
    metadata$Group == "Controls"
] <- "Control"

# Retain only Control and Diseased
valid_samples <- !is.na(metadata$Group) &
  metadata$Group %in% c("Control", "Diseased")

metadata <- metadata[
  valid_samples,
  ,
  drop = FALSE
]

# Align samples between OTU and metadata
common_samples <- rownames(otu)[
  rownames(otu) %in% rownames(metadata)
]

if (length(common_samples) == 0) {
  stop("No matching sample IDs between OTU matrix and metadata.")
}

otu <- otu[
  common_samples,
  ,
  drop = FALSE
]

metadata <- metadata[
  common_samples,
  ,
  drop = FALSE
]

if (!identical(rownames(otu), rownames(metadata))) {
  stop("Sample alignment failed.")
}

metadata$Group <- factor(
  metadata$Group,
  levels = c("Control", "Diseased")
)

if (anyNA(metadata$Group)) {
  stop("Missing or unexpected group values remain.")
}

group_counts <- table(metadata$Group)

cat("\n========================================\n")
cat("SAMPLE COUNTS\n")
cat("========================================\n")
print(group_counts)

if (any(group_counts < 2)) {
  stop("Both groups must contain at least two samples.")
}


# ================================================================
# 6. CALCULATE TOTAL READS PER SAMPLE
# ================================================================

# Denominator includes ALL taxa in ps_new.src.
# Calculate before restricting the matrix to ESKAPE genera.

sample_totals <- rowSums(otu)

if (any(!is.finite(sample_totals)) ||
    any(sample_totals <= 0)) {
  stop("One or more samples have zero or invalid total reads.")
}


# ================================================================
# 7. EXTRACT AND ALIGN TAXONOMY
# ================================================================

taxonomy <- as(
  phyloseq::tax_table(ps_new.src),
  "matrix"
)

taxonomy <- as.data.frame(
  taxonomy,
  stringsAsFactors = FALSE
)

if (!"Genus" %in% names(taxonomy)) {
  stop("Genus column is missing from taxonomy.")
}

if (!all(colnames(otu) %in% rownames(taxonomy))) {
  stop("Some OTU taxon IDs are missing from taxonomy.")
}

taxonomy <- taxonomy[
  colnames(otu),
  ,
  drop = FALSE
]

if (!identical(colnames(otu), rownames(taxonomy))) {
  stop("Taxonomy and OTU matrix alignment failed.")
}

# Clean genus names
taxonomy$Genus <- trimws(
  as.character(taxonomy$Genus)
)

taxonomy$Genus <- sub(
  "^g__",
  "",
  taxonomy$Genus
)

taxonomy$Genus[
  is.na(taxonomy$Genus) |
    taxonomy$Genus == ""
] <- NA_character_


# ================================================================
# 8. AGGREGATE ASVs INTO ESKAPE GENERA
# ================================================================

# Rows = taxa; columns = samples
taxa_abundance <- t(otu)

genus_annotation <- taxonomy[
  rownames(taxa_abundance),
  "Genus"
]

valid_taxa <- !is.na(genus_annotation) &
  genus_annotation %in% eskape_genera

if (!any(valid_taxa)) {
  stop("No ESKAPE genera were found in the taxonomy table.")
}

taxa_abundance <- taxa_abundance[
  valid_taxa,
  ,
  drop = FALSE
]

genus_annotation <- genus_annotation[valid_taxa]

# Aggregate ASV abundances by genus
genus_counts <- rowsum(
  taxa_abundance,
  group = genus_annotation,
  reorder = FALSE
)

# Convert to samples x genera
genus_counts <- t(genus_counts)

# Complete the matrix with all seven genera
complete_genus_counts <- matrix(
  0,
  nrow = nrow(otu),
  ncol = length(eskape_genera),
  dimnames = list(
    rownames(otu),
    eskape_genera
  )
)

available_genera <- intersect(
  colnames(genus_counts),
  eskape_genera
)

complete_genus_counts[
  ,
  available_genera
] <- genus_counts[
  ,
  available_genera,
  drop = FALSE
]

genus_counts <- complete_genus_counts

cat("\n========================================\n")
cat("GENUS ABUNDANCE MATRIX\n")
cat("========================================\n")
print(dim(genus_counts))


# ================================================================
# 9. CREATE COMMON LONG-FORMAT DATASET
# ================================================================

abundance_long <- expand.grid(
  SampleID = rownames(genus_counts),
  Genus = eskape_genera,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

sample_index <- match(
  abundance_long$SampleID,
  rownames(genus_counts)
)

genus_index <- match(
  abundance_long$Genus,
  colnames(genus_counts)
)

# Absolute genus abundance
abundance_long$Abundance <- genus_counts[
  cbind(sample_index, genus_index)
]

# Total reads from all taxa
abundance_long$Total_Reads <- sample_totals[
  match(
    abundance_long$SampleID,
    names(sample_totals)
  )
]

# Attach group information
abundance_long$Group <- metadata$Group[
  match(
    abundance_long$SampleID,
    rownames(metadata)
  )
]

# Presence/absence
abundance_long$Presence <- as.integer(
  abundance_long$Abundance > 0
)

# Relative abundance
abundance_long$Relative_Abundance <-
  abundance_long$Abundance /
  abundance_long$Total_Reads

# Log-transformed relative abundance
abundance_long$Log10_Relative_Abundance <- log10(
  abundance_long$Relative_Abundance + pseudocount
)

# Set factor order
abundance_long$Genus <- factor(
  abundance_long$Genus,
  levels = eskape_genera
)

abundance_long$Group <- factor(
  abundance_long$Group,
  levels = c("Control", "Diseased")
)

# Validate common dataset
if (anyNA(abundance_long$Abundance) ||
    anyNA(abundance_long$Relative_Abundance) ||
    anyNA(abundance_long$Log10_Relative_Abundance) ||
    anyNA(abundance_long$Presence) ||
    anyNA(abundance_long$Group) ||
    any(!is.finite(abundance_long$Relative_Abundance))) {
  stop("Invalid or missing values detected in abundance_long.")
}

if (anyDuplicated(
  abundance_long[c("SampleID", "Genus")]
)) {
  stop("Duplicate SampleID-Genus combinations detected.")
}

cat("\n========================================\n")
cat("COMMON DATASET CHECK\n")
cat("========================================\n")

print(dim(abundance_long))

print(
  table(
    abundance_long$Genus,
    abundance_long$Group
  )
)


# ################################################################
# FIGURE 1A: ESKAPE GENUS PRESENCE/ABSENCE FOREST PLOT
# ################################################################


# ================================================================
# 10. LOGISTIC REGRESSION FUNCTION
# ================================================================

calculate_logistic <- function(dat) {
  
  dat <- base::as.data.frame(dat)
  
  dat$Group <- factor(
    dat$Group,
    levels = c("Control", "Diseased")
  )
  
  dat$Presence <- as.integer(dat$Presence)
  
  tab <- table(
    dat$Group,
    factor(dat$Presence, levels = c(0, 1))
  )
  
  if (any(rowSums(tab) == 0)) {
    stop("Missing group observations in a genus-specific model.")
  }
  
  if (any(colSums(tab) == 0)) {
    stop("No presence/absence variation in a genus-specific model.")
  }
  
  # --------------------------------------------------------------
  # 10A. ORDINARY LOGISTIC REGRESSION
  # --------------------------------------------------------------
  
  model_warnings <- character(0)
  
  ordinary_model <- tryCatch(
    withCallingHandlers(
      stats::glm(
        Presence ~ Group,
        data = dat,
        family = stats::binomial(link = "logit")
      ),
      warning = function(w) {
        model_warnings <<- c(
          model_warnings,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
  
  ordinary_valid <- FALSE
  
  if (!is.null(ordinary_model) &&
      isTRUE(ordinary_model$converged)) {
    
    beta <- unname(
      stats::coef(ordinary_model)["GroupDiseased"]
    )
    
    variance_matrix <- tryCatch(
      stats::vcov(ordinary_model),
      error = function(e) NULL
    )
    
    if (!is.null(variance_matrix) &&
        "GroupDiseased" %in% rownames(variance_matrix) &&
        "GroupDiseased" %in% colnames(variance_matrix)) {
      
      se <- sqrt(
        variance_matrix[
          "GroupDiseased",
          "GroupDiseased"
        ]
      )
      
      p <- unname(
        summary(ordinary_model)$coefficients[
          "GroupDiseased",
          "Pr(>|z|)"
        ]
      )
      
      ordinary_values <- c(
        exp(beta),
        exp(beta - 1.96 * se),
        exp(beta + 1.96 * se),
        p,
        se
      )
      
      separation_warning <- any(
        grepl(
          paste(
            "fitted probabilities numerically 0 or 1",
            "algorithm did not converge",
            "did not converge",
            sep = "|"
          ),
          model_warnings,
          ignore.case = TRUE
        )
      )
      
      ordinary_valid <- (
        all(is.finite(ordinary_values)) &&
          all(ordinary_values[1:3] > 0) &&
          se > 0 &&
          p >= 0 &&
          p <= 1 &&
          !separation_warning
      )
    }
  }
  
  if (ordinary_valid) {
    return(data.frame(
      OR = exp(beta),
      CI_low = exp(beta - 1.96 * se),
      CI_high = exp(beta + 1.96 * se),
      P_value = p,
      Model_Status = "Ordinary logistic regression"
    ))
  }
  
  # --------------------------------------------------------------
  # 10B. FIRTH PENALISED LOGISTIC REGRESSION
  # --------------------------------------------------------------
  
  # Do not index the Firth variance matrix.
  # Extract coefficient, profile CI and P-value directly.
  
  firth_model <- tryCatch(
    logistf::logistf(
      Presence ~ Group,
      data = dat,
      pl = TRUE
    ),
    error = function(e) NULL
  )
  
  if (is.null(firth_model)) {
    stop("Firth logistic regression failed for a genus.")
  }
  
  coefficients <- firth_model$coefficients
  
  coefficient_index <- match(
    "GroupDiseased",
    names(coefficients)
  )
  
  if (is.na(coefficient_index)) {
    stop("GroupDiseased coefficient not found in Firth model.")
  }
  
  beta_firth <- unname(
    coefficients[coefficient_index]
  )
  
  ci_lower <- firth_model$ci.lower
  ci_upper <- firth_model$ci.upper
  p_values <- firth_model$prob
  
  if (is.null(ci_lower) ||
      is.null(ci_upper) ||
      is.null(p_values) ||
      length(ci_lower) < coefficient_index ||
      length(ci_upper) < coefficient_index ||
      length(p_values) < coefficient_index) {
    stop("Incomplete Firth confidence interval or P-value output.")
  }
  
  # Confidence limits are on the log-odds scale
  OR_firth <- exp(beta_firth)
  
  CI_low_firth <- exp(
    unname(ci_lower[coefficient_index])
  )
  
  CI_high_firth <- exp(
    unname(ci_upper[coefficient_index])
  )
  
  p_firth <- unname(
    p_values[coefficient_index]
  )
  
  firth_values <- c(
    OR_firth,
    CI_low_firth,
    CI_high_firth,
    p_firth
  )
  
  if (!all(is.finite(firth_values)) ||
      any(firth_values[1:3] <= 0) ||
      CI_low_firth >= CI_high_firth ||
      p_firth < 0 ||
      p_firth > 1) {
    stop("Firth regression returned invalid estimates.")
  }
  
  data.frame(
    OR = OR_firth,
    CI_low = CI_low_firth,
    CI_high = CI_high_firth,
    P_value = p_firth,
    Model_Status = "Firth penalised logistic regression"
  )
}


# ================================================================
# 11. FIT LOGISTIC REGRESSION FOR SEVEN GENERA
# ================================================================

genus_results_list <- lapply(
  eskape_genera,
  function(g) {
    
    genus_data <- abundance_long[
      as.character(abundance_long$Genus) == g,
      ,
      drop = FALSE
    ]
    
    result <- calculate_logistic(genus_data)
    
    result$Genus <- g
    
    result
  }
)

logistic_results <- do.call(
  rbind,
  genus_results_list
)

rownames(logistic_results) <- NULL

logistic_results$Genus <- factor(
  logistic_results$Genus,
  levels = eskape_genera
)


# ================================================================
# 12. FDR CORRECTION FOR FIGURE 1A
# ================================================================

logistic_results$FDR <- p.adjust(
  logistic_results$P_value,
  method = "BH"
)

logistic_results$Significance <- ifelse(
  logistic_results$FDR < 0.001, "***",
  ifelse(
    logistic_results$FDR < 0.01, "**",
    ifelse(
      logistic_results$FDR < 0.05, "*",
      "NS"
    )
  )
)

logistic_results$OR_label <- paste0(
  "OR = ",
  formatC(
    logistic_results$OR,
    format = "f",
    digits = 3
  )
)

logistic_results$P_label <- ifelse(
  logistic_results$P_value < 0.001,
  "P < 0.001",
  paste0(
    "P = ",
    formatC(
      logistic_results$P_value,
      format = "f",
      digits = 5
    )
  )
)

cat("\n========================================\n")
cat("FIGURE 1A: LOGISTIC REGRESSION RESULTS\n")
cat("========================================\n")

print(logistic_results, row.names = FALSE)


# ================================================================
# 13. FIGURE 1A FOREST PLOT
# ================================================================

plot_data_1A <- logistic_results[
  is.finite(logistic_results$OR) &
    is.finite(logistic_results$CI_low) &
    is.finite(logistic_results$CI_high) &
    logistic_results$OR > 0 &
    logistic_results$CI_low > 0 &
    logistic_results$CI_high > 0,
  ,
  drop = FALSE
]

if (nrow(plot_data_1A) != length(eskape_genera)) {
  stop("Figure 1A cannot be plotted: one or more genera have invalid estimates.")
}

plot_data_1A$Genus <- factor(
  as.character(plot_data_1A$Genus),
  levels = eskape_genera
)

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
    linewidth = 0.7,
    colour = "grey40"
  ) +
  
  geom_errorbar(
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    orientation = "y",
    width = 0.18,
    linewidth = 0.8,
    colour = forest_colour
  ) +
  
  geom_point(
    size = 3.5,
    shape = 21,
    fill = "#B87333",
    colour = "#663300",
    stroke = 0.7
  ) +
  
  geom_text(
    aes(label = OR_label),
    nudge_y = 0.22,
    size = 3.2,
    colour = "black"
  ) +
  
  geom_text(
    aes(label = P_label),
    nudge_y = -0.23,
    size = 3.0,
    colour = "black"
  ) +
  
  scale_x_log10(
    breaks = c(
      0.001, 0.01, 0.1, 1, 10, 100
    )
  ) +
  
  scale_y_discrete(
    limits = rev(eskape_genera)
  ) +
  
  labs(
    title = "Association of ESKAPE Genera with Disease Status",
    x = "Odds Ratio (95% Confidence Interval)",
    y = NULL
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 11
    ),
    
    axis.text = element_text(
      colour = "black",
      size = 10
    ),
    
    axis.text.y = element_text(
      face = "italic"
    ),
    
    axis.line = element_line(
      linewidth = 0.6
    ),
    
    axis.ticks = element_line(
      linewidth = 0.6
    ),
    
    plot.margin = margin(
      12, 25, 12, 12
    )
  )

print(figure_1A)


# ################################################################
# FIGURE 1B: ESKAPE RELATIVE ABUNDANCE VIOLIN PLOT
# ################################################################


# ================================================================
# 14. WILCOXON TEST FOR EACH GENUS
# ================================================================

wilcox_results <- lapply(
  eskape_genera,
  function(g) {
    
    genus_data <- abundance_long[
      as.character(abundance_long$Genus) == g,
      ,
      drop = FALSE
    ]
    
    control_values <- genus_data$Relative_Abundance[
      genus_data$Group == "Control"
    ]
    
    diseased_values <- genus_data$Relative_Abundance[
      genus_data$Group == "Diseased"
    ]
    
    control_values <- control_values[
      is.finite(control_values)
    ]
    
    diseased_values <- diseased_values[
      is.finite(diseased_values)
    ]
    
    if (length(control_values) < 2 ||
        length(diseased_values) < 2) {
      p_value <- NA_real_
      
    } else if (
      length(unique(c(control_values, diseased_values))) == 1
    ) {
      p_value <- 1
      
    } else {
      p_value <- tryCatch(
        stats::wilcox.test(
          control_values,
          diseased_values,
          exact = FALSE,
          correct = TRUE
        )$p.value,
        error = function(e) NA_real_
      )
    }
    
    data.frame(
      Genus = g,
      Control_Median = median(control_values),
      Diseased_Median = median(diseased_values),
      P_value = p_value
    )
  }
)

abundance_stats <- do.call(
  rbind,
  wilcox_results
)

rownames(abundance_stats) <- NULL


# ================================================================
# 15. BH-FDR CORRECTION FOR FIGURE 1B
# ================================================================

abundance_stats$FDR <- p.adjust(
  abundance_stats$P_value,
  method = "BH"
)

abundance_stats$Significance <- ifelse(
  is.na(abundance_stats$FDR),
  NA_character_,
  ifelse(
    abundance_stats$FDR <= 0.0001, "****",
    ifelse(
      abundance_stats$FDR <= 0.001, "***",
      ifelse(
        abundance_stats$FDR <= 0.01, "**",
        ifelse(
          abundance_stats$FDR <= 0.05 + 1e-10,
          "*",
          ""
        )
      )
    )
  )
)

abundance_stats$P_label <- ifelse(
  is.na(abundance_stats$P_value),
  "Wilcoxon p = NA",
  paste0(
    "Wilcoxon p = ",
    formatC(
      abundance_stats$P_value,
      format = "e",
      digits = 2
    )
  )
)

abundance_stats$FDR_label <- ifelse(
  is.na(abundance_stats$FDR),
  "FDR = NA",
  paste0(
    "FDR = ",
    formatC(
      abundance_stats$FDR,
      format = "e",
      digits = 2
    )
  )
)

cat("\n========================================\n")
cat("FIGURE 1B: RELATIVE ABUNDANCE STATISTICS\n")
cat("========================================\n")

print(abundance_stats, row.names = FALSE)


# ================================================================
# 16. FIGURE 1B ANNOTATION DATA
# ================================================================

annotation_data_1B <- abundance_stats

annotation_data_1B$Genus <- factor(
  annotation_data_1B$Genus,
  levels = eskape_genera
)

annotation_data_1B$bracket_y <- 6.8
annotation_data_1B$bracket_bottom <- 6.2
annotation_data_1B$p_y <- 10.8
annotation_data_1B$fdr_y <- 9.4
annotation_data_1B$star_y <- 6.5


# ================================================================
# 17. FIGURE 1B VIOLIN PLOT
# ================================================================

figure_1B <- ggplot(
  abundance_long,
  aes(
    x = Group,
    y = Log10_Relative_Abundance,
    fill = Group
  )
) +
  
  geom_violin(
    trim = FALSE,
    scale = "area",
    width = 0.85,
    alpha = 0.75,
    colour = "grey35",
    linewidth = 0.45
  ) +
  
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.85,
    linewidth = 0.4,
    colour = "grey30"
  ) +
  
  geom_jitter(
    aes(colour = Group),
    width = 0.10,
    height = 0,
    size = 1.5,
    alpha = 0.75
  ) +
  
  geom_text(
    data = annotation_data_1B,
    aes(
      x = 1.5,
      y = p_y,
      label = P_label
    ),
    inherit.aes = FALSE,
    size = 2.8,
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
    size = 2.8,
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
    linewidth = 0.4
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
    linewidth = 0.4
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
    linewidth = 0.4
  ) +
  
  geom_text(
    data = annotation_data_1B,
    aes(
      x = 1.5,
      y = star_y,
      label = Significance
    ),
    inherit.aes = FALSE,
    size = 3.2,
    fontface = "bold"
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
    limits = c("Control", "Diseased"),
    drop = FALSE
  ) +
  
  scale_y_continuous(
    breaks = c(-10, 0, 10, 20),
    expand = expansion(mult = c(0, 0))
  ) +
  
  coord_cartesian(
    ylim = c(-10, 22),
    clip = "on"
  ) +
  
  labs(
    x = NULL,
    y = expression(
      Log[10] * "(Relative abundance + " * 10^{-6} * ")"
    )
  ) +
  
  theme_classic(base_size = 11) +
  
  theme(
    strip.background = element_rect(
      fill = "grey95",
      colour = "black",
      linewidth = 0.6
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 9.5,
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 9,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 10
    ),
    
    axis.title.x = element_blank(),
    
    legend.position = "bottom",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 9
    ),
    
    panel.spacing = grid::unit(
      0.8,
      "lines"
    ),
    
    aspect.ratio = 0.72,
    
    plot.margin = margin(
      8, 8, 8, 8
    )
  )

print(figure_1B)


# ################################################################
# FIGURE 1C: ESKAPE COLONISATION BURDEN
# ################################################################


# ================================================================
# 18. CALCULATE ECB PER SAMPLE
# ================================================================

# ECB = sum of relative abundances of the seven ESKAPE genera
# for each sample.

ECB_data <- abundance_long %>%
  group_by(SampleID, Group) %>%
  summarise(
    ECB = sum(Relative_Abundance),
    .groups = "drop"
  )

ECB_data$Group <- factor(
  ECB_data$Group,
  levels = c("Control", "Diseased")
)

if (anyNA(ECB_data$ECB) ||
    any(!is.finite(ECB_data$ECB)) ||
    anyNA(ECB_data$Group)) {
  stop("Invalid ECB values or group labels detected.")
}

if (any(ECB_data$ECB < 0 |
        ECB_data$ECB > 1 + 1e-8)) {
  stop("ECB values are outside the expected 0-1 range.")
}

cat("\n========================================\n")
cat("FIGURE 1C: ECB SAMPLE COUNTS\n")
cat("========================================\n")

print(table(ECB_data$Group))


# ================================================================
# 19. ECB DESCRIPTIVE STATISTICS
# ================================================================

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

cat("\nECB descriptive statistics:\n")
print(ECB_summary)


# ================================================================
# 20. WILCOXON RANK-SUM TEST FOR ECB
# ================================================================

ECB_test <- stats::wilcox.test(
  ECB ~ Group,
  data = ECB_data,
  exact = FALSE,
  correct = TRUE
)

ECB_p <- ECB_test$p.value

ECB_p_label <- if (ECB_p < 0.001) {
  paste0(
    "Wilcoxon p = ",
    formatC(
      ECB_p,
      format = "f",
      digits = 6
    )
  )
} else {
  paste0(
    "Wilcoxon p = ",
    formatC(
      ECB_p,
      format = "f",
      digits = 4
    )
  )
}


# ================================================================
# 21. CALCULATE CLIFF'S DELTA
# ================================================================

control_ECB <- ECB_data$ECB[
  ECB_data$Group == "Control"
]

diseased_ECB <- ECB_data$ECB[
  ECB_data$Group == "Diseased"
]

if (length(control_ECB) < 2 ||
    length(diseased_ECB) < 2) {
  stop("Insufficient observations for Cliff's delta.")
}

# Direction: Control minus Diseased
# Negative delta indicates higher ECB in Diseased.

pairwise_comparison <- outer(
  control_ECB,
  diseased_ECB,
  FUN = "-"
)

ECB_cliff_delta <- (
  sum(pairwise_comparison > 0) -
    sum(pairwise_comparison < 0)
) / length(pairwise_comparison)

ECB_cliff_label <- paste0(
  "Cliff's \u03b4 = ",
  formatC(
    ECB_cliff_delta,
    format = "f",
    digits = 2
  )
)

cat("\n========================================\n")
cat("FIGURE 1C: ECB STATISTICAL RESULTS\n")
cat("========================================\n")

print(ECB_test)

cat("Wilcoxon P-value:", ECB_p, "\n")
cat("Cliff's delta:", ECB_cliff_delta, "\n")


# ================================================================
# 22. FIGURE 1C ANNOTATION
# ================================================================

ECB_annotation <- data.frame(
  x = 1.5,
  y = 1.13,
  label = paste(
    ECB_p_label,
    ECB_cliff_label,
    sep = "\n"
  )
)


# ================================================================
# 23. FIGURE 1C BOXPLOT
# ================================================================

figure_1C <- ggplot(
  ECB_data,
  aes(
    x = Group,
    y = ECB,
    fill = Group
  )
) +
  
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.95,
    colour = "grey30",
    linewidth = 0.55
  ) +
  
  geom_jitter(
    aes(colour = Group),
    width = 0.12,
    height = 0,
    size = 2,
    alpha = 0.65
  ) +
  
  geom_text(
    data = ECB_annotation,
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 3.0,
    lineheight = 1.15
  ) +
  
  scale_fill_manual(
    values = ECB_colors
  ) +
  
  scale_colour_manual(
    values = ECB_colors
  ) +
  
  scale_y_continuous(
    breaks = c(0, 0.3, 0.6, 0.9),
    limits = c(0, 1.2),
    expand = expansion(mult = c(0, 0))
  ) +
  
  labs(
    title = "ESKAPE Colonisation Burden",
    x = NULL,
    y = "ESKAPE Colonisation Burden (ECB)"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 14
    ),
    
    axis.text = element_text(
      size = 10,
      colour = "black"
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 11
    ),
    
    axis.title.x = element_blank(),
    
    legend.position = "none",
    
    plot.margin = margin(
      12, 12, 12, 12
    )
  )

print(figure_1C)


# ################################################################
# 24. FINAL SUMMARY OF ALL THREE FIGURES
# ################################################################

cat("\n\n")
cat("====================================================\n")
cat("FINAL ESKAPE FIGURE ANALYSIS COMPLETED\n")
cat("====================================================\n")

cat("\nFigure 1A: Logistic regression results\n")
print(
  logistic_results[
    ,
    c(
      "Genus",
      "OR",
      "CI_low",
      "CI_high",
      "P_value",
      "FDR",
      "Model_Status"
    )
  ],
  row.names = FALSE
)

cat("\nFigure 1B: Relative abundance results\n")
print(
  abundance_stats[
    ,
    c(
      "Genus",
      "Control_Median",
      "Diseased_Median",
      "P_value",
      "FDR",
      "Significance"
    )
  ],
  row.names = FALSE
)

cat("\nFigure 1C: ECB results\n")
print(ECB_summary)

cat("\nWilcoxon P-value:", ECB_p, "\n")
cat("Cliff's delta:", ECB_cliff_delta, "\n")

cat("\nAll three figures have been generated.\n")


