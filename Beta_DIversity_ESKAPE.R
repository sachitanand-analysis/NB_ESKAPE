
# ============================================================
# ESKAPE GENERA BETA DIVERSITY
# Control vs Diseased and Groups A vs B vs C
# Bray-Curtis and Jaccard
# Statistical analysis: PERMANOVA only
# ============================================================


# ============================================================
# 1. LOAD PACKAGES
# ============================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)


# ============================================================
# 2. DEFINE ESKAPE GENERA AND GROUP COLOURS
# ============================================================

ESKAPE_genera <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

colors_control_disease.beta <- c(
  "Control" = "#619CFF",
  "Diseased" = "#FE786F"
)

colors_ABC.beta <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)


# ============================================================
# 3. DEFINE BRAY-CURTIS DISTANCE FUNCTION
# ============================================================

bray_function.beta <- function(x, y) {
  
  denominator <- sum(x + y)
  
  if (denominator == 0) {
    return(0)
  }
  
  sum(abs(x - y)) / denominator
}


# ============================================================
# 4. DEFINE JACCARD DISTANCE FUNCTION
# ============================================================

jaccard_function.beta <- function(x, y) {
  
  x <- x > 0
  y <- y > 0
  
  intersection <- sum(x & y)
  union <- sum(x | y)
  
  if (union == 0) {
    return(0)
  }
  
  1 - intersection / union
}


# ============================================================
# 5. FUNCTION TO CALCULATE DISTANCE MATRIX
# ============================================================

calculate_distance_matrix.beta <- function(
    otu_matrix,
    method = c("bray", "jaccard")
) {
  
  method <- match.arg(method)
  
  n <- nrow(otu_matrix)
  
  if (n < 3) {
    stop("At least three samples are required.")
  }
  
  distance_function <- if (method == "bray") {
    bray_function.beta
  } else {
    jaccard_function.beta
  }
  
  distance_matrix <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(
      rownames(otu_matrix),
      rownames(otu_matrix)
    )
  )
  
  for (i in seq_len(n)) {
    
    for (j in seq_len(i - 1)) {
      
      distance_matrix[i, j] <- distance_function(
        otu_matrix[i, ],
        otu_matrix[j, ]
      )
      
      distance_matrix[j, i] <- distance_matrix[i, j]
    }
  }
  
  as.dist(distance_matrix)
}


# ============================================================
# 6. FUNCTION FOR PAIRWISE PERMANOVA
# ============================================================

pairwise_permanova.beta <- function(
    distance_matrix,
    metadata,
    permutations = 9999
) {
  
  groups <- levels(
    droplevels(metadata$Group)
  )
  
  if (length(groups) < 2) {
    stop("At least two groups are required.")
  }
  
  comparisons <- combn(
    groups,
    2,
    simplify = FALSE
  )
  
  distance_matrix <- as.matrix(distance_matrix)
  
  results <- lapply(
    comparisons,
    function(comparison) {
      
      selected_samples <- rownames(metadata)[
        metadata$Group %in% comparison
      ]
      
      metadata_subset <- metadata[
        selected_samples,
        ,
        drop = FALSE
      ]
      
      metadata_subset$Group <- droplevels(
        metadata_subset$Group
      )
      
      if (
        nlevels(metadata_subset$Group) < 2 ||
        any(table(metadata_subset$Group) < 2)
      ) {
        
        return(
          data.frame(
            Comparison = paste(
              comparison,
              collapse = " vs "
            ),
            R2 = NA_real_,
            F = NA_real_,
            p_value = NA_real_
          )
        )
      }
      
      distance_subset <- as.dist(
        distance_matrix[
          selected_samples,
          selected_samples,
          drop = FALSE
        ]
      )
      
      pairwise_result <- vegan::adonis2(
        distance_subset ~ Group,
        data = metadata_subset,
        permutations = permutations
      )
      
      data.frame(
        Comparison = paste(
          comparison,
          collapse = " vs "
        ),
        R2 = pairwise_result$R2[1],
        F = pairwise_result$F[1],
        p_value = pairwise_result[["Pr(>F)"]][1]
      )
    }
  )
  
  results <- bind_rows(results)
  
  results$FDR <- p.adjust(
    results$p_value,
    method = "BH"
  )
  
  results
}


# ============================================================
# 7. MAIN ESKAPE BETA-DIVERSITY ANALYSIS FUNCTION
# ============================================================

run_eskape_beta.beta <- function(
    ps_object,
    group_levels,
    distance_method,
    analysis_name,
    group_colors,
    permutations = 9999
) {
  
  # ----------------------------------------------------------
  # 7.1. Validate phyloseq object
  # ----------------------------------------------------------
  
  if (!inherits(ps_object, "phyloseq")) {
    stop("The supplied object is not a phyloseq object.")
  }
  
  if (!"Genus" %in% rank_names(ps_object)) {
    stop("The phyloseq object must contain a Genus taxonomic rank.")
  }
  
  metadata_original <- data.frame(
    sample_data(ps_object)
  )
  
  if (!"Group" %in% colnames(metadata_original)) {
    stop("The sample metadata must contain a Group column.")
  }
  
  
  # ----------------------------------------------------------
  # 7.2. Extract ESKAPE genera
  # ----------------------------------------------------------
  
  ps_eskape <- subset_taxa(
    ps_object,
    !is.na(Genus) & Genus %in% ESKAPE_genera
  )
  
  if (ntaxa(ps_eskape) == 0) {
    stop("No ESKAPE genera were found.")
  }
  
  
  # ----------------------------------------------------------
  # 7.3. Extract abundance matrix
  # ----------------------------------------------------------
  
  otu_matrix <- as(
    otu_table(ps_eskape),
    "matrix"
  )
  
  if (taxa_are_rows(ps_eskape)) {
    otu_matrix <- t(otu_matrix)
  }
  
  storage.mode(otu_matrix) <- "numeric"
  
  if (any(!is.finite(otu_matrix))) {
    stop("The abundance matrix contains NA, NaN or infinite values.")
  }
  
  if (any(otu_matrix < 0)) {
    stop("The abundance matrix contains negative values.")
  }
  
  
  # ----------------------------------------------------------
  # 7.4. Extract and align metadata
  # ----------------------------------------------------------
  
  metadata <- data.frame(
    sample_data(ps_eskape)
  )
  
  metadata <- metadata[
    rownames(otu_matrix),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(otu_matrix),
      rownames(metadata)
    )
  )
  
  
  # ----------------------------------------------------------
  # 7.5. Standardize group names
  # ----------------------------------------------------------
  
  metadata$Group <- as.character(
    metadata$Group
  )
  
  metadata$Group[
    metadata$Group == "Controls"
  ] <- "Control"
  
  
  # ----------------------------------------------------------
  # 7.6. Retain required groups
  # ----------------------------------------------------------
  
  valid_samples <- !is.na(metadata$Group) &
    metadata$Group %in% group_levels
  
  metadata <- metadata[
    valid_samples,
    ,
    drop = FALSE
  ]
  
  otu_matrix <- otu_matrix[
    rownames(metadata),
    ,
    drop = FALSE
  ]
  
  metadata$Group <- factor(
    metadata$Group,
    levels = group_levels
  )
  
  metadata <- droplevels(metadata)
  
  otu_matrix <- otu_matrix[
    rownames(metadata),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(otu_matrix),
      rownames(metadata)
    )
  )
  
  if (nrow(otu_matrix) < 3) {
    stop("Fewer than three samples remain after group filtering.")
  }
  
  if (nlevels(metadata$Group) < 2) {
    stop("At least two groups must be represented.")
  }
  
  
  # ----------------------------------------------------------
  # 7.7. Identify zero-abundance samples
  # ----------------------------------------------------------
  
  zero_samples <- rownames(
    otu_matrix[
      rowSums(otu_matrix) == 0,
      ,
      drop = FALSE
    ]
  )
  
  cat("\n========================================\n")
  cat("ANALYSIS:", analysis_name, "\n")
  cat("DISTANCE:", toupper(distance_method), "\n")
  cat("========================================\n")
  
  cat("\nSample numbers:\n")
  print(table(metadata$Group))
  
  cat("\nTotal samples:", nrow(otu_matrix), "\n")
  cat("Zero-abundance samples:", length(zero_samples), "\n")
  
  if (length(zero_samples) > 0) {
    cat("\nZero-abundance sample IDs:\n")
    print(zero_samples)
  }
  
  
  # ----------------------------------------------------------
  # 7.8. Prepare abundance or presence/absence matrix
  # ----------------------------------------------------------
  
  if (distance_method == "jaccard") {
    
    otu_analysis <- (otu_matrix > 0) * 1
    
  } else {
    
    otu_analysis <- otu_matrix
  }
  
  
  # ----------------------------------------------------------
  # 7.9. Calculate distance matrix
  # ----------------------------------------------------------
  
  distance_object <- calculate_distance_matrix.beta(
    otu_analysis,
    method = distance_method
  )
  
  
  # ----------------------------------------------------------
  # 7.10. Perform PCoA
  # ----------------------------------------------------------
  
  pcoa_result <- cmdscale(
    distance_object,
    eig = TRUE,
    k = 2
  )
  
  pcoa_coordinates <- as.data.frame(
    pcoa_result$points
  )
  
  if (ncol(pcoa_coordinates) != 2) {
    stop("PCoA did not return two coordinate axes.")
  }
  
  colnames(pcoa_coordinates) <- c(
    "PCoA1",
    "PCoA2"
  )
  
  pcoa_coordinates$SampleID <- rownames(
    pcoa_coordinates
  )
  
  pcoa_coordinates <- pcoa_coordinates %>%
    left_join(
      metadata %>%
        mutate(
          SampleID = rownames(metadata)
        ),
      by = "SampleID"
    )
  
  if (any(is.na(pcoa_coordinates$Group))) {
    stop("Some PCoA coordinates could not be matched to metadata.")
  }
  
  
  # ----------------------------------------------------------
  # 7.11. Calculate explained variance
  # ----------------------------------------------------------
  
  positive_eigenvalues <- pcoa_result$eig[
    pcoa_result$eig > 0
  ]
  
  if (length(positive_eigenvalues) == 0) {
    stop("No positive PCoA eigenvalues were obtained.")
  }
  
  explained_variance <- (
    pmax(
      pcoa_result$eig[1:2],
      0
    ) / sum(positive_eigenvalues)
  ) * 100
  
  axis1_label <- paste0(
    "PCoA1 (",
    round(explained_variance[1], 2),
    "%)"
  )
  
  axis2_label <- paste0(
    "PCoA2 (",
    round(explained_variance[2], 2),
    "%)"
  )
  
  
  # ----------------------------------------------------------
  # 7.12. Overall PERMANOVA
  # ----------------------------------------------------------
  
  permanova_result <- vegan::adonis2(
    distance_object ~ Group,
    data = metadata,
    permutations = permutations
  )
  
  cat("\nOVERALL PERMANOVA RESULTS:\n")
  print(permanova_result)
  
  
  # ----------------------------------------------------------
  # 7.13. Pairwise PERMANOVA for A/B/C
  # ----------------------------------------------------------
  
  pairwise_permanova_result <- NULL
  
  if (nlevels(metadata$Group) > 2) {
    
    pairwise_permanova_result <- pairwise_permanova.beta(
      distance_matrix = distance_object,
      metadata = metadata,
      permutations = permutations
    )
    
    cat("\nPAIRWISE PERMANOVA RESULTS:\n")
    print(pairwise_permanova_result)
  }
  
  
  # ----------------------------------------------------------
  # 7.14. Prepare PCoA plot
  # ----------------------------------------------------------
  
  plot_data <- pcoa_coordinates %>%
    filter(
      Group %in% group_levels
    )
  
  p <- ggplot(
    plot_data,
    aes(
      x = PCoA1,
      y = PCoA2,
      color = Group,
      fill = Group
    )
  ) +
    
    geom_point(
      size = 3,
      alpha = 0.85
    )
  
  
  # ----------------------------------------------------------
  # 7.15. Add 95% confidence ellipses
  # ----------------------------------------------------------
  
  group_counts <- table(
    plot_data$Group
  )
  
  ellipse_groups <- names(
    group_counts[group_counts >= 3]
  )
  
  if (length(ellipse_groups) > 0) {
    
    ellipse_data <- plot_data %>%
      filter(
        Group %in% ellipse_groups
      )
    
    p <- p +
      stat_ellipse(
        data = ellipse_data,
        aes(
          x = PCoA1,
          y = PCoA2,
          color = Group,
          fill = Group
        ),
        geom = "polygon",
        type = "t",
        level = 0.95,
        alpha = 0.15,
        linewidth = 0.8
      )
  }
  
  
  # ----------------------------------------------------------
  # 7.16. Finalize PCoA plot
  # ----------------------------------------------------------
  
  p <- p +
    
    scale_color_manual(
      values = group_colors,
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = group_colors,
      drop = FALSE
    ) +
    
    labs(
      title = paste(
        "ESKAPE Genera Beta Diversity:",
        analysis_name
      ),
      subtitle = paste(
        "Distance:",
        toupper(distance_method)
      ),
      x = axis1_label,
      y = axis2_label,
      color = "Group",
      fill = "Group"
    ) +
    
    theme_classic() +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      plot.subtitle = element_text(
        size = 12
      ),
      axis.title = element_text(
        face = "bold",
        size = 12
      ),
      axis.text = element_text(
        size = 11
      ),
      legend.title = element_text(
        face = "bold"
      ),
      legend.position = "right"
    )
  
  print(p)
  
  
  # ----------------------------------------------------------
  # 7.17. Return analysis results
  # ----------------------------------------------------------
  
  invisible(
    list(
      phyloseq_eskape = ps_eskape,
      abundance_matrix = otu_matrix,
      metadata = metadata,
      zero_samples = zero_samples,
      distance_matrix = distance_object,
      pcoa = pcoa_result,
      pcoa_coordinates = pcoa_coordinates,
      explained_variance = explained_variance,
      permanova = permanova_result,
      pairwise_permanova = pairwise_permanova_result,
      plot = p
    )
  )
}


# ============================================================
# 8. CONTROL VS DISEASED: BRAY-CURTIS
# ============================================================

beta_bray_control.beta <- run_eskape_beta.beta(
  ps_object = ps,
  group_levels = c("Control", "Diseased"),
  distance_method = "bray",
  analysis_name = "Control vs Diseased",
  group_colors = colors_control_disease.beta,
  permutations = 9999
)


# ============================================================
# 9. CONTROL VS DISEASED: JACCARD
# ============================================================

beta_jaccard_control.beta <- run_eskape_beta.beta(
  ps_object = ps,
  group_levels = c("Control", "Diseased"),
  distance_method = "jaccard",
  analysis_name = "Control vs Diseased",
  group_colors = colors_control_disease.beta,
  permutations = 9999
)


# ============================================================
# 10. GROUP A VS B VS C: BRAY-CURTIS
# ============================================================

beta_bray_ABC.beta <- run_eskape_beta.beta(
  ps_object = ps,
  group_levels = c("A", "B", "C"),
  distance_method = "bray",
  analysis_name = "A vs B vs C",
  group_colors = colors_ABC.beta,
  permutations = 9999
)


# ============================================================
# 11. GROUP A VS B VS C: JACCARD
# ============================================================

beta_jaccard_ABC.beta <- run_eskape_beta.beta(
  ps_object = ps,
  group_levels = c("A", "B", "C"),
  distance_method = "jaccard",
  analysis_name = "A vs B vs C",
  group_colors = colors_ABC.beta,
  permutations = 9999
)


# ============================================================
# 12. ACCESS INDIVIDUAL PLOTS
# ============================================================

p_bray_control.beta <- beta_bray_control.beta$plot

p_jaccard_control.beta <- beta_jaccard_control.beta$plot

p_bray_ABC.beta <- beta_bray_ABC.beta$plot

p_jaccard_ABC.beta <- beta_jaccard_ABC.beta$plot


# ============================================================
# 13. DISPLAY PERMANOVA RESULTS
# ============================================================

beta_bray_control.beta$permanova

beta_jaccard_control.beta$permanova

beta_bray_ABC.beta$permanova

beta_jaccard_ABC.beta$permanova


# Pairwise PERMANOVA results for A/B/C

beta_bray_ABC.beta$pairwise_permanova

beta_jaccard_ABC.beta$pairwise_permanova


# ============================================================
# END OF ESKAPE BETA DIVERSITY ANALYSIS
# ============================================================

