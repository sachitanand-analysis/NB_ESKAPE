# ============================================================
# ESKAPE-BASED BETA DIVERSITY
#
# Control vs Diseased: ps_new.src (83 participants)
# A vs B vs C: ps_ABC_final (82 participants)
#
# All seven ESKAPE genera
# All zero ESKAPE participants retained
# Genus-level abundance aggregation
# Within-ESKAPE relative abundance
# Bray-Curtis and binary Jaccard
# PCoA, PERMANOVA and PERMDISP
# ============================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
library(tibble)
library(patchwork)

set.seed(123)

# ============================================================
# 1. VALIDATE STARTING PHYLOSEQ OBJECTS
# ============================================================

stopifnot(
  exists("ps_new.src"),
  exists("ps_ABC_final"),
  
  inherits(ps_new.src, "phyloseq"),
  inherits(ps_ABC_final, "phyloseq"),
  
  nsamples(ps_new.src) == 83,
  nsamples(ps_ABC_final) == 82,
  
  identical(
    setdiff(
      sample_names(ps_new.src),
      sample_names(ps_ABC_final)
    ),
    "D42"
  ),
  
  length(
    setdiff(
      sample_names(ps_ABC_final),
      sample_names(ps_new.src)
    )
  ) == 0
)

print(ps_new.src)
print(ps_ABC_final)

# ============================================================
# 2. DEFINE ESKAPE GENERA
# ============================================================

eskape_genera.src <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

# ============================================================
# 3. DEFINE ORIGINAL GROUP COLOURS
# ============================================================

group_colors_CD.src <- c(
  "Control" = "#619CFF",
  "Diseased" = "#F8766D"
)

group_colors_ABC.src <- c(
  "A" = "#FF0000",
  "B" = "#00BA38",
  "C" = "#0000FF"
)

# ============================================================
# 4. FUNCTION TO PREPARE ESKAPE ABUNDANCE MATRICES
# ============================================================

prepare_eskape_beta.src <- function(
    ps_object,
    comparison = c("CD", "ABC")
) {
  
  comparison <- match.arg(comparison)
  
  # Extract ASV abundance matrix
  
  otu <- as(otu_table(ps_object), "matrix")
  
  if (!taxa_are_rows(ps_object)) {
    otu <- t(otu)
  }
  
  stopifnot(
    all(is.finite(otu)),
    all(otu >= 0),
    all(otu == round(otu))
  )
  
  # Extract and align taxonomy
  
  tax <- as(tax_table(ps_object), "matrix")
  
  stopifnot("Genus" %in% colnames(tax))
  
  tax <- tax[
    rownames(otu),
    ,
    drop = FALSE
  ]
  
  genus <- trimws(
    as.character(tax[, "Genus"])
  )
  
  # Extract and align metadata
  
  metadata <- as(
    sample_data(ps_object),
    "data.frame"
  )
  
  stopifnot("Group" %in% colnames(metadata))
  
  metadata <- metadata[
    colnames(otu),
    ,
    drop = FALSE
  ]
  
  metadata$SampleID <- rownames(metadata)
  
  metadata$Group <- trimws(
    as.character(metadata$Group)
  )
  
  # Preserve original cohort group assignments
  
  if (comparison == "CD") {
    
    metadata$Group[
      metadata$Group == "Controls"
    ] <- "Control"
    
    metadata$Group <- factor(
      metadata$Group,
      levels = c("Control", "Diseased")
    )
    
    expected_N <- c(44L, 39L)
    
  } else {
    
    metadata$Group <- factor(
      toupper(metadata$Group),
      levels = c("A", "B", "C")
    )
    
    expected_N <- c(15L, 23L, 44L)
    
  }
  
  stopifnot(
    !anyNA(metadata$Group),
    
    identical(
      as.integer(table(metadata$Group)),
      expected_N
    ),
    
    identical(
      colnames(otu),
      rownames(metadata)
    )
  )
  
  # Extract ESKAPE-associated ASVs
  
  keep <- !is.na(genus) &
    genus %in% eskape_genera.src
  
  stopifnot(any(keep))
  
  otu_eskape <- otu[
    keep,
    ,
    drop = FALSE
  ]
  
  selected_genus <- genus[keep]
  
  # Aggregate ASVs to genus level
  
  aggregated <- rowsum(
    otu_eskape,
    group = selected_genus,
    reorder = FALSE
  )
  
  # Construct complete seven-genus matrix
  
  genus_matrix <- matrix(
    0,
    nrow = 7,
    ncol = ncol(otu),
    dimnames = list(
      eskape_genera.src,
      colnames(otu)
    )
  )
  
  genus_matrix[
    rownames(aggregated),
    colnames(aggregated)
  ] <- aggregated
  
  stopifnot(
    isTRUE(
      all.equal(
        colSums(genus_matrix),
        colSums(otu_eskape),
        tolerance = 0
      )
    )
  )
  
  # Participants as rows and genera as columns
  
  abundance_matrix <- t(genus_matrix)
  
  # Total ESKAPE reads per participant
  
  total_eskape <- rowSums(abundance_matrix)
  
  positive <- total_eskape > 0
  
  zero <- total_eskape == 0
  
  metadata$ESKAPE_Status <- ifelse(
    positive,
    "Positive",
    "Zero"
  )
  
  metadata$Total_ESKAPE_Reads <-
    unname(total_eskape)
  
  # Within-ESKAPE relative abundance
  # All-zero samples remain zero
  
  relative_abundance <- sweep(
    abundance_matrix,
    MARGIN = 1,
    STATS = pmax(total_eskape, 1),
    FUN = "/"
  )
  
  # Binary presence/absence matrix
  
  binary_matrix <- 1L * (
    abundance_matrix > 0
  )
  
  stopifnot(
    nrow(abundance_matrix) == nsamples(ps_object),
    ncol(abundance_matrix) == 7,
    
    all(is.finite(relative_abundance)),
    
    all(
      abs(
        rowSums(relative_abundance) -
          as.numeric(positive)
      ) < 1e-10
    ),
    
    identical(
      rownames(abundance_matrix),
      rownames(metadata)
    )
  )
  
  # Participant retention summary
  
  sample_retention <- metadata %>%
    
    group_by(Group) %>%
    
    summarise(
      Total_N = n(),
      Positive_ESKAPE = sum(
        ESKAPE_Status == "Positive"
      ),
      Zero_ESKAPE = sum(
        ESKAPE_Status == "Zero"
      ),
      Included_N = n(),
      Excluded_N = 0L,
      .groups = "drop"
    )
  
  cat("\nComparison:", comparison, "\n")
  
  print(table(metadata$Group))
  
  cat(
    "Total ESKAPE reads:",
    sum(total_eskape),
    "\n"
  )
  
  print(sample_retention)
  
  cat("\nZero ESKAPE participants:\n")
  
  print(rownames(abundance_matrix)[zero])
  
  return(list(
    original_ASV_matrix = otu,
    taxonomy = tax,
    ASV_matrix = otu_eskape,
    genus_matrix = genus_matrix,
    abundance_matrix = abundance_matrix,
    relative_abundance = relative_abundance,
    binary_matrix = binary_matrix,
    metadata = metadata,
    total_eskape = total_eskape,
    positive = positive,
    zero = zero,
    zero_samples = rownames(abundance_matrix)[zero],
    sample_retention = sample_retention
  ))
  
}

# ============================================================
# 5. PREPARE BOTH DATASETS SEPARATELY
# ============================================================

# Control vs Diseased: 83 participants

ESKAPE_data_CD.src <- prepare_eskape_beta.src(
  ps_object = ps_new.src,
  comparison = "CD"
)

# A vs B vs C: 82 participants

ESKAPE_data_ABC.src <- prepare_eskape_beta.src(
  ps_object = ps_ABC_final,
  comparison = "ABC"
)

# ============================================================
# 6. EXTRACT FINAL GENUS-LEVEL MATRICES
# ============================================================

eskape_matrix_CD.src <-
  ESKAPE_data_CD.src$abundance_matrix

eskape_matrix_ABC.src <-
  ESKAPE_data_ABC.src$abundance_matrix

eskape_relative_CD.src <-
  ESKAPE_data_CD.src$relative_abundance

eskape_relative_ABC.src <-
  ESKAPE_data_ABC.src$relative_abundance

eskape_binary_CD.src <-
  ESKAPE_data_CD.src$binary_matrix

eskape_binary_ABC.src <-
  ESKAPE_data_ABC.src$binary_matrix

metadata_ESKAPE_CD.src <-
  ESKAPE_data_CD.src$metadata

metadata_beta_ABC.src <-
  ESKAPE_data_ABC.src$metadata

stopifnot(
  identical(
    dim(eskape_matrix_CD.src),
    c(83L, 7L)
  ),
  
  identical(
    dim(eskape_matrix_ABC.src),
    c(82L, 7L)
  )
)

print(dim(eskape_matrix_CD.src))
print(dim(eskape_matrix_ABC.src))

# ============================================================
# 7. ZERO-SAFE DISTANCE FUNCTION
#
# Empty vs empty       = 0
# Empty vs positive    = 1
# Positive vs positive = Standard distance
#
# No pseudocounts.
# ============================================================

calculate_eskape_distance.src <- function(
    abundance_matrix,
    method = c("bray", "jaccard")
) {
  
  method <- match.arg(method)
  
  x <- as.matrix(abundance_matrix)
  
  stopifnot(
    nrow(x) >= 2,
    all(is.finite(x)),
    all(x >= 0)
  )
  
  if (method == "jaccard") {
    x <- 1L * (x > 0)
  }
  
  n <- nrow(x)
  
  distance_matrix <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(
      rownames(x),
      rownames(x)
    )
  )
  
  for (i in seq_len(n - 1L)) {
    
    for (j in seq.int(i + 1L, n)) {
      
      a <- x[i, ]
      b <- x[j, ]
      
      if (method == "bray") {
        
        denominator <- sum(a + b)
        
        distance_value <- if (
          denominator == 0
        ) {
          0
        } else {
          sum(abs(a - b)) / denominator
        }
        
      } else {
        
        union_count <- sum(
          a > 0 | b > 0
        )
        
        intersection_count <- sum(
          a > 0 & b > 0
        )
        
        distance_value <- if (
          union_count == 0
        ) {
          0
        } else {
          1 - intersection_count / union_count
        }
        
      }
      
      distance_matrix[i, j] <- distance_value
      distance_matrix[j, i] <- distance_value
      
    }
    
  }
  
  stopifnot(
    all(is.finite(distance_matrix)),
    all(distance_matrix >= 0),
    all(distance_matrix <= 1 + 1e-12),
    all(diag(distance_matrix) == 0),
    isSymmetric(distance_matrix)
  )
  
  as.dist(distance_matrix)
  
}

# ============================================================
# 8. CONTROL VS DISEASED DISTANCE MATRICES
# ============================================================

bray_dist_ESKAPE_CD.src <-
  calculate_eskape_distance.src(
    eskape_relative_CD.src,
    method = "bray"
  )

jaccard_dist_ESKAPE_CD.src <-
  calculate_eskape_distance.src(
    eskape_binary_CD.src,
    method = "jaccard"
  )

# ============================================================
# 9. A VS B VS C DISTANCE MATRICES
# ============================================================

bray_dist_ESKAPE_ABC.src <-
  calculate_eskape_distance.src(
    eskape_relative_ABC.src,
    method = "bray"
  )

jaccard_dist_ESKAPE_ABC.src <-
  calculate_eskape_distance.src(
    eskape_binary_ABC.src,
    method = "jaccard"
  )

# ============================================================
# 10. VALIDATE DISTANCES AGAINST VEGAN
#
# Standard vegan distances are checked using positive
# participants only.
#
# All participants remain in the final analysis.
# ============================================================

verify_distances.src <- function(
    prepared_data,
    bray_distance,
    jaccard_distance
) {
  
  positive <- prepared_data$positive
  
  zero <- prepared_data$zero
  
  bray_reference <- vegan::vegdist(
    prepared_data$relative_abundance[
      positive,
      ,
      drop = FALSE
    ],
    method = "bray"
  )
  
  jaccard_reference <- vegan::vegdist(
    prepared_data$binary_matrix[
      positive,
      ,
      drop = FALSE
    ],
    method = "jaccard",
    binary = TRUE
  )
  
  bray_matrix <- as.matrix(bray_distance)
  
  jaccard_matrix <- as.matrix(jaccard_distance)
  
  stopifnot(
    
    isTRUE(
      all.equal(
        as.matrix(bray_reference),
        bray_matrix[
          positive,
          positive,
          drop = FALSE
        ],
        tolerance = 1e-12
      )
    ),
    
    isTRUE(
      all.equal(
        as.matrix(jaccard_reference),
        jaccard_matrix[
          positive,
          positive,
          drop = FALSE
        ],
        tolerance = 1e-12
      )
    ),
    
    all(bray_matrix[zero, zero] == 0),
    
    all(jaccard_matrix[zero, zero] == 0),
    
    all(
      abs(bray_matrix[zero, positive] - 1) <
        1e-12
    ),
    
    all(
      abs(jaccard_matrix[zero, positive] - 1) <
        1e-12
    )
  )
  
  cat("\nDistance validation passed.\n")
  
}

verify_distances.src(
  ESKAPE_data_CD.src,
  bray_dist_ESKAPE_CD.src,
  jaccard_dist_ESKAPE_CD.src
)

verify_distances.src(
  ESKAPE_data_ABC.src,
  bray_dist_ESKAPE_ABC.src,
  jaccard_dist_ESKAPE_ABC.src
)

# ============================================================
# 11. COMMON PCOA FUNCTION
#
# cmdscale()
# No additive correction
# Axis percentages based on positive eigenvalues
# ============================================================

run_pcoa.src <- function(
    distance_object,
    metadata
) {
  
  metadata <- metadata[
    attr(distance_object, "Labels"),
    ,
    drop = FALSE
  ]
  
  pcoa <- cmdscale(
    distance_object,
    k = 2,
    eig = TRUE,
    add = FALSE
  )
  
  stopifnot(
    ncol(pcoa$points) == 2,
    all(pcoa$eig[1:2] > 0)
  )
  
  positive_eigenvalues <- pcoa$eig[
    pcoa$eig > 0
  ]
  
  variance <- 100 *
    pcoa$eig[1:2] /
    sum(positive_eigenvalues)
  
  scores <- as.data.frame(pcoa$points)
  
  colnames(scores) <- c(
    "PCoA1",
    "PCoA2"
  )
  
  scores$SampleID <- rownames(scores)
  
  scores$Group <- metadata[
    scores$SampleID,
    "Group"
  ]
  
  scores$ESKAPE_Status <- metadata[
    scores$SampleID,
    "ESKAPE_Status"
  ]
  
  scores$Total_ESKAPE_Reads <- metadata[
    scores$SampleID,
    "Total_ESKAPE_Reads"
  ]
  
  stopifnot(
    nrow(scores) == attr(distance_object, "Size"),
    
    identical(
      scores$SampleID,
      attr(distance_object, "Labels")
    ),
    
    !anyNA(scores$Group)
  )
  
  return(list(
    ordination = pcoa,
    scores = scores,
    variance = variance,
    input_distance = distance_object
  ))
  
}

# ============================================================
# 12. CONTROL VS DISEASED PCOA
# ============================================================

bray_pcoa_result_CD.src <- run_pcoa.src(
  bray_dist_ESKAPE_CD.src,
  metadata_ESKAPE_CD.src
)

jaccard_pcoa_result_CD.src <- run_pcoa.src(
  jaccard_dist_ESKAPE_CD.src,
  metadata_ESKAPE_CD.src
)

bray_scores_ESKAPE_CD.src <-
  bray_pcoa_result_CD.src$scores

jaccard_scores_ESKAPE_CD.src <-
  jaccard_pcoa_result_CD.src$scores

bray_variance_ESKAPE_CD.src <-
  bray_pcoa_result_CD.src$variance

jaccard_variance_ESKAPE_CD.src <-
  jaccard_pcoa_result_CD.src$variance

# ============================================================
# 13. A VS B VS C PCOA
# ============================================================

bray_pcoa_result_ABC.src <- run_pcoa.src(
  bray_dist_ESKAPE_ABC.src,
  metadata_beta_ABC.src
)

jaccard_pcoa_result_ABC.src <- run_pcoa.src(
  jaccard_dist_ESKAPE_ABC.src,
  metadata_beta_ABC.src
)

bray_scores_ESKAPE_ABC.src <-
  bray_pcoa_result_ABC.src$scores

jaccard_scores_ESKAPE_ABC.src <-
  jaccard_pcoa_result_ABC.src$scores

bray_variance_ESKAPE_ABC.src <-
  bray_pcoa_result_ABC.src$variance

jaccard_variance_ESKAPE_ABC.src <-
  jaccard_pcoa_result_ABC.src$variance

# ============================================================
# 14. PERMANOVA AND PERMDISP FUNCTION
#
# Uses exact distance object supplied to PCoA.
# 9999 permutations
# No pairwise tests
# ============================================================

run_beta_statistics.src <- function(
    pcoa_result,
    metadata
) {
  
  distance_object <- pcoa_result$input_distance
  
  metadata <- metadata[
    attr(distance_object, "Labels"),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(metadata),
      attr(distance_object, "Labels")
    )
  )
  
  # PERMANOVA
  
  set.seed(123)
  
  permanova_result <- vegan::adonis2(
    distance_object ~ Group,
    data = metadata,
    permutations = 9999,
    sqrt.dist = FALSE,
    add = FALSE
  )
  
  # PERMDISP
  
  dispersion_result <- vegan::betadisper(
    distance_object,
    group = metadata$Group,
    type = "median",
    bias.adjust = TRUE,
    sqrt.dist = FALSE,
    add = FALSE
  )
  
  set.seed(123)
  
  permdisp_result <- vegan::permutest(
    dispersion_result,
    permutations = 9999,
    pairwise = FALSE
  )
  
  stopifnot(
    
    sum(permanova_result$Df[1:2]) + 1 ==
      nrow(metadata),
    
    length(dispersion_result$distances) ==
      nrow(metadata)
  )
  
  return(list(
    permanova = permanova_result,
    dispersion = dispersion_result,
    permdisp = permdisp_result,
    metadata = metadata,
    input_distance = distance_object
  ))
  
}

# ============================================================
# 15. CONTROL VS DISEASED STATISTICS
# ============================================================

bray_statistics_CD.src <- run_beta_statistics.src(
  bray_pcoa_result_CD.src,
  metadata_ESKAPE_CD.src
)

jaccard_statistics_CD.src <- run_beta_statistics.src(
  jaccard_pcoa_result_CD.src,
  metadata_ESKAPE_CD.src
)

permanova_bray_CD.src <-
  bray_statistics_CD.src$permanova

permanova_jaccard_CD.src <-
  jaccard_statistics_CD.src$permanova

permdisp_bray_CD.src <-
  bray_statistics_CD.src$permdisp

permdisp_jaccard_CD.src <-
  jaccard_statistics_CD.src$permdisp

print(permanova_bray_CD.src)
print(permanova_jaccard_CD.src)

print(permdisp_bray_CD.src)
print(permdisp_jaccard_CD.src)

# ============================================================
# 16. A VS B VS C STATISTICS
# ============================================================

bray_statistics_ABC.src <- run_beta_statistics.src(
  bray_pcoa_result_ABC.src,
  metadata_beta_ABC.src
)

jaccard_statistics_ABC.src <- run_beta_statistics.src(
  jaccard_pcoa_result_ABC.src,
  metadata_beta_ABC.src
)

permanova_bray_ABC.src <-
  bray_statistics_ABC.src$permanova

permanova_jaccard_ABC.src <-
  jaccard_statistics_ABC.src$permanova

permdisp_bray_ABC.src <-
  bray_statistics_ABC.src$permdisp

permdisp_jaccard_ABC.src <-
  jaccard_statistics_ABC.src$permdisp

print(permanova_bray_ABC.src)
print(permanova_jaccard_ABC.src)

print(permdisp_bray_ABC.src)
print(permdisp_jaccard_ABC.src)

# ============================================================
# 17. CONTROL VS DISEASED PLOTTING FUNCTION
#
# Original reference aesthetics:
# Blue controls
# Coral diseased
# Classic theme
# Normal ellipses
# No gridlines or dashed reference lines
# ============================================================

plot_beta_CD.src <- function(
    pcoa_result,
    distance_name
) {
  
  scores <- pcoa_result$scores
  
  variance <- pcoa_result$variance
  
  ggplot(
    scores,
    aes(
      x = PCoA1,
      y = PCoA2,
      colour = Group,
      fill = Group
    )
  ) +
    
    stat_ellipse(
      geom = "polygon",
      type = "norm",
      level = 0.95,
      alpha = 0.18,
      linewidth = 1.05,
      show.legend = FALSE
    ) +
    
    geom_point(
      shape = 16,
      size = 3.8,
      alpha = 0.90
    ) +
    
    scale_colour_manual(
      values = group_colors_CD.src,
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = group_colors_CD.src,
      drop = FALSE
    ) +
    
    guides(
      fill = "none",
      colour = guide_legend(
        override.aes = list(
          alpha = 1,
          size = 4.5
        )
      )
    ) +
    
    labs(
      title = "ESKAPE Community Composition",
      
      subtitle = paste(
        distance_name,
        "dissimilarity"
      ),
      
      x = sprintf(
        "PCoA1 (%.2f%%)",
        variance[1]
      ),
      
      y = sprintf(
        "PCoA2 (%.2f%%)",
        variance[2]
      ),
      
      colour = "Group"
    ) +
    
    scale_x_continuous(
      expand = expansion(mult = 0.08)
    ) +
    
    scale_y_continuous(
      expand = expansion(mult = 0.08)
    ) +
    
    coord_equal() +
    
    theme_classic(base_size = 16) +
    
    theme(
      plot.title = element_text(
        size = 19,
        face = "bold",
        hjust = 0.5
      ),
      
      plot.subtitle = element_text(
        size = 16,
        hjust = 0.5
      ),
      
      axis.title = element_text(
        size = 16,
        face = "bold"
      ),
      
      axis.text = element_text(
        size = 13,
        colour = "black"
      ),
      
      legend.title = element_text(
        size = 15,
        face = "bold"
      ),
      
      legend.text = element_text(
        size = 14
      ),
      
      legend.position = "right",
      
      plot.margin = margin(
        10, 10, 10, 10
      )
    )
  
}

# ============================================================
# 18. GENERATE CONTROL VS DISEASED FIGURES
# ============================================================

bray_plot_ESKAPE_CD.src <- plot_beta_CD.src(
  bray_pcoa_result_CD.src,
  "Bray-Curtis"
)

jaccard_plot_ESKAPE_CD.src <- plot_beta_CD.src(
  jaccard_pcoa_result_CD.src,
  "Jaccard"
)

beta_plot_ESKAPE_CD.src <- (
  
  bray_plot_ESKAPE_CD.src |
    jaccard_plot_ESKAPE_CD.src
  
) +
  
  plot_layout(
    guides = "collect",
    widths = c(1, 1)
  )

beta_plot_ESKAPE_CD.src <-
  beta_plot_ESKAPE_CD.src &
  theme(legend.position = "right")

print(beta_plot_ESKAPE_CD.src)

# ============================================================
# 19. A VS B VS C PLOTTING FUNCTION
#
# Original reference aesthetics:
# A = Red
# B = Green
# C = Blue
# Black panel borders
# Black point outlines
# Dashed reference lines
# Normal ellipses
# ============================================================

plot_beta_ABC.src <- function(
    pcoa_result,
    distance_name
) {
  
  scores <- pcoa_result$scores
  
  variance <- pcoa_result$variance
  
  ggplot(
    scores,
    aes(
      x = PCoA1,
      y = PCoA2,
      colour = Group,
      fill = Group
    )
  ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.5
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey70",
      linewidth = 0.5
    ) +
    
    stat_ellipse(
      geom = "polygon",
      type = "norm",
      level = 0.95,
      alpha = 0.18,
      linewidth = 1.05,
      show.legend = FALSE
    ) +
    
    geom_point(
      aes(fill = Group),
      shape = 21,
      colour = "black",
      size = 3.8,
      stroke = 0.55,
      alpha = 0.90
    ) +
    
    scale_colour_manual(
      values = group_colors_ABC.src,
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = group_colors_ABC.src,
      drop = FALSE
    ) +
    
    guides(
      colour = "none",
      
      fill = guide_legend(
        override.aes = list(
          shape = 21,
          size = 4.5,
          alpha = 1,
          colour = "black"
        )
      )
    ) +
    
    labs(
      title = distance_name,
      
      x = sprintf(
        "PCoA1 (%.2f%%)",
        variance[1]
      ),
      
      y = sprintf(
        "PCoA2 (%.2f%%)",
        variance[2]
      ),
      
      fill = "Group"
    ) +
    
    scale_x_continuous(
      expand = expansion(mult = 0.08)
    ) +
    
    scale_y_continuous(
      expand = expansion(mult = 0.08)
    ) +
    
    coord_equal() +
    
    theme_bw(base_size = 16) +
    
    theme(
      
      plot.title = element_text(
        size = 19,
        face = "bold",
        hjust = 0.5,
        colour = "black"
      ),
      
      axis.title = element_text(
        size = 16,
        face = "bold",
        colour = "black"
      ),
      
      axis.text = element_text(
        size = 13,
        face = "bold",
        colour = "black"
      ),
      
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.8
      ),
      
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      ),
      
      panel.grid.major = element_blank(),
      
      panel.grid.minor = element_blank(),
      
      legend.title = element_text(
        size = 15,
        face = "bold"
      ),
      
      legend.text = element_text(
        size = 14,
        colour = "black"
      ),
      
      legend.position = "right",
      
      legend.key = element_blank(),
      
      plot.tag = element_text(
        size = 20,
        face = "bold",
        colour = "black"
      ),
      
      plot.margin = margin(
        10, 10, 10, 10
      )
      
    )
  
}

# ============================================================
# 20. GENERATE A VS B VS C FIGURES
# ============================================================

bray_plot_ESKAPE_ABC.src <- plot_beta_ABC.src(
  bray_pcoa_result_ABC.src,
  "Bray-Curtis"
)

jaccard_plot_ESKAPE_ABC.src <- plot_beta_ABC.src(
  jaccard_pcoa_result_ABC.src,
  "Jaccard"
)

beta_plot_ESKAPE_ABC.src <- (
  
  bray_plot_ESKAPE_ABC.src |
    jaccard_plot_ESKAPE_ABC.src
  
) +
  
  plot_layout(
    guides = "collect",
    widths = c(1, 1)
  ) +
  
  plot_annotation(
    tag_levels = "A"
  )

beta_plot_ESKAPE_ABC.src <-
  beta_plot_ESKAPE_ABC.src &
  theme(legend.position = "right")

print(beta_plot_ESKAPE_ABC.src)

# ============================================================
# 21. COMPILE STATISTICAL RESULTS
# ============================================================

compile_beta_statistics.src <- function(
    result,
    distance_name,
    comparison
) {
  
  permanova <- result$permanova
  
  permdisp <- result$permdisp$tab
  
  data.frame(
    Comparison = comparison,
    
    Distance = distance_name,
    
    Total_N = nrow(result$metadata),
    
    PERMANOVA_Df = permanova$Df[1],
    
    PERMANOVA_Residual_Df = permanova$Df[2],
    
    PERMANOVA_F = permanova$F[1],
    
    PERMANOVA_R2 = permanova$R2[1],
    
    PERMANOVA_p = permanova$`Pr(>F)`[1],
    
    PERMDISP_Df = permdisp[1, "Df"],
    
    PERMDISP_Residual_Df = permdisp[2, "Df"],
    
    PERMDISP_F = permdisp[1, "F"],
    
    PERMDISP_p = permdisp[1, "Pr(>F)"],
    
    row.names = NULL
  )
  
}

Beta_Statistics_CD.src <- bind_rows(
  
  compile_beta_statistics.src(
    bray_statistics_CD.src,
    "Bray-Curtis",
    "Control vs Diseased"
  ),
  
  compile_beta_statistics.src(
    jaccard_statistics_CD.src,
    "Jaccard",
    "Control vs Diseased"
  )
  
)

Beta_Statistics_ABC.src <- bind_rows(
  
  compile_beta_statistics.src(
    bray_statistics_ABC.src,
    "Bray-Curtis",
    "A vs B vs C"
  ),
  
  compile_beta_statistics.src(
    jaccard_statistics_ABC.src,
    "Jaccard",
    "A vs B vs C"
  )
  
)

# Benjamini-Hochberg FDR correction for Supplementary Tables 2 and 9.
# Adjust separately for PERMANOVA and PERMDISP across the two distance
# measures, independently within each clinical comparison.
adjust_beta_fdr.src <- function(statistics) {
  stopifnot(
    nrow(statistics) == 2L,
    setequal(statistics$Distance, c("Bray-Curtis", "Jaccard")),
    length(unique(statistics$Comparison)) == 1L,
    all(is.finite(statistics$PERMANOVA_p)),
    all(is.finite(statistics$PERMDISP_p)),
    all(statistics$PERMANOVA_p >= 0 & statistics$PERMANOVA_p <= 1),
    all(statistics$PERMDISP_p >= 0 & statistics$PERMDISP_p <= 1)
  )
  
  statistics %>%
    mutate(
      PERMANOVA_FDR = stats::p.adjust(PERMANOVA_p, method = "BH"),
      PERMDISP_FDR = stats::p.adjust(PERMDISP_p, method = "BH")
    )
}

Beta_Statistics_CD.src <- adjust_beta_fdr.src(Beta_Statistics_CD.src)
Beta_Statistics_ABC.src <- adjust_beta_fdr.src(Beta_Statistics_ABC.src)

Beta_Statistics_Final.src <- bind_rows(
  Beta_Statistics_CD.src,
  Beta_Statistics_ABC.src
)

# Check adjusted values against the archived supplementary tables.
# The reference values below are used only to check reproducibility.
Reference_Beta_FDR_Check.src <- data.frame(
  Comparison = c(rep("Control vs Diseased", 2), rep("A vs B vs C", 2)),
  Distance = rep(c("Bray-Curtis", "Jaccard"), 2),
  Reported_PERMANOVA_FDR = rep(0.0001, 4),
  Reported_PERMDISP_FDR = c(0.0836, 0.7876, 0.3758, 0.9155)
) %>%
  left_join(
    Beta_Statistics_Final.src %>%
      dplyr::select(Comparison, Distance, PERMANOVA_FDR, PERMDISP_FDR),
    by = c("Comparison", "Distance")
  ) %>%
  mutate(
    Matches_Reference =
      round(PERMANOVA_FDR, 4) == Reported_PERMANOVA_FDR &
      round(PERMDISP_FDR, 4) == Reported_PERMDISP_FDR
  )

print(Reference_Beta_FDR_Check.src)

if (!isTRUE(all(Reference_Beta_FDR_Check.src$Matches_Reference))) {
  warning(
    paste("Calculated beta-diversity FDR values differ from",
          "Supplementary Tables 2 or 9; verify the original inputs."),
    call. = FALSE
  )
}

print(
  as_tibble(Beta_Statistics_Final.src),
  n = Inf,
  width = Inf
)

# ============================================================
# 22. COMPILE PCOA VARIANCE
# ============================================================

PCoA_Variance_Final.src <- data.frame(
  
  Comparison = c(
    "Control vs Diseased",
    "Control vs Diseased",
    "A vs B vs C",
    "A vs B vs C"
  ),
  
  Distance = c(
    "Bray-Curtis",
    "Jaccard",
    "Bray-Curtis",
    "Jaccard"
  ),
  
  PCoA1_Percent = c(
    bray_variance_ESKAPE_CD.src[1],
    jaccard_variance_ESKAPE_CD.src[1],
    bray_variance_ESKAPE_ABC.src[1],
    jaccard_variance_ESKAPE_ABC.src[1]
  ),
  
  PCoA2_Percent = c(
    bray_variance_ESKAPE_CD.src[2],
    jaccard_variance_ESKAPE_CD.src[2],
    bray_variance_ESKAPE_ABC.src[2],
    jaccard_variance_ESKAPE_ABC.src[2]
  )
  
)

PCoA_Variance_Final.src$Total_First_Two_Axes <-
  
  PCoA_Variance_Final.src$PCoA1_Percent +
  
  PCoA_Variance_Final.src$PCoA2_Percent

print(PCoA_Variance_Final.src)

# ============================================================
# 23. VERIFY REPRODUCTION OF REFERENCE FIGURES
#
# Reference percentages are used only for validation.
# The plots use calculated percentages.
# ============================================================

Reference_PCoA_Check.src <- PCoA_Variance_Final.src %>%
  
  mutate(
    
    Reference_PCoA1 = c(
      38.00, 29.21, 38.38, 29.22
    ),
    
    Reference_PCoA2 = c(
      19.85, 18.51, 19.25, 18.78
    ),
    
    Matches_Reference =
      
      abs(
        round(PCoA1_Percent, 2) -
          Reference_PCoA1
      ) < 1e-10 &
      
      abs(
        round(PCoA2_Percent, 2) -
          Reference_PCoA2
      ) < 1e-10
  )

print(Reference_PCoA_Check.src)

if (!all(Reference_PCoA_Check.src$Matches_Reference)) {
  
  warning(
    "Calculated PCoA percentages differ from the reference figures."
  )
  
}

# ============================================================
# 24. VERIFY PARTICIPANT RETENTION
# ============================================================

Sample_Retention_Final.src <- bind_rows(
  
  ESKAPE_data_CD.src$sample_retention %>%
    
    mutate(
      Group = as.character(Group),
      Comparison = "Control vs Diseased"
    ),
  
  ESKAPE_data_ABC.src$sample_retention %>%
    
    mutate(
      Group = as.character(Group),
      Comparison = "A vs B vs C"
    )
  
)

print(Sample_Retention_Final.src)

# ============================================================
# 25. VERIFY IDENTICAL DISTANCE MATRICES
#
# Within each comparison:
# PCoA = PERMANOVA = PERMDISP input distance
# ============================================================

Distance_Verification_Final.src <- data.frame(
  
  Comparison = c(
    "Control vs Diseased",
    "Control vs Diseased",
    "A vs B vs C",
    "A vs B vs C"
  ),
  
  Distance = c(
    "Bray-Curtis",
    "Jaccard",
    "Bray-Curtis",
    "Jaccard"
  ),
  
  Identical_Distance_Matrices = c(
    
    identical(
      bray_pcoa_result_CD.src$input_distance,
      bray_statistics_CD.src$input_distance
    ),
    
    identical(
      jaccard_pcoa_result_CD.src$input_distance,
      jaccard_statistics_CD.src$input_distance
    ),
    
    identical(
      bray_pcoa_result_ABC.src$input_distance,
      bray_statistics_ABC.src$input_distance
    ),
    
    identical(
      jaccard_pcoa_result_ABC.src$input_distance,
      jaccard_statistics_ABC.src$input_distance
    )
    
  ),
  
  PCoA_N = c(
    nrow(bray_scores_ESKAPE_CD.src),
    nrow(jaccard_scores_ESKAPE_CD.src),
    nrow(bray_scores_ESKAPE_ABC.src),
    nrow(jaccard_scores_ESKAPE_ABC.src)
  ),
  
  PERMANOVA_N = c(
    sum(permanova_bray_CD.src$Df[1:2]) + 1,
    sum(permanova_jaccard_CD.src$Df[1:2]) + 1,
    sum(permanova_bray_ABC.src$Df[1:2]) + 1,
    sum(permanova_jaccard_ABC.src$Df[1:2]) + 1
  ),
  
  PERMDISP_N = c(
    length(bray_statistics_CD.src$dispersion$distances),
    length(jaccard_statistics_CD.src$dispersion$distances),
    length(bray_statistics_ABC.src$dispersion$distances),
    length(jaccard_statistics_ABC.src$dispersion$distances)
  )
  
)

stopifnot(
  
  all(
    Distance_Verification_Final.src$
      Identical_Distance_Matrices
  ),
  
  all(
    Distance_Verification_Final.src$PCoA_N ==
      c(83, 83, 82, 82)
  ),
  
  all(
    Distance_Verification_Final.src$PCoA_N ==
      Distance_Verification_Final.src$PERMANOVA_N
  ),
  
  all(
    Distance_Verification_Final.src$PCoA_N ==
      Distance_Verification_Final.src$PERMDISP_N
  )
  
)

print(Distance_Verification_Final.src)

# ============================================================
# 26. VERIFY SHARED PARTICIPANTS BETWEEN BOTH COHORTS
#
# Compare only common participants.
# Do not force the full 83 x 83 and 82 x 82 matrices
# to be identical.
# ============================================================

shared_samples.src <- intersect(
  rownames(eskape_matrix_CD.src),
  rownames(eskape_matrix_ABC.src)
)

stopifnot(length(shared_samples.src) == 82)

shared_counts_CD.src <- eskape_matrix_CD.src[
  shared_samples.src,
  ,
  drop = FALSE
]

shared_counts_ABC.src <- eskape_matrix_ABC.src[
  shared_samples.src,
  ,
  drop = FALSE
]

shared_bray_CD.src <- as.matrix(
  bray_dist_ESKAPE_CD.src
)[shared_samples.src, shared_samples.src]

shared_bray_ABC.src <- as.matrix(
  bray_dist_ESKAPE_ABC.src
)[shared_samples.src, shared_samples.src]

shared_jaccard_CD.src <- as.matrix(
  jaccard_dist_ESKAPE_CD.src
)[shared_samples.src, shared_samples.src]

shared_jaccard_ABC.src <- as.matrix(
  jaccard_dist_ESKAPE_ABC.src
)[shared_samples.src, shared_samples.src]

Cross_Comparison_Verification.src <- data.frame(
  
  Shared_N = length(shared_samples.src),
  
  Shared_Genus_Counts_Equal = isTRUE(
    all.equal(
      shared_counts_CD.src,
      shared_counts_ABC.src,
      tolerance = 0
    )
  ),
  
  Shared_Bray_Curtis_Equal = isTRUE(
    all.equal(
      shared_bray_CD.src,
      shared_bray_ABC.src,
      tolerance = 1e-12
    )
  ),
  
  Shared_Jaccard_Equal = isTRUE(
    all.equal(
      shared_jaccard_CD.src,
      shared_jaccard_ABC.src,
      tolerance = 1e-12
    )
  )
  
)

print(Cross_Comparison_Verification.src)

if (
  !all(
    unlist(
      Cross_Comparison_Verification.src[2:4]
    )
  )
) {
  
  warning(
    "Shared-participant profiles differ between the two source objects."
  )
  
}

# ============================================================
# 27. FINAL ESKAPE PARTICIPANT VERIFICATION
# ============================================================

stopifnot(
  
  nrow(eskape_matrix_CD.src) == 83,
  
  nrow(eskape_matrix_ABC.src) == 82,
  
  "D42" %in% rownames(eskape_matrix_CD.src),
  
  !"D42" %in% rownames(eskape_matrix_ABC.src),
  
  all(
    ESKAPE_data_CD.src$zero_samples %in%
      bray_scores_ESKAPE_CD.src$SampleID
  ),
  
  all(
    ESKAPE_data_CD.src$zero_samples %in%
      jaccard_scores_ESKAPE_CD.src$SampleID
  ),
  
  all(
    ESKAPE_data_ABC.src$zero_samples %in%
      bray_scores_ESKAPE_ABC.src$SampleID
  ),
  
  all(
    ESKAPE_data_ABC.src$zero_samples %in%
      jaccard_scores_ESKAPE_ABC.src$SampleID
  )
  
)

cat("\n========================================\n")
cat("ESKAPE BETA DIVERSITY ANALYSIS COMPLETE\n")
cat("========================================\n")

cat(
  "Control vs Diseased participants:",
  nrow(eskape_matrix_CD.src),
  "\n"
)

cat(
  "A vs B vs C participants:",
  nrow(eskape_matrix_ABC.src),
  "\n"
)

cat(
  "Control vs Diseased ESKAPE reads:",
  sum(eskape_matrix_CD.src),
  "\n"
)

cat(
  "A vs B vs C ESKAPE reads:",
  sum(eskape_matrix_ABC.src),
  "\n"
)

cat(
  "Control vs Diseased zero ESKAPE:",
  sum(ESKAPE_data_CD.src$zero),
  "\n"
)

cat(
  "A vs B vs C zero ESKAPE:",
  sum(ESKAPE_data_ABC.src$zero),
  "\n"
)

cat("Distance identity checks passed.\n")
cat("All participants retained in their respective cohorts.\n")

# ============================================================
# 28. DISPLAY FINAL FIGURES
# ============================================================

print(beta_plot_ESKAPE_CD.src)

print(beta_plot_ESKAPE_ABC.src)

# ============================================================
# END OF SCRIPT
# ============================================================