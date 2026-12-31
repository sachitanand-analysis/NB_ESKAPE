# =====================================================================
# ESKAPE-ASSOCIATED GENERA IN THE URINARY MICROBIOME
# FIGURES 2A, 2B, 2C AND 2D
#
# Starting phyloseq object: ps_ABC_final
#
# Group A = 15
# Group B = 23
# Group C = 44
# Total   = 82
#
# ESKAPE-positive participants = 77
# Zero-ESKAPE participants     = 5
#
# D42 excluded
# All remaining participants retained
# =====================================================================


# =====================================================================
# 1. LOAD REQUIRED PACKAGES
# =====================================================================

library(phyloseq)
library(vegan)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(FSA)
library(ComplexHeatmap)
library(circlize)
library(grid)

set.seed(123)

export_figures_2A_to_2D.src <- TRUE

output_dir_2A_to_2D.src <-
  "Figures_2A_to_2D_Reproduced"

check_previous_diversity_objects.src <- FALSE


# =====================================================================
# 2. IMPORT AND VALIDATE PHYLOSEQ OBJECT
# =====================================================================

if (!exists("ps_ABC_final", inherits = FALSE)) {
  
  ps_ABC_final <- readRDS("ps_ABC_final.rds")
  
}

stopifnot(
  inherits(ps_ABC_final, "phyloseq"),
  nsamples(ps_ABC_final) == 82,
  !("D42" %in% sample_names(ps_ABC_final))
)

methods::validObject(ps_ABC_final)

print(ps_ABC_final)


# =====================================================================
# 3. DEFINE ESKAPE GENERA AND ORIGINAL COLOURS
# =====================================================================

eskape_genera.src <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

group_order.src <- c("A", "B", "C")

pca_colors.src <- c(
  "A" = "#F8766D",
  "B" = "#00BFC4",
  "C" = "#619CFF"
)

group_colors.src <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)

pseudocount.src <- 1e-6


# =====================================================================
# 4. EXTRACT RAW ASV ABUNDANCE MATRIX
# =====================================================================

otu_ABC.src <- as(
  otu_table(ps_ABC_final),
  "matrix"
)

if (taxa_are_rows(ps_ABC_final)) {
  
  otu_ABC.src <- t(otu_ABC.src)
  
}

storage.mode(otu_ABC.src) <- "double"

stopifnot(
  nrow(otu_ABC.src) == 82,
  !is.null(rownames(otu_ABC.src)),
  !is.null(colnames(otu_ABC.src)),
  !anyDuplicated(rownames(otu_ABC.src)),
  !anyDuplicated(colnames(otu_ABC.src)),
  all(is.finite(otu_ABC.src)),
  all(otu_ABC.src >= 0),
  all(otu_ABC.src == round(otu_ABC.src))
)


# =====================================================================
# 5. EXTRACT AND ALIGN TAXONOMY
# =====================================================================

taxonomy_ABC.src <- as(
  tax_table(ps_ABC_final),
  "matrix"
)

stopifnot(
  "Genus" %in% colnames(taxonomy_ABC.src),
  all(
    colnames(otu_ABC.src) %in%
      rownames(taxonomy_ABC.src)
  )
)

taxonomy_ABC.src <- taxonomy_ABC.src[
  colnames(otu_ABC.src),
  ,
  drop = FALSE
]

genus_ABC.src <- trimws(
  as.character(taxonomy_ABC.src[, "Genus"])
)

genus_ABC.src <- sub(
  "^g__",
  "",
  genus_ABC.src
)

stopifnot(
  identical(
    colnames(otu_ABC.src),
    rownames(taxonomy_ABC.src)
  )
)


# =====================================================================
# 6. EXTRACT AND ALIGN PARTICIPANT METADATA
# =====================================================================

metadata_ABC.src <- base::as.data.frame(
  as(
    sample_data(ps_ABC_final),
    "data.frame"
  )
)

stopifnot(
  "Group" %in% colnames(metadata_ABC.src),
  all(
    rownames(otu_ABC.src) %in%
      rownames(metadata_ABC.src)
  )
)

metadata_ABC.src <- metadata_ABC.src[
  rownames(otu_ABC.src),
  ,
  drop = FALSE
]

metadata_ABC.src$SampleID <-
  rownames(metadata_ABC.src)

metadata_ABC.src$Group <- factor(
  trimws(as.character(metadata_ABC.src$Group)),
  levels = group_order.src
)

stopifnot(
  !anyNA(metadata_ABC.src$Group),
  
  identical(
    rownames(metadata_ABC.src),
    rownames(otu_ABC.src)
  ),
  
  identical(
    as.integer(table(metadata_ABC.src$Group)),
    c(15L, 23L, 44L)
  )
)

print(table(metadata_ABC.src$Group))


# =====================================================================
# 7. CALCULATE WHOLE-MICROBIOME READ TOTALS
# =====================================================================

sample_totals_ABC.src <- rowSums(
  otu_ABC.src
)

stopifnot(
  length(sample_totals_ABC.src) == 82,
  all(is.finite(sample_totals_ABC.src)),
  all(sample_totals_ABC.src > 0)
)


# =====================================================================
# 8. AGGREGATE ASVs INTO SEVEN ESKAPE GENERA
# =====================================================================

genus_counts_ABC.src <- matrix(
  0,
  nrow = nrow(otu_ABC.src),
  ncol = length(eskape_genera.src),
  dimnames = list(
    rownames(otu_ABC.src),
    eskape_genera.src
  )
)

for (g in eskape_genera.src) {
  
  taxa_index <- which(
    !is.na(genus_ABC.src) &
      genus_ABC.src == g
  )
  
  if (length(taxa_index) > 0) {
    
    genus_counts_ABC.src[, g] <- rowSums(
      otu_ABC.src[, taxa_index, drop = FALSE]
    )
    
  }
}

stopifnot(
  identical(
    dim(genus_counts_ABC.src),
    c(82L, 7L)
  ),
  
  identical(
    colnames(genus_counts_ABC.src),
    eskape_genera.src
  ),
  
  all(is.finite(genus_counts_ABC.src)),
  all(genus_counts_ABC.src >= 0)
)

keep_eskape_ABC.src <-
  !is.na(genus_ABC.src) &
  genus_ABC.src %in% eskape_genera.src

stopifnot(
  isTRUE(
    all.equal(
      rowSums(genus_counts_ABC.src),
      rowSums(
        otu_ABC.src[, keep_eskape_ABC.src, drop = FALSE]
      ),
      tolerance = 0
    )
  )
)

cat("\nTOTAL READS PER ESKAPE GENUS:\n")

print(colSums(genus_counts_ABC.src))


# =====================================================================
# 9. IDENTIFY ZERO-ESKAPE PARTICIPANTS
# =====================================================================

total_eskape_ABC.src <-
  rowSums(genus_counts_ABC.src)

nonzero_eskape_ABC.src <-
  total_eskape_ABC.src > 0

zero_eskape_ABC.src <-
  total_eskape_ABC.src == 0

zero_sample_ids_ABC.src <-
  rownames(genus_counts_ABC.src)[zero_eskape_ABC.src]

metadata_ABC.src$Total_ESKAPE_Reads <-
  total_eskape_ABC.src

metadata_ABC.src$ESKAPE_Status <- factor(
  ifelse(
    nonzero_eskape_ABC.src,
    "Positive",
    "Zero"
  ),
  levels = c("Positive", "Zero")
)

stopifnot(
  sum(total_eskape_ABC.src) == 63052,
  sum(nonzero_eskape_ABC.src) == 77,
  sum(zero_eskape_ABC.src) == 5,
  
  identical(
    as.integer(
      table(
        metadata_ABC.src$Group[zero_eskape_ABC.src]
      )
    ),
    c(1L, 0L, 4L)
  )
)

cat("\nZERO-ESKAPE PARTICIPANTS:\n")

print(zero_sample_ids_ABC.src)

print(
  table(
    metadata_ABC.src$Group,
    metadata_ABC.src$ESKAPE_Status
  )
)


# =====================================================================
# 10. GENERATE RELATIVE ABUNDANCE MATRICES
#
# Figure 2A:
# Within-ESKAPE relative abundance
#
# Figures 2B, 2C and 2D:
# Whole-microbiome relative abundance
# =====================================================================

within_eskape_RA_ABC.src <- sweep(
  genus_counts_ABC.src,
  MARGIN = 1,
  STATS = ifelse(
    total_eskape_ABC.src > 0,
    total_eskape_ABC.src,
    1
  ),
  FUN = "/"
)

whole_microbiome_RA_ABC.src <- sweep(
  genus_counts_ABC.src,
  MARGIN = 1,
  STATS = sample_totals_ABC.src,
  FUN = "/"
)

stopifnot(
  all(is.finite(within_eskape_RA_ABC.src)),
  all(is.finite(whole_microbiome_RA_ABC.src)),
  
  all(
    abs(
      rowSums(
        within_eskape_RA_ABC.src[
          nonzero_eskape_ABC.src,
          ,
          drop = FALSE
        ]
      ) - 1
    ) < 1e-12
  ),
  
  all(
    within_eskape_RA_ABC.src[
      zero_eskape_ABC.src,
      ,
      drop = FALSE
    ] == 0
  ),
  
  all(
    whole_microbiome_RA_ABC.src[
      zero_eskape_ABC.src,
      ,
      drop = FALSE
    ] == 0
  ),
  
  all(
    rowSums(whole_microbiome_RA_ABC.src) <=
      1 + 1e-12
  )
)


# =====================================================================
# 11. OPTIONAL CONSISTENCY CHECKS WITH PREVIOUS DIVERSITY MATRICES
# =====================================================================

verify_matrix.src <- function(
    reference,
    target,
    tolerance = 0
) {
  
  stopifnot(
    !anyDuplicated(rownames(reference)),
    !anyDuplicated(colnames(reference)),
    
    setequal(
      rownames(reference),
      rownames(target)
    ),
    
    setequal(
      colnames(reference),
      colnames(target)
    )
  )
  
  reference <- reference[
    rownames(target),
    colnames(target),
    drop = FALSE
  ]
  
  stopifnot(
    isTRUE(
      all.equal(
        as.matrix(reference),
        as.matrix(target),
        tolerance = tolerance
      )
    )
  )
  
  TRUE
}

if (
  check_previous_diversity_objects.src &&
  exists("alpha_input_matrix_ABC.src")
) {
  
  verify_matrix.src(
    alpha_input_matrix_ABC.src,
    genus_counts_ABC.src
  )
}

if (
  check_previous_diversity_objects.src &&
  exists("eskape_matrix_ABC.src")
) {
  
  verify_matrix.src(
    eskape_matrix_ABC.src,
    genus_counts_ABC.src
  )
}

if (
  check_previous_diversity_objects.src &&
  exists("eskape_relative_ABC.src")
) {
  
  verify_matrix.src(
    eskape_relative_ABC.src,
    within_eskape_RA_ABC.src,
    tolerance = 1e-12
  )
}


# =====================================================================
# =====================================================================
#
# FIGURE 2A
# PCA BIPLOT OF ESKAPE-ASSOCIATED GENERA
#
# =====================================================================
# =====================================================================


# =====================================================================
# 12. HELLINGER TRANSFORMATION
# =====================================================================

otu_eskape_hellinger_ABC.src <-
  sqrt(within_eskape_RA_ABC.src)

hellinger_reference_ABC.src <- vegan::decostand(
  
  genus_counts_ABC.src[
    nonzero_eskape_ABC.src,
    ,
    drop = FALSE
  ],
  
  method = "hellinger",
  MARGIN = 1
)

stopifnot(
  isTRUE(
    all.equal(
      as.matrix(hellinger_reference_ABC.src),
      
      otu_eskape_hellinger_ABC.src[
        nonzero_eskape_ABC.src,
        ,
        drop = FALSE
      ],
      
      tolerance = 1e-12,
      check.attributes = FALSE
    )
  ),
  
  all(
    otu_eskape_hellinger_ABC.src[
      zero_eskape_ABC.src,
      ,
      drop = FALSE
    ] == 0
  )
)

genus_variance_ABC.src <- apply(
  otu_eskape_hellinger_ABC.src,
  MARGIN = 2,
  FUN = stats::var
)

stopifnot(
  all(is.finite(genus_variance_ABC.src)),
  all(genus_variance_ABC.src > 0)
)


# =====================================================================
# 13. PERFORM PRINCIPAL COMPONENT ANALYSIS
# =====================================================================

pca_eskape_ABC.src <- stats::prcomp(
  otu_eskape_hellinger_ABC.src,
  center = TRUE,
  scale. = FALSE
)

stopifnot(
  nrow(pca_eskape_ABC.src$x) == 82,
  all(is.finite(pca_eskape_ABC.src$x)),
  all(is.finite(pca_eskape_ABC.src$rotation))
)

print(summary(pca_eskape_ABC.src))


# =====================================================================
# 14. CALCULATE PCA EIGENVALUES AND VARIANCE
# =====================================================================

pca_eigenvalues_ABC.src <-
  pca_eskape_ABC.src$sdev^2

pca_variance_ABC.src <-
  100 * pca_eigenvalues_ABC.src /
  sum(pca_eigenvalues_ABC.src)

PC1_percent_ABC.src <-
  round(pca_variance_ABC.src[1], 2)

PC2_percent_ABC.src <-
  round(pca_variance_ABC.src[2], 2)

PCA_Variance_Table_ABC.src <- data.frame(
  
  Component = paste0(
    "PC",
    seq_along(pca_eigenvalues_ABC.src)
  ),
  
  Eigenvalue = pca_eigenvalues_ABC.src,
  
  Variance_Percent = pca_variance_ABC.src,
  
  Cumulative_Percent = cumsum(
    pca_variance_ABC.src
  )
)

stopifnot(
  abs(sum(pca_variance_ABC.src) - 100) < 1e-10
)

print(PCA_Variance_Table_ABC.src)


# =====================================================================
# 15. PRESERVE ORIGINAL PCA AXIS ORIENTATION
# =====================================================================

PC1_sign.src <- ifelse(
  
  pca_eskape_ABC.src$rotation[
    "Staphylococcus",
    "PC1"
  ] > 0,
  
  -1,
  1
)

PC2_sign.src <- ifelse(
  
  pca_eskape_ABC.src$rotation[
    "Escherichia-Shigella",
    "PC2"
  ] > 0,
  
  -1,
  1
)

pca_eskape_ABC.src$x[, "PC1"] <-
  pca_eskape_ABC.src$x[, "PC1"] *
  PC1_sign.src

pca_eskape_ABC.src$x[, "PC2"] <-
  pca_eskape_ABC.src$x[, "PC2"] *
  PC2_sign.src

pca_eskape_ABC.src$rotation[, "PC1"] <-
  pca_eskape_ABC.src$rotation[, "PC1"] *
  PC1_sign.src

pca_eskape_ABC.src$rotation[, "PC2"] <-
  pca_eskape_ABC.src$rotation[, "PC2"] *
  PC2_sign.src


# =====================================================================
# 16. VERIFY PCA SCORE CALCULATIONS
# =====================================================================

centered_hellinger_ABC.src <- sweep(
  otu_eskape_hellinger_ABC.src,
  MARGIN = 2,
  STATS = pca_eskape_ABC.src$center,
  FUN = "-"
)

manual_pca_scores_ABC.src <-
  centered_hellinger_ABC.src %*%
  pca_eskape_ABC.src$rotation

stopifnot(
  isTRUE(
    all.equal(
      manual_pca_scores_ABC.src,
      pca_eskape_ABC.src$x,
      tolerance = 1e-10
    )
  )
)


# =====================================================================
# 17. EUCLIDEAN DISTANCE AND PERMANOVA
# =====================================================================

PCA_Euclidean_Distance_ABC.src <- stats::dist(
  otu_eskape_hellinger_ABC.src,
  method = "euclidean"
)

PCA_Score_Distance_ABC.src <- stats::dist(
  pca_eskape_ABC.src$x,
  method = "euclidean"
)

stopifnot(
  isTRUE(
    all.equal(
      as.matrix(PCA_Euclidean_Distance_ABC.src),
      as.matrix(PCA_Score_Distance_ABC.src),
      tolerance = 1e-10
    )
  )
)

set.seed(123)

PCA_PERMANOVA_ABC.src <- vegan::adonis2(
  
  PCA_Euclidean_Distance_ABC.src ~ Group,
  
  data = metadata_ABC.src,
  
  permutations = 9999,
  
  sqrt.dist = FALSE,
  
  add = FALSE,
  
  by = NULL
)

stopifnot(
  PCA_PERMANOVA_ABC.src$Df[1] == 2,
  PCA_PERMANOVA_ABC.src$Df[2] == 79,
  PCA_PERMANOVA_ABC.src$Df[3] == 81
)

print(PCA_PERMANOVA_ABC.src)


# =====================================================================
# 17A. PERMDISP FOR FIGURE 2A (SUPPLEMENTARY TABLE 10)
# =====================================================================
# Use the same Euclidean distance matrix calculated from the
# Hellinger-transformed abundances for PCA and PERMANOVA.
# Use spatial medians, bias adjustment and 9,999 permutations.

stopifnot(
  identical(
    attr(PCA_Euclidean_Distance_ABC.src, "Labels"),
    rownames(metadata_ABC.src)
  )
)

PCA_Dispersion_ABC.src <- vegan::betadisper(
  PCA_Euclidean_Distance_ABC.src,
  group = metadata_ABC.src$Group,
  type = "median",
  bias.adjust = TRUE,
  sqrt.dist = FALSE,
  add = FALSE
)

# Preserve the original RNG state for the remaining figure code.
PCA_PERMDISP_ABC.src <- (function() {
  original_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(assign(".Random.seed", original_seed, envir = .GlobalEnv),
          add = TRUE)
  set.seed(123)
  vegan::permutest(
    PCA_Dispersion_ABC.src,
    permutations = 9999,
    pairwise = FALSE
  )
})()

PCA_PERMDISP_Tab_ABC.src <- PCA_PERMDISP_ABC.src$tab

stopifnot(
  length(PCA_Dispersion_ABC.src$distances) == nrow(metadata_ABC.src),
  PCA_PERMDISP_Tab_ABC.src[1, "Df"] == 2,
  PCA_PERMDISP_Tab_ABC.src[2, "Df"] == 79,
  is.finite(PCA_PERMDISP_Tab_ABC.src[1, "F"]),
  is.finite(PCA_PERMDISP_Tab_ABC.src[1, "Pr(>F)"])
)

print(PCA_PERMDISP_ABC.src)

# Archived Supplementary Table 10 values are validation references
# only; the result is calculated from the original input data.
if (
  sprintf("%.5f", PCA_PERMDISP_Tab_ABC.src[1, "F"]) != "1.99178" ||
  sprintf("%.4f", PCA_PERMDISP_Tab_ABC.src[1, "Pr(>F)"]) != "0.1411"
) {
  warning(
    paste("Figure 2A PERMDISP differs from Supplementary Table 10;",
          "verify the original input, software versions and settings."),
    call. = FALSE
  )
}


# =====================================================================
# 18. COMPILE PERMANOVA AND PERMDISP STATISTICS
# =====================================================================

PCA_PERMANOVA_Table_ABC.src <- data.frame(
  
  Input_Object = "ps_ABC_final",
  
  Distance = "Euclidean",
  
  Transformation = "Hellinger",
  
  N_A = sum(metadata_ABC.src$Group == "A"),
  
  N_B = sum(metadata_ABC.src$Group == "B"),
  
  N_C = sum(metadata_ABC.src$Group == "C"),
  
  Total_N = nrow(metadata_ABC.src),
  
  Zero_ESKAPE_N = sum(zero_eskape_ABC.src),
  
  Genera_N = ncol(genus_counts_ABC.src),
  
  PC1_Percent = pca_variance_ABC.src[1],
  
  PC2_Percent = pca_variance_ABC.src[2],
  
  Model_Df = PCA_PERMANOVA_ABC.src$Df[1],
  
  Residual_Df = PCA_PERMANOVA_ABC.src$Df[2],
  
  Sum_of_Squares =
    PCA_PERMANOVA_ABC.src$SumOfSqs[1],
  
  Residual_Sum_of_Squares =
    PCA_PERMANOVA_ABC.src$SumOfSqs[2],
  
  Pseudo_F = PCA_PERMANOVA_ABC.src$F[1],
  
  R2 = PCA_PERMANOVA_ABC.src$R2[1],
  
  p = PCA_PERMANOVA_ABC.src$`Pr(>F)`[1],

  PERMDISP_Df = PCA_PERMDISP_Tab_ABC.src[1, "Df"],
  
  PERMDISP_Residual_Df = PCA_PERMDISP_Tab_ABC.src[2, "Df"],
  
  PERMDISP_F = PCA_PERMDISP_Tab_ABC.src[1, "F"],
  
  PERMDISP_p = PCA_PERMDISP_Tab_ABC.src[1, "Pr(>F)"],

  Permutations = 9999,
  
  Seed = 123
)

print(
  as_tibble(PCA_PERMANOVA_Table_ABC.src),
  width = Inf
)


# =====================================================================
# 19. EXTRACT PARTICIPANT PCA SCORES
# =====================================================================

pca_scores_ABC.src <- as.data.frame(
  
  pca_eskape_ABC.src$x[
    ,
    c("PC1", "PC2"),
    drop = FALSE
  ]
)

pca_scores_ABC.src$SampleID <-
  rownames(pca_scores_ABC.src)

metadata_pca_aligned_ABC.src <- metadata_ABC.src[
  pca_scores_ABC.src$SampleID,
  ,
  drop = FALSE
]

pca_scores_ABC.src$Group <-
  metadata_pca_aligned_ABC.src$Group

pca_scores_ABC.src$ESKAPE_Status <-
  metadata_pca_aligned_ABC.src$ESKAPE_Status

pca_scores_ABC.src$Total_ESKAPE_Reads <-
  metadata_pca_aligned_ABC.src$Total_ESKAPE_Reads

stopifnot(
  nrow(pca_scores_ABC.src) == 82,
  !anyNA(pca_scores_ABC.src$Group)
)

Zero_ESKAPE_PCA_Scores_ABC.src <-
  pca_scores_ABC.src %>%
  filter(ESKAPE_Status == "Zero")

stopifnot(
  nrow(Zero_ESKAPE_PCA_Scores_ABC.src) == 5,
  
  diff(
    range(Zero_ESKAPE_PCA_Scores_ABC.src$PC1)
  ) < 1e-10,
  
  diff(
    range(Zero_ESKAPE_PCA_Scores_ABC.src$PC2)
  ) < 1e-10
)


# =====================================================================
# 20. EXTRACT PCA LOADING COEFFICIENTS
# =====================================================================

pca_loadings_ABC.src <- as.data.frame(
  
  pca_eskape_ABC.src$rotation[
    ,
    c("PC1", "PC2"),
    drop = FALSE
  ]
)

pca_loadings_ABC.src$Genus <-
  rownames(pca_loadings_ABC.src)

PCA_Loadings_Table_ABC.src <-
  
  pca_loadings_ABC.src %>%
  
  mutate(
    PC1_Contribution = 100 * PC1^2,
    PC2_Contribution = 100 * PC2^2
  ) %>%
  
  dplyr::select(
    Genus,
    PC1,
    PC2,
    PC1_Contribution,
    PC2_Contribution
  )

stopifnot(
  nrow(PCA_Loadings_Table_ABC.src) == 7,
  
  abs(
    sum(PCA_Loadings_Table_ABC.src$PC1_Contribution) -
      100
  ) < 1e-10,
  
  abs(
    sum(PCA_Loadings_Table_ABC.src$PC2_Contribution) -
      100
  ) < 1e-10
)

print(PCA_Loadings_Table_ABC.src)


# =====================================================================
# 21. ENVFIT GENUS VECTOR STATISTICS
# =====================================================================

set.seed(123)

envfit_ABC.src <- vegan::envfit(
  
  pca_eskape_ABC.src,
  
  otu_eskape_hellinger_ABC.src,
  
  choices = c(1, 2),
  
  permutations = 999
)

envfit_vectors_ABC.src <- as.data.frame(
  vegan::scores(
    envfit_ABC.src,
    display = "vectors"
  )
)

envfit_vectors_ABC.src$Genus <-
  rownames(envfit_vectors_ABC.src)

Envfit_Statistics_ABC.src <- data.frame(
  
  Genus = rownames(envfit_ABC.src$vectors$arrows),
  
  R2 = unname(envfit_ABC.src$vectors$r),
  
  p = unname(envfit_ABC.src$vectors$pvals)
  
) %>%
  
  left_join(
    envfit_vectors_ABC.src,
    by = "Genus"
  )

print(Envfit_Statistics_ABC.src)


# =====================================================================
# 22. PREPARE PCA LOADING ARROWS AND LABEL POSITIONS
# =====================================================================

arrow_scale_ABC.src <- 0.60

pca_arrows_ABC.src <-
  
  pca_loadings_ABC.src %>%
  
  mutate(
    
    Arrow_PC1 = PC1 * arrow_scale_ABC.src,
    
    Arrow_PC2 = PC2 * arrow_scale_ABC.src,
    
    Genus_Label = ifelse(
      Genus == "Escherichia-Shigella",
      "Escherichia/Shigella",
      Genus
    )
  )

label_dx_2A.src <- c(
  Acinetobacter = 0.23,
  Enterobacter = -0.23,
  Enterococcus = 0.08,
  `Escherichia-Shigella` = 0.08,
  Klebsiella = -0.075,
  Pseudomonas = 0.16,
  Staphylococcus = -0.12
)

label_dy_2A.src <- c(
  Acinetobacter = 0.07,
  Enterobacter = -0.06,
  Enterococcus = 0.07,
  `Escherichia-Shigella` = 0.075,
  Klebsiella = 0.07,
  Pseudomonas = -0.08,
  Staphylococcus = -0.085
)

pca_arrows_ABC.src$Label_PC1 <-
  pca_arrows_ABC.src$Arrow_PC1 +
  unname(
    label_dx_2A.src[pca_arrows_ABC.src$Genus]
  )

pca_arrows_ABC.src$Label_PC2 <-
  pca_arrows_ABC.src$Arrow_PC2 +
  unname(
    label_dy_2A.src[pca_arrows_ABC.src$Genus]
  )

stopifnot(
  nrow(pca_arrows_ABC.src) == 7,
  all(is.finite(pca_arrows_ABC.src$Label_PC1)),
  all(is.finite(pca_arrows_ABC.src$Label_PC2))
)


# =====================================================================
# 23. VERIFY GROUP ELLIPSES
# =====================================================================

ellipse_valid_ABC.src <- vapply(
  
  split(
    pca_scores_ABC.src,
    pca_scores_ABC.src$Group
  ),
  
  function(dat) {
    
    xy <- as.matrix(dat[, c("PC1", "PC2")])
    
    if (nrow(xy) < 4) {
      return(FALSE)
    }
    
    covariance_matrix <- stats::cov(xy)
    
    all(is.finite(covariance_matrix)) &&
      qr(covariance_matrix)$rank == 2
    
  },
  
  logical(1)
)

stopifnot(all(ellipse_valid_ABC.src))


# =====================================================================
# 24. GENERATE FIGURE 2A
# =====================================================================

Figure_2A_ABC.src <- ggplot(
  
  pca_scores_ABC.src,
  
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
    segments = 51,
    alpha = 0.15,
    linewidth = 0.90
  ) +
  
  geom_point(
    size = 3.5,
    alpha = 0.90
  ) +
  
  geom_segment(
    
    data = pca_arrows_ABC.src,
    
    aes(
      x = 0,
      y = 0,
      xend = Arrow_PC1,
      yend = Arrow_PC2
    ),
    
    inherit.aes = FALSE,
    
    colour = "#202020",
    
    linewidth = 0.80,
    
    arrow = grid::arrow(
      length = grid::unit(0.24, "cm"),
      type = "closed"
    )
  ) +
  
  geom_text(
    
    data = pca_arrows_ABC.src,
    
    aes(
      x = Label_PC1,
      y = Label_PC2,
      label = Genus_Label
    ),
    
    inherit.aes = FALSE,
    
    fontface = "italic",
    
    colour = "black",
    
    size = 5
  ) +
  
  scale_colour_manual(
    values = pca_colors.src,
    breaks = group_order.src,
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = pca_colors.src,
    breaks = group_order.src,
    drop = FALSE
  ) +
  
  scale_x_continuous(
    breaks = seq(-1.0, 1.5, by = 0.5)
  ) +
  
  scale_y_continuous(
    breaks = seq(-1.5, 1.0, by = 0.5)
  ) +
  
  labs(
    
    title = "PCA of ESKAPE-associated genera",
    
    x = sprintf(
      "PC1 (%.2f%%)",
      PC1_percent_ABC.src
    ),
    
    y = sprintf(
      "PC2 (%.2f%%)",
      PC2_percent_ABC.src
    ),
    
    colour = "Group",
    
    fill = "Group"
  ) +
  
  theme_classic(
    base_size = 14,
    base_family = "sans"
  ) +
  
  theme(
    
    plot.title = element_text(
      size = 20,
      face = "bold",
      colour = "black",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    
    axis.title.x = element_text(
      size = 15,
      face = "bold",
      colour = "black",
      margin = margin(t = 7)
    ),
    
    axis.title.y = element_text(
      size = 15,
      face = "bold",
      colour = "black",
      margin = margin(r = 7)
    ),
    
    axis.text.x = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.75
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.65
    ),
    
    axis.ticks.length = grid::unit(2, "mm"),
    
    legend.title = element_text(
      size = 14,
      face = "bold",
      colour = "black"
    ),
    
    legend.text = element_text(
      size = 13,
      colour = "black"
    ),
    
    legend.position = "right",
    
    legend.key.size = grid::unit(0.65, "cm"),
    
    legend.key = element_blank(),
    
    panel.grid.major = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.border = element_blank(),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(10, 12, 10, 12)
  )


# =====================================================================
# 25. PRESERVE ORIGINAL PCA AXIS LIMITS
# =====================================================================

ellipse_coordinates_ABC.src <-
  ggplot_build(Figure_2A_ABC.src)$data[[1]]

stopifnot(
  nrow(ellipse_coordinates_ABC.src) > 0,
  length(unique(ellipse_coordinates_ABC.src$group)) == 3,
  all(is.finite(ellipse_coordinates_ABC.src$x)),
  all(is.finite(ellipse_coordinates_ABC.src$y))
)

pca_x_values.src <- c(
  pca_scores_ABC.src$PC1,
  pca_arrows_ABC.src$Arrow_PC1,
  ellipse_coordinates_ABC.src$x,
  0
)

pca_y_values.src <- c(
  pca_scores_ABC.src$PC2,
  pca_arrows_ABC.src$Arrow_PC2,
  ellipse_coordinates_ABC.src$y,
  0
)

pca_xlim_ABC.src <- range(
  c(
    -1.36,
    1.48,
    min(pca_x_values.src) - 0.05,
    max(pca_x_values.src) + 0.05
  )
)

pca_ylim_ABC.src <- range(
  c(
    -1.52,
    1.26,
    min(pca_y_values.src) - 0.05,
    max(pca_y_values.src) + 0.05
  )
)

Figure_2A_ABC.src <-
  Figure_2A_ABC.src +
  
  coord_cartesian(
    xlim = pca_xlim_ABC.src,
    ylim = pca_ylim_ABC.src,
    expand = FALSE
  )

pca_eskape_biplot_ABC.src <-
  Figure_2A_ABC.src


# =====================================================================
# 26. VERIFY PCA AGAINST ORIGINAL FIGURE
# =====================================================================

PCA_Reference_Check_ABC.src <- data.frame(
  
  Component = c("PC1", "PC2"),
  
  Reference_Percent = c(42.78, 21.32),
  
  Calculated_Percent = round(
    pca_variance_ABC.src[1:2],
    2
  )
)

PCA_Reference_Check_ABC.src$Matches_Reference <-
  
  abs(
    PCA_Reference_Check_ABC.src$Reference_Percent -
      PCA_Reference_Check_ABC.src$Calculated_Percent
  ) < 1e-8

print(PCA_Reference_Check_ABC.src)

if (!all(PCA_Reference_Check_ABC.src$Matches_Reference)) {
  
  stop(
    "Calculated PCA variance differs from the reference figure.",
    call. = FALSE
  )
}


# =====================================================================
# =====================================================================
#
# FIGURE 2B
# LOG-TRANSFORMED RELATIVE ABUNDANCE VIOLIN PLOTS
#
# =====================================================================
# =====================================================================


# =====================================================================
# 27. PREPARE LONG-FORMAT RELATIVE ABUNDANCE DATA
# =====================================================================

eskape_relative_matrix_2B_ABC.src <-
  whole_microbiome_RA_ABC.src

eskape_abundance_2B_ABC.src <-
  
  as.data.frame(
    eskape_relative_matrix_2B_ABC.src,
    check.names = FALSE
  ) %>%
  
  tibble::rownames_to_column("SampleID") %>%
  
  tidyr::pivot_longer(
    cols = all_of(eskape_genera.src),
    names_to = "Genus",
    values_to = "Relative_Abundance"
  ) %>%
  
  left_join(
    
    metadata_ABC.src %>%
      dplyr::select(
        SampleID,
        Group,
        ESKAPE_Status
      ),
    
    by = "SampleID"
  ) %>%
  
  mutate(
    
    Genus = factor(
      Genus,
      levels = eskape_genera.src
    ),
    
    Group = factor(
      Group,
      levels = group_order.src
    ),
    
    Log10_RelAbundance = log10(
      Relative_Abundance + pseudocount.src
    )
  )

stopifnot(
  
  nrow(eskape_abundance_2B_ABC.src) == 574,
  
  !anyNA(eskape_abundance_2B_ABC.src),
  
  !anyDuplicated(
    eskape_abundance_2B_ABC.src[
      c("SampleID", "Genus")
    ]
  ),
  
  all(
    table(eskape_abundance_2B_ABC.src$Genus) == 82
  ),
  
  all(
    eskape_abundance_2B_ABC.src$Log10_RelAbundance[
      eskape_abundance_2B_ABC.src$Relative_Abundance == 0
    ] == -6
  )
)


# =====================================================================
# 28. CALCULATE GROUP-SPECIFIC ARITHMETIC MEANS
# =====================================================================

mean_abundance_2B_ABC.src <-
  
  eskape_abundance_2B_ABC.src %>%
  
  group_by(Genus, Group) %>%
  
  summarise(
    
    N = n(),
    
    Mean_Relative_Abundance =
      mean(Relative_Abundance),
    
    SD_Relative_Abundance =
      sd(Relative_Abundance),
    
    SE_Relative_Abundance =
      SD_Relative_Abundance / sqrt(N),
    
    Median_Relative_Abundance =
      median(Relative_Abundance),
    
    IQR_Relative_Abundance =
      IQR(Relative_Abundance),
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    
    Mean_Relative_Abundance_Percent =
      Mean_Relative_Abundance * 100,
    
    Log10_Mean_Abundance = log10(
      Mean_Relative_Abundance + pseudocount.src
    )
  )

stopifnot(
  nrow(mean_abundance_2B_ABC.src) == 21
)

print(
  mean_abundance_2B_ABC.src,
  n = Inf,
  width = Inf
)


# =====================================================================
# 29. DEFINE STATISTICAL FUNCTIONS
# =====================================================================

run_kw.src <- function(x, g) {
  
  if (length(unique(x)) < 2) {
    
    return(
      list(
        statistic = 0,
        parameter = length(unique(g)) - 1,
        p.value = 1
      )
    )
  }
  
  stats::kruskal.test(x, g)
}

run_dunn.src <- function(x, g) {
  
  if (length(unique(x)) < 2) {
    
    return(
      data.frame(
        Comparison = c(
          "A - B",
          "A - C",
          "B - C"
        ),
        Z = c(0, 0, 0),
        P.unadj = c(1, 1, 1),
        P.adj = c(1, 1, 1)
      )
    )
  }
  
  FSA::dunnTest(
    x = x,
    g = g,
    method = "bh",
    two.sided = TRUE
  )$res
}


# =====================================================================
# 30. GENUS-SPECIFIC KRUSKAL-WALLIS TESTS
# =====================================================================

kw_results_2B_ABC.src <-
  
  bind_rows(
    
    lapply(
      
      eskape_genera.src,
      
      function(g) {
        
        dat <- eskape_abundance_2B_ABC.src %>%
          filter(Genus == g)
        
        stopifnot(
          nrow(dat) == 82,
          
          identical(
            as.integer(table(dat$Group)),
            c(15L, 23L, 44L)
          )
        )
        
        test <- run_kw.src(
          dat$Log10_RelAbundance,
          dat$Group
        )
        
        data.frame(
          
          Genus = g,
          
          N = nrow(dat),
          
          KW_H = unname(test$statistic),
          
          df = unname(test$parameter),
          
          KW_p = test$p.value,
          
          Test_Status = ifelse(
            length(unique(dat$Log10_RelAbundance)) < 2,
            "All values tied",
            "Test completed"
          )
        )
      }
    )
    
  ) %>%
  
  mutate(
    
    FDR = p.adjust(
      KW_p,
      method = "BH"
    ),
    
    Genus = factor(
      Genus,
      levels = eskape_genera.src
    ),
    
    Significance = case_when(
      FDR <= 0.0001 ~ "****",
      FDR <= 0.001 ~ "***",
      FDR <= 0.01 ~ "**",
      FDR <= 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

print(kw_results_2B_ABC.src)


# =====================================================================
# 31. DUNN POST-HOC TESTS
# =====================================================================

significant_genera_2B_ABC.src <- as.character(
  
  kw_results_2B_ABC.src$Genus[
    kw_results_2B_ABC.src$FDR < 0.05
  ]
)

dunn_results_2B_ABC.src <- data.frame(
  Genus = character(),
  Comparison = character(),
  Z = numeric(),
  P.unadj = numeric(),
  P.adj = numeric(),
  stringsAsFactors = FALSE
)

if (length(significant_genera_2B_ABC.src) > 0) {
  
  dunn_results_2B_ABC.src <- bind_rows(
    
    lapply(
      
      significant_genera_2B_ABC.src,
      
      function(g) {
        
        dat <- eskape_abundance_2B_ABC.src %>%
          filter(Genus == g)
        
        result <- run_dunn.src(
          dat$Log10_RelAbundance,
          dat$Group
        )
        
        stopifnot(nrow(result) == 3)
        
        result$Genus <- g
        
        result %>%
          dplyr::select(
            Genus,
            Comparison,
            Z,
            P.unadj,
            P.adj
          )
      }
    )
  )
}

dunn_results_2B_ABC.src <-
  
  dunn_results_2B_ABC.src %>%
  
  mutate(
    
    group1 = trimws(
      sub(" - .*", "", Comparison)
    ),
    
    group2 = trimws(
      sub(".* - ", "", Comparison)
    ),
    
    Significance = case_when(
      P.adj < 0.0001 ~ "****",
      P.adj < 0.001 ~ "***",
      P.adj < 0.01 ~ "**",
      P.adj < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    
    Genus = factor(
      Genus,
      levels = eskape_genera.src
    )
  )

print(dunn_results_2B_ABC.src)


# =====================================================================
# 32. PREPARE SIGNIFICANT PAIRWISE BRACKETS
# =====================================================================

pairwise_plot_2B_ABC.src <-
  
  dunn_results_2B_ABC.src %>%
  
  filter(P.adj < 0.05) %>%
  
  mutate(
    
    x1 = match(group1, group_order.src),
    
    x2 = match(group2, group_order.src),
    
    xmin = pmin(x1, x2),
    
    xmax = pmax(x1, x2),
    
    xmid = (xmin + xmax) / 2,
    
    Bracket_Length = xmax - xmin
    
  ) %>%
  
  group_by(Genus) %>%
  
  arrange(
    Bracket_Length,
    xmin,
    .by_group = TRUE
  ) %>%
  
  mutate(
    
    y_position =
      10 + (row_number() - 1) * 2.5,
    
    tip_position =
      y_position - 0.30,
    
    text_position =
      y_position + 0.25
    
  ) %>%
  
  ungroup()


# =====================================================================
# 33. PREPARE KRUSKAL-WALLIS AND FDR LABELS
# =====================================================================

format_p_2B.src <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return(sprintf("%.2e", p))
  }
  
  format(
    signif(p, 3),
    scientific = FALSE,
    trim = TRUE
  )
}

kw_annotation_2B_ABC.src <-
  
  kw_results_2B_ABC.src %>%
  
  mutate(
    
    Annotation = paste0(
      
      "KW p = ",
      
      vapply(
        KW_p,
        format_p_2B.src,
        character(1)
      ),
      
      "\nFDR = ",
      
      vapply(
        FDR,
        format_p_2B.src,
        character(1)
      )
    ),
    
    x_position = 2,
    
    y_position = 18
  )

facet_limits_2B_ABC.src <- data.frame(
  
  Genus = factor(
    eskape_genera.src,
    levels = eskape_genera.src
  ),
  
  Group = factor(
    rep("B", 7),
    levels = group_order.src
  ),
  
  Upper_Y = rep(20, 7)
)


# =====================================================================
# 34. GENERATE FIGURE 2B
# =====================================================================

Figure_2B_ABC.src <- ggplot(
  
  eskape_abundance_2B_ABC.src,
  
  aes(
    x = Group,
    y = Log10_RelAbundance,
    fill = Group
  )
  
) +
  
  geom_violin(
    trim = FALSE,
    scale = "area",
    width = 0.80,
    alpha = 0.45,
    colour = "#333333",
    linewidth = 0.55
  ) +
  
  geom_point(
    
    aes(colour = Group),
    
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = 123
    ),
    
    size = 1.65,
    
    alpha = 0.75
  ) +
  
  geom_point(
    
    data = mean_abundance_2B_ABC.src,
    
    aes(
      x = Group,
      y = Log10_Mean_Abundance,
      colour = Group,
      fill = Group
    ),
    
    inherit.aes = FALSE,
    
    shape = 23,
    
    size = 3.30,
    
    stroke = 0.65,
    
    alpha = 1
  ) +
  
  geom_text(
    
    data = kw_annotation_2B_ABC.src,
    
    aes(
      x = x_position,
      y = y_position,
      label = Annotation
    ),
    
    inherit.aes = FALSE,
    
    fontface = "bold",
    
    colour = "black",
    
    size = 4,
    
    lineheight = 1.05
  ) +
  
  geom_blank(
    
    data = facet_limits_2B_ABC.src,
    
    aes(
      x = Group,
      y = Upper_Y
    ),
    
    inherit.aes = FALSE
  ) +
  
  facet_wrap(
    ~ Genus,
    ncol = 3,
    scales = "free_y",
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    breaks = group_order.src,
    drop = FALSE
  ) +
  
  scale_colour_manual(
    values = group_colors.src,
    breaks = group_order.src,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    limits = group_order.src,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    
    breaks = seq(-30, 30, by = 10),
    
    expand = expansion(
      mult = c(0.02, 0.05)
    )
  ) +
  
  labs(
    
    title = paste(
      "Log-transformed relative abundance",
      "of ESKAPE-associated genera"
    ),
    
    x = "Group",
    
    y = expression(
      Log[10]("Relative abundance" + 10^{-6})
    )
  ) +
  
  theme_classic(
    base_size = 13,
    base_family = "sans"
  ) +
  
  theme(
    
    plot.title = element_text(
      size = 17,
      face = "plain",
      hjust = 0,
      colour = "black",
      margin = margin(b = 8)
    ),
    
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.80
    ),
    
    strip.text = element_text(
      size = 14,
      face = "bold",
      colour = "black",
      margin = margin(t = 5, b = 5)
    ),
    
    axis.title.x = element_text(
      size = 15,
      face = "bold",
      colour = "black",
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 15,
      face = "plain",
      colour = "black",
      margin = margin(r = 8)
    ),
    
    axis.text.x = element_text(
      size = 12,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 12,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.65
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.55
    ),
    
    axis.ticks.length = grid::unit(1.5, "mm"),
    
    panel.spacing.x = grid::unit(0.65, "lines"),
    
    panel.spacing.y = grid::unit(0.50, "lines"),
    
    panel.grid.major = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.border = element_blank(),
    
    legend.position = "none",
    
    plot.margin = margin(10, 12, 10, 10)
  )


# =====================================================================
# 35. ADD SIGNIFICANT DUNN PAIRWISE BRACKETS
# =====================================================================

if (nrow(pairwise_plot_2B_ABC.src) > 0) {
  
  Figure_2B_ABC.src <-
    
    Figure_2B_ABC.src +
    
    geom_segment(
      
      data = pairwise_plot_2B_ABC.src,
      
      aes(
        x = xmin,
        xend = xmax,
        y = y_position,
        yend = y_position
      ),
      
      inherit.aes = FALSE,
      
      colour = "black",
      
      linewidth = 0.45
    ) +
    
    geom_segment(
      
      data = pairwise_plot_2B_ABC.src,
      
      aes(
        x = xmin,
        xend = xmin,
        y = y_position,
        yend = tip_position
      ),
      
      inherit.aes = FALSE,
      
      colour = "black",
      
      linewidth = 0.45
    ) +
    
    geom_segment(
      
      data = pairwise_plot_2B_ABC.src,
      
      aes(
        x = xmax,
        xend = xmax,
        y = y_position,
        yend = tip_position
      ),
      
      inherit.aes = FALSE,
      
      colour = "black",
      
      linewidth = 0.45
    ) +
    
    geom_text(
      
      data = pairwise_plot_2B_ABC.src,
      
      aes(
        x = xmid,
        y = text_position,
        label = Significance
      ),
      
      inherit.aes = FALSE,
      
      fontface = "bold",
      
      colour = "black",
      
      size = 5
    )
}

violin_eskape_2B_ABC.src <-
  Figure_2B_ABC.src


# =====================================================================
# 36. FIGURE 2B DESCRIPTIVE STATISTICS
# =====================================================================

Figure_2B_Descriptive_Statistics_ABC.src <-
  
  eskape_abundance_2B_ABC.src %>%
  
  group_by(Genus, Group) %>%
  
  summarise(
    
    N = n(),
    
    Present_N = sum(Relative_Abundance > 0),
    
    Absent_N = sum(Relative_Abundance == 0),
    
    Prevalence_Percent = 100 * Present_N / N,
    
    Mean_RA = mean(Relative_Abundance),
    
    Mean_RA_Percent = Mean_RA * 100,
    
    SD_RA = sd(Relative_Abundance),
    
    SE_RA = SD_RA / sqrt(N),
    
    Median_RA = median(Relative_Abundance),
    
    Q1_RA = quantile(
      Relative_Abundance,
      0.25,
      names = FALSE
    ),
    
    Q3_RA = quantile(
      Relative_Abundance,
      0.75,
      names = FALSE
    ),
    
    IQR_RA = IQR(Relative_Abundance),
    
    Minimum_RA = min(Relative_Abundance),
    
    Maximum_RA = max(Relative_Abundance),
    
    Mean_Log10_RA = mean(Log10_RelAbundance),
    
    Log10_Mean_RA = log10(
      Mean_RA + pseudocount.src
    ),
    
    .groups = "drop"
  )

Figure_2B_Kruskal_Wallis_ABC.src <-
  kw_results_2B_ABC.src

Figure_2B_Dunn_ABC.src <-
  dunn_results_2B_ABC.src

Figure_2B_Mean_Abundance_ABC.src <-
  mean_abundance_2B_ABC.src

Figure_2B_Participant_Abundance_ABC.src <-
  eskape_abundance_2B_ABC.src

Figure_2B_Relative_Abundance_ABC.src <-
  
  as.data.frame(
    eskape_relative_matrix_2B_ABC.src,
    check.names = FALSE
  ) %>%
  
  tibble::rownames_to_column("SampleID") %>%
  
  left_join(
    
    metadata_ABC.src %>%
      dplyr::select(
        SampleID,
        Group,
        ESKAPE_Status,
        Total_ESKAPE_Reads
      ),
    
    by = "SampleID"
    
  ) %>%
  
  relocate(
    Group,
    ESKAPE_Status,
    Total_ESKAPE_Reads,
    .after = SampleID
  )

print(
  Figure_2B_Descriptive_Statistics_ABC.src,
  n = Inf,
  width = Inf
)


# =====================================================================
# =====================================================================
#
# FIGURE 2C
# HEATMAP OF ESKAPE RELATIVE ABUNDANCE
#
# =====================================================================
# =====================================================================


# =====================================================================
# 37. ORDER PARTICIPANTS ACCORDING TO CLINICAL GROUP
# =====================================================================

sample_order_2C_ABC.src <- order(
  metadata_ABC.src$Group,
  metadata_ABC.src$SampleID
)

heat_metadata_2C_ABC.src <- metadata_ABC.src[
  sample_order_2C_ABC.src,
  ,
  drop = FALSE
]

eskape_relative_matrix_2C_ABC.src <-
  whole_microbiome_RA_ABC.src

heat_matrix_final_2C_ABC.src <- t(
  
  eskape_relative_matrix_2C_ABC.src[
    heat_metadata_2C_ABC.src$SampleID,
    eskape_genera.src,
    drop = FALSE
  ]
)

stopifnot(
  
  identical(
    dim(heat_matrix_final_2C_ABC.src),
    c(7L, 82L)
  ),
  
  identical(
    colnames(heat_matrix_final_2C_ABC.src),
    heat_metadata_2C_ABC.src$SampleID
  ),
  
  identical(
    rownames(heat_matrix_final_2C_ABC.src),
    eskape_genera.src
  ),
  
  all(is.finite(heat_matrix_final_2C_ABC.src))
)

zero_heatmap_ids_2C_ABC.src <-
  
  colnames(heat_matrix_final_2C_ABC.src)[
    colSums(heat_matrix_final_2C_ABC.src) == 0
  ]

stopifnot(
  setequal(
    zero_heatmap_ids_2C_ABC.src,
    zero_sample_ids_ABC.src
  )
)


# =====================================================================
# 38. PREPARE GROUP ANNOTATION
# =====================================================================

heat_group_2C_ABC.src <- factor(
  heat_metadata_2C_ABC.src$Group,
  levels = group_order.src
)

names(heat_group_2C_ABC.src) <-
  colnames(heat_matrix_final_2C_ABC.src)

top_annotation_2C_ABC.src <-
  
  ComplexHeatmap::HeatmapAnnotation(
    
    Group = heat_group_2C_ABC.src,
    
    col = list(
      Group = group_colors.src
    ),
    
    which = "column",
    
    annotation_name_side = "left",
    
    annotation_name_rot = 0,
    
    annotation_name_gp = grid::gpar(
      fontsize = 10,
      fontface = "bold",
      col = "black"
    ),
    
    simple_anno_size = grid::unit(4, "mm"),
    
    border = TRUE,
    
    show_annotation_name = TRUE,
    
    show_legend = TRUE,
    
    annotation_legend_param = list(
      
      Group = list(
        
        title = "Group",
        
        at = c("A", "B", "C"),
        
        labels = c("A", "B", "C"),
        
        title_gp = grid::gpar(
          fontsize = 10,
          fontface = "bold"
        ),
        
        labels_gp = grid::gpar(
          fontsize = 9
        ),
        
        grid_height = grid::unit(3.5, "mm"),
        
        grid_width = grid::unit(3.5, "mm")
      )
    )
  )


# =====================================================================
# 39. DEFINE ORIGINAL HEATMAP COLOUR GRADIENT
# =====================================================================

heat_col_fun_2C_ABC.src <- circlize::colorRamp2(
  
  c(
    0,
    0.2,
    0.4,
    0.6,
    0.8,
    1.0
  ),
  
  c(
    "#2166AC",
    "#67A9CF",
    "#F7F7F7",
    "#FEE08B",
    "#FDAE61",
    "#D73027"
  ),
  
  space = "LAB"
)


# =====================================================================
# 40. GENERATE FIGURE 2C
# =====================================================================

Figure_2C_ABC.src <- ComplexHeatmap::Heatmap(
  
  heat_matrix_final_2C_ABC.src,
  
  name = "Relative abundance",
  
  col = heat_col_fun_2C_ABC.src,
  
  na_col = "#D9D9D9",
  
  top_annotation = top_annotation_2C_ABC.src,
  
  cluster_rows = FALSE,
  
  row_order = seq_len(
    nrow(heat_matrix_final_2C_ABC.src)
  ),
  
  show_row_dend = FALSE,
  
  show_row_names = TRUE,
  
  row_names_side = "left",
  
  row_names_rot = 0,
  
  row_names_gp = grid::gpar(
    fontsize = 11,
    fontface = "italic",
    col = "black"
  ),
  
  row_names_max_width = grid::unit(55, "mm"),
  
  cluster_columns = FALSE,
  
  column_order = seq_len(
    ncol(heat_matrix_final_2C_ABC.src)
  ),
  
  show_column_dend = FALSE,
  
  show_column_names = TRUE,
  
  column_names_side = "bottom",
  
  column_names_rot = 90,
  
  column_names_gp = grid::gpar(
    fontsize = 7,
    col = "black"
  ),
  
  column_names_max_height = grid::unit(15, "mm"),
  
  column_split = NULL,
  
  row_split = NULL,
  
  rect_gp = grid::gpar(
    col = "#17365D",
    lwd = 0.45
  ),
  
  border = TRUE,
  
  border_gp = grid::gpar(
    col = "#17365D",
    lwd = 0.6
  ),
  
  width = grid::unit(
    ncol(heat_matrix_final_2C_ABC.src) * 4,
    "mm"
  ),
  
  height = grid::unit(63, "mm"),
  
  column_title =
    "Relative abundance of ESKAPE genera",
  
  column_title_side = "top",
  
  column_title_gp = grid::gpar(
    fontsize = 14,
    fontface = "bold",
    col = "black"
  ),
  
  show_heatmap_legend = TRUE,
  
  heatmap_legend_param = list(
    
    title = "Relative abundance",
    
    at = c(0, 0.2, 0.4, 0.6, 0.8, 1),
    
    labels = c(
      "0.0",
      "0.2",
      "0.4",
      "0.6",
      "0.8",
      "1.0"
    ),
    
    direction = "vertical",
    
    title_position = "topleft",
    
    title_gp = grid::gpar(
      fontsize = 10,
      fontface = "bold",
      col = "black"
    ),
    
    labels_gp = grid::gpar(
      fontsize = 9,
      col = "black"
    ),
    
    legend_height = grid::unit(50, "mm"),
    
    grid_width = grid::unit(4, "mm"),
    
    border = "#17365D"
  ),
  
  use_raster = FALSE
)

heatmap_eskape_2C_ABC.src <-
  Figure_2C_ABC.src


# =====================================================================
# 41. DEFINE HEATMAP DRAWING FUNCTION
# =====================================================================

draw_heatmap_2C_ABC.src <- function() {
  
  ComplexHeatmap::draw(
    
    Figure_2C_ABC.src,
    
    heatmap_legend_side = "right",
    
    annotation_legend_side = "right",
    
    merge_legends = FALSE,
    
    legend_grouping = "original",
    
    padding = grid::unit(
      c(5, 5, 5, 5),
      "mm"
    )
  )
}


# =====================================================================
# 42. VERIFY CUMULATIVE ABUNDANCE FROM HEATMAP
# =====================================================================

ECB_from_heatmap_2C_ABC.src <-
  colSums(heat_matrix_final_2C_ABC.src)

ECB_reference_2C_ABC.src <-
  total_eskape_ABC.src / sample_totals_ABC.src

stopifnot(
  isTRUE(
    all.equal(
      
      ECB_from_heatmap_2C_ABC.src,
      
      ECB_reference_2C_ABC.src[
        names(ECB_from_heatmap_2C_ABC.src)
      ],
      
      tolerance = 1e-12
    )
  )
)


# =====================================================================
# =====================================================================
#
# FIGURE 2D
# CUMULATIVE RELATIVE ABUNDANCE OF ESKAPE GENERA
#
# =====================================================================
# =====================================================================


# =====================================================================
# 43. CALCULATE CUMULATIVE RELATIVE ABUNDANCE
# =====================================================================

ECB_2D_ABC.src <-
  rowSums(whole_microbiome_RA_ABC.src)

stopifnot(
  isTRUE(
    all.equal(
      ECB_2D_ABC.src,
      total_eskape_ABC.src / sample_totals_ABC.src,
      tolerance = 1e-12
    )
  )
)


# =====================================================================
# 44. PREPARE PARTICIPANT-LEVEL ECB DATA
# =====================================================================

ECB_data_2D_ABC.src <- data.frame(
  
  SampleID = rownames(genus_counts_ABC.src),
  
  Group = metadata_ABC.src$Group,
  
  Total_Microbiome_Reads =
    unname(sample_totals_ABC.src),
  
  Total_ESKAPE_Reads =
    unname(total_eskape_ABC.src),
  
  ESKAPE_Status = metadata_ABC.src$ESKAPE_Status,
  
  Total_ESKAPE_Relative_Abundance =
    unname(ECB_2D_ABC.src),
  
  stringsAsFactors = FALSE
  
) %>%
  
  mutate(
    
    Group = factor(
      Group,
      levels = group_order.src
    ),
    
    ECB_Percent =
      Total_ESKAPE_Relative_Abundance * 100
    
  ) %>%
  
  arrange(
    Group,
    SampleID
  )

stopifnot(
  nrow(ECB_data_2D_ABC.src) == 82,
  !anyNA(ECB_data_2D_ABC.src),
  !anyDuplicated(ECB_data_2D_ABC.src$SampleID),
  
  sum(
    ECB_data_2D_ABC.src$Total_ESKAPE_Relative_Abundance == 0
  ) == 5
)


# =====================================================================
# 45. CALCULATE GROUP-SPECIFIC ECB DESCRIPTIVE STATISTICS
# =====================================================================

ECB_summary_2D_ABC.src <-
  
  ECB_data_2D_ABC.src %>%
  
  group_by(Group) %>%
  
  summarise(
    
    N = n(),
    
    Positive_ESKAPE_N = sum(
      Total_ESKAPE_Relative_Abundance > 0
    ),
    
    Zero_ESKAPE_N = sum(
      Total_ESKAPE_Relative_Abundance == 0
    ),
    
    Mean = mean(
      Total_ESKAPE_Relative_Abundance
    ),
    
    SD = sd(
      Total_ESKAPE_Relative_Abundance
    ),
    
    SE = SD / sqrt(N),
    
    Median = median(
      Total_ESKAPE_Relative_Abundance
    ),
    
    Q1 = quantile(
      Total_ESKAPE_Relative_Abundance,
      0.25,
      names = FALSE
    ),
    
    Q3 = quantile(
      Total_ESKAPE_Relative_Abundance,
      0.75,
      names = FALSE
    ),
    
    IQR = IQR(
      Total_ESKAPE_Relative_Abundance
    ),
    
    Minimum = min(
      Total_ESKAPE_Relative_Abundance
    ),
    
    Maximum = max(
      Total_ESKAPE_Relative_Abundance
    ),
    
    Mean_Percent = Mean * 100,
    
    Median_Percent = Median * 100,
    
    .groups = "drop"
  )

print(
  ECB_summary_2D_ABC.src,
  n = Inf,
  width = Inf
)


# =====================================================================
# 46. KRUSKAL-WALLIS TEST
# =====================================================================

KW_test_2D_ABC.src <- run_kw.src(
  
  ECB_data_2D_ABC.src$Total_ESKAPE_Relative_Abundance,
  
  ECB_data_2D_ABC.src$Group
)

KW_H_2D_ABC.src <-
  unname(KW_test_2D_ABC.src$statistic)

KW_df_2D_ABC.src <-
  unname(KW_test_2D_ABC.src$parameter)

KW_p_2D_ABC.src <-
  KW_test_2D_ABC.src$p.value

Kruskal_Wallis_Table_2D_ABC.src <- data.frame(
  
  Metric = "ESKAPE Colonisation Burden",
  
  N_A = sum(ECB_data_2D_ABC.src$Group == "A"),
  
  N_B = sum(ECB_data_2D_ABC.src$Group == "B"),
  
  N_C = sum(ECB_data_2D_ABC.src$Group == "C"),
  
  Total_N = nrow(ECB_data_2D_ABC.src),
  
  H = KW_H_2D_ABC.src,
  
  df = KW_df_2D_ABC.src,
  
  p = KW_p_2D_ABC.src
)

print(Kruskal_Wallis_Table_2D_ABC.src)


# =====================================================================
# 47. DUNN POST-HOC TEST WITH BH ADJUSTMENT
# =====================================================================

dunn_results_2D_ABC.src <- run_dunn.src(
  
  ECB_data_2D_ABC.src$Total_ESKAPE_Relative_Abundance,
  
  ECB_data_2D_ABC.src$Group
)

stopifnot(
  
  nrow(dunn_results_2D_ABC.src) == 3,
  
  isTRUE(
    all.equal(
      
      dunn_results_2D_ABC.src$P.adj,
      
      p.adjust(
        dunn_results_2D_ABC.src$P.unadj,
        method = "BH"
      ),
      
      tolerance = 1e-12
    )
  )
)

print(dunn_results_2D_ABC.src)


# =====================================================================
# 48. PREPARE PAIRWISE COMPARISON TABLE
# =====================================================================

comparison_parts_2D_ABC.src <- strsplit(
  
  as.character(dunn_results_2D_ABC.src$Comparison),
  
  split = " - ",
  
  fixed = TRUE
)

stopifnot(
  
  all(lengths(comparison_parts_2D_ABC.src) == 2),
  
  all(
    trimws(
      unlist(comparison_parts_2D_ABC.src)
    ) %in% group_order.src
  )
)

group1_index_2D_ABC.src <- vapply(
  
  comparison_parts_2D_ABC.src,
  
  function(x) {
    min(match(trimws(x), group_order.src))
  },
  
  integer(1)
)

group2_index_2D_ABC.src <- vapply(
  
  comparison_parts_2D_ABC.src,
  
  function(x) {
    max(match(trimws(x), group_order.src))
  },
  
  integer(1)
)

pairwise_results_2D_ABC.src <-
  
  dunn_results_2D_ABC.src %>%
  
  mutate(
    
    group1 =
      group_order.src[group1_index_2D_ABC.src],
    
    group2 =
      group_order.src[group2_index_2D_ABC.src],
    
    Significance = case_when(
      P.adj <= 0.0001 ~ "****",
      P.adj <= 0.001 ~ "***",
      P.adj <= 0.01 ~ "**",
      P.adj <= 0.05 ~ "*",
      TRUE ~ "NS"
    )
  ) %>%
  
  arrange(
    group1,
    group2
  )


# =====================================================================
# 49. CALCULATE PAIRWISE CLIFF'S DELTA
# =====================================================================

pairwise_results_2D_ABC.src$Cliffs_Delta <-
  
  vapply(
    
    seq_len(nrow(pairwise_results_2D_ABC.src)),
    
    function(i) {
      
      x <- ECB_data_2D_ABC.src$
        Total_ESKAPE_Relative_Abundance[
          
          ECB_data_2D_ABC.src$Group ==
            pairwise_results_2D_ABC.src$group1[i]
        ]
      
      y <- ECB_data_2D_ABC.src$
        Total_ESKAPE_Relative_Abundance[
          
          ECB_data_2D_ABC.src$Group ==
            pairwise_results_2D_ABC.src$group2[i]
        ]
      
      mean(
        sign(
          outer(
            x,
            y,
            FUN = "-"
          )
        )
      )
    },
    
    numeric(1)
  )

pairwise_results_2D_ABC.src <-
  
  pairwise_results_2D_ABC.src %>%
  
  mutate(
    
    Effect_Size = case_when(
      
      abs(Cliffs_Delta) < 0.147 ~ "Negligible",
      
      abs(Cliffs_Delta) < 0.330 ~ "Small",
      
      abs(Cliffs_Delta) < 0.474 ~ "Medium",
      
      TRUE ~ "Large"
    )
  )

print(pairwise_results_2D_ABC.src)


# =====================================================================
# 50. PREPARE ORIGINAL STATISTICAL BRACKET POSITIONS
# =====================================================================

bracket_positions_2D_ABC.src <- data.frame(
  
  group1 = c("A", "A", "B"),
  
  group2 = c("B", "C", "C"),
  
  x1 = c(1, 1, 2),
  
  x2 = c(2, 3, 3),
  
  y = c(1.13, 1.43, 1.28)
)

format_p_2D.src <- function(p) {
  
  if (p < 0.00001) {
    
    return(
      formatC(
        p,
        format = "e",
        digits = 2
      )
    )
  }
  
  formatC(
    p,
    format = "f",
    digits = 5
  )
}

KW_label_2D_ABC.src <- paste0(
  
  "Kruskal-Wallis p = ",
  
  format_p_2D.src(KW_p_2D_ABC.src)
)

pairwise_plot_2D_ABC.src <-
  
  pairwise_results_2D_ABC.src %>%
  
  left_join(
    
    bracket_positions_2D_ABC.src,
    
    by = c("group1", "group2")
    
  ) %>%
  
  mutate(
    
    P_label = paste0(
      
      "p = ",
      
      vapply(
        P.adj,
        format_p_2D.src,
        character(1)
      )
    ),
    
    label_y = y + 0.025
  )

stopifnot(
  nrow(pairwise_plot_2D_ABC.src) == 3,
  !anyNA(pairwise_plot_2D_ABC.src)
)


# =====================================================================
# 51. GENERATE FIGURE 2D
# =====================================================================

Figure_2D_ABC.src <- ggplot(
  
  ECB_data_2D_ABC.src,
  
  aes(
    x = Group,
    y = Total_ESKAPE_Relative_Abundance,
    fill = Group
  )
  
) +
  
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 1,
    colour = "black",
    linewidth = 0.65
  ) +
  
  geom_point(
    
    aes(colour = Group),
    
    position = position_jitter(
      width = 0.08,
      height = 0,
      seed = 123
    ),
    
    size = 2,
    
    alpha = 0.85
  ) +
  
  annotate(
    
    "text",
    
    x = 2,
    
    y = 1.63,
    
    label = KW_label_2D_ABC.src,
    
    size = 4,
    
    fontface = "bold",
    
    colour = "black"
  ) +
  
  geom_segment(
    
    data = pairwise_plot_2D_ABC.src,
    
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
    
    data = pairwise_plot_2D_ABC.src,
    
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
    
    data = pairwise_plot_2D_ABC.src,
    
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
  
  geom_text(
    
    data = pairwise_plot_2D_ABC.src,
    
    aes(
      x = (x1 + x2) / 2,
      y = label_y,
      label = P_label
    ),
    
    inherit.aes = FALSE,
    
    size = 3.5,
    
    colour = "black"
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    limits = group_order.src,
    drop = FALSE
  ) +
  
  scale_colour_manual(
    values = group_colors.src,
    limits = group_order.src,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    limits = group_order.src,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    
    breaks = seq(
      0,
      2,
      by = 0.5
    ),
    
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  coord_cartesian(
    ylim = c(-0.08, 2.34),
    clip = "off"
  ) +
  
  labs(
    x = "Group",
    y = "Cumulative relative abundance"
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
    
    panel.grid.major = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(
      10, 10, 10, 10
    )
  )

figure_2D_ABC.src <-
  Figure_2D_ABC.src


# =====================================================================
# 52. COMPILE FIGURE 2D STATISTICAL TABLES
# =====================================================================

Figure_2D_Participant_ECB_ABC.src <-
  ECB_data_2D_ABC.src

Figure_2D_Descriptive_Statistics_ABC.src <-
  ECB_summary_2D_ABC.src

Figure_2D_Kruskal_Wallis_ABC.src <-
  Kruskal_Wallis_Table_2D_ABC.src

Figure_2D_Dunn_ABC.src <-
  pairwise_results_2D_ABC.src


# =====================================================================
# =====================================================================
#
# FINAL VALIDATION OF ALL FOUR FIGURES
#
# =====================================================================
# =====================================================================


# =====================================================================
# 53. PARTICIPANT RETENTION TABLE
# =====================================================================

Participant_Retention_ABC.src <-
  
  metadata_ABC.src %>%
  
  group_by(Group) %>%
  
  summarise(
    
    Total_N = n(),
    
    Positive_ESKAPE = sum(
      ESKAPE_Status == "Positive"
    ),
    
    Zero_ESKAPE = sum(
      ESKAPE_Status == "Zero"
    ),
    
    Total_ESKAPE_Reads = sum(
      Total_ESKAPE_Reads
    ),
    
    .groups = "drop"
  )

print(Participant_Retention_ABC.src)


# =====================================================================
# 54. GENUS-SPECIFIC PARTICIPANT RETENTION
# =====================================================================

Figure_2B_Participant_Retention_ABC.src <-
  
  eskape_abundance_2B_ABC.src %>%
  
  group_by(Genus, Group) %>%
  
  summarise(
    
    N = n(),
    
    Present_N = sum(Relative_Abundance > 0),
    
    Absent_N = sum(Relative_Abundance == 0),
    
    Zero_ESKAPE_N = sum(ESKAPE_Status == "Zero"),
    
    .groups = "drop"
  )

stopifnot(
  
  nrow(Figure_2B_Participant_Retention_ABC.src) == 21,
  
  all(
    Figure_2B_Participant_Retention_ABC.src$N ==
      
      unname(
        c(A = 15L, B = 23L, C = 44L)[
          as.character(
            Figure_2B_Participant_Retention_ABC.src$Group
          )
        ]
      )
  )
)


# =====================================================================
# 55. VERIFY PLOT CONSTRUCTION
# =====================================================================

Figure_2B_Build_ABC.src <- ggplot_build(
  Figure_2B_ABC.src
)

Figure_2D_Build_ABC.src <- ggplot_build(
  Figure_2D_ABC.src
)

stopifnot(
  
  nrow(
    Figure_2B_Build_ABC.src$layout$layout
  ) == 7,
  
  nrow(
    Figure_2B_Build_ABC.src$data[[2]]
  ) == 574,
  
  nrow(
    Figure_2B_Build_ABC.src$data[[3]]
  ) == 21,
  
  nrow(
    Figure_2D_Build_ABC.src$data[[1]]
  ) == 3,
  
  nrow(
    Figure_2D_Build_ABC.src$data[[2]]
  ) == 82,
  
  sum(
    Figure_2D_Build_ABC.src$data[[2]]$y == 0
  ) == 5
)


# =====================================================================
# 56. VERIFY CONSISTENCY ACROSS ALL FOUR FIGURES
# =====================================================================

stopifnot(
  
  nrow(genus_counts_ABC.src) == 82,
  
  ncol(genus_counts_ABC.src) == 7,
  
  nrow(pca_scores_ABC.src) == 82,
  
  nrow(eskape_abundance_2B_ABC.src) == 574,
  
  ncol(heat_matrix_final_2C_ABC.src) == 82,
  
  nrow(ECB_data_2D_ABC.src) == 82,
  
  setequal(
    pca_scores_ABC.src$SampleID,
    sample_names(ps_ABC_final)
  ),
  
  setequal(
    ECB_data_2D_ABC.src$SampleID,
    sample_names(ps_ABC_final)
  ),
  
  setequal(
    colnames(heat_matrix_final_2C_ABC.src),
    sample_names(ps_ABC_final)
  ),
  
  isTRUE(
    all.equal(
      
      colSums(heat_matrix_final_2C_ABC.src)[
        names(ECB_2D_ABC.src)
      ],
      
      ECB_2D_ABC.src,
      
      tolerance = 1e-12
    )
  )
)


# =====================================================================
# 57. FINAL PCA STATISTICS
# =====================================================================

PCA_Statistics_ABC.src <- data.frame(
  
  Input_Object = "ps_ABC_final",
  
  Total_N = nrow(genus_counts_ABC.src),
  
  Included_N = nrow(pca_scores_ABC.src),
  
  Excluded_N =
    nrow(genus_counts_ABC.src) -
    nrow(pca_scores_ABC.src),
  
  Positive_ESKAPE_N =
    sum(nonzero_eskape_ABC.src),
  
  Zero_ESKAPE_N =
    sum(zero_eskape_ABC.src),
  
  N_A = sum(metadata_ABC.src$Group == "A"),
  
  N_B = sum(metadata_ABC.src$Group == "B"),
  
  N_C = sum(metadata_ABC.src$Group == "C"),
  
  Genera_N = ncol(genus_counts_ABC.src),
  
  PC1_Eigenvalue = pca_eigenvalues_ABC.src[1],
  
  PC2_Eigenvalue = pca_eigenvalues_ABC.src[2],
  
  PC1_Percent = pca_variance_ABC.src[1],
  
  PC2_Percent = pca_variance_ABC.src[2],
  
  Combined_Percent = sum(
    pca_variance_ABC.src[1:2]
  ),
  
  Centered = TRUE,
  
  Scaled = FALSE,
  
  Transformation = "Hellinger",
  
  Normalization =
    "Within-ESKAPE relative abundance",
  
  Zero_Profile_Treatment =
    "Retained as all-zero Hellinger profiles",
  
  Envfit_Permutations = 999,
  
  PERMANOVA_Permutations = 9999
)


# =====================================================================
# 58. DISPLAY ALL FINAL STATISTICAL RESULTS
# =====================================================================

cat("\nFIGURE 2A: PCA VARIANCE\n")

print(PCA_Variance_Table_ABC.src)


cat("\nFIGURE 2A: PCA LOADING COEFFICIENTS\n")

print(PCA_Loadings_Table_ABC.src)


cat("\nFIGURE 2A: ENVFIT STATISTICS\n")

print(Envfit_Statistics_ABC.src)


cat("\nFIGURE 2A: PERMANOVA\n")

print(PCA_PERMANOVA_ABC.src)

print(
  as_tibble(PCA_PERMANOVA_Table_ABC.src),
  width = Inf
)


cat("\nFIGURE 2A: PCA STATISTICS\n")

print(
  as_tibble(PCA_Statistics_ABC.src),
  width = Inf
)


cat("\nFIGURE 2B: KRUSKAL-WALLIS AND FDR\n")

print(Figure_2B_Kruskal_Wallis_ABC.src)


cat("\nFIGURE 2B: DUNN POST-HOC TESTS\n")

print(Figure_2B_Dunn_ABC.src)


cat("\nFIGURE 2B: DESCRIPTIVE STATISTICS\n")

print(
  Figure_2B_Descriptive_Statistics_ABC.src,
  n = Inf,
  width = Inf
)


cat("\nFIGURE 2D: ECB DESCRIPTIVE STATISTICS\n")

print(
  Figure_2D_Descriptive_Statistics_ABC.src,
  n = Inf,
  width = Inf
)


cat("\nFIGURE 2D: KRUSKAL-WALLIS TEST\n")

print(Figure_2D_Kruskal_Wallis_ABC.src)


cat("\nFIGURE 2D: DUNN TESTS AND CLIFF'S DELTA\n")

print(
  as_tibble(Figure_2D_Dunn_ABC.src),
  n = Inf,
  width = Inf
)


cat("\nPARTICIPANT RETENTION\n")

print(Participant_Retention_ABC.src)


cat("\nTOTAL ESKAPE-ASSOCIATED READS\n")

print(sum(genus_counts_ABC.src))


cat("\nGENUS-SPECIFIC READ TOTALS\n")

print(colSums(genus_counts_ABC.src))


cat("\nFINAL PCA REFERENCE CHECK\n")

print(PCA_Reference_Check_ABC.src)


cat("\nParticipant and matrix validation checks passed.\n")

cat("\nAll 82 participants retained.\n")

cat("\nAll five zero-ESKAPE participants retained.\n")

cat("\nD42 excluded.\n")

cat("\nChecking reference figure statistics before display/export.\n")


# =====================================================================
# 59. VERIFY STATISTICS AGAINST ORIGINAL FIGURES
#
# Reference values are used ONLY for validation.
# All statistics are recalculated from ps_ABC_final.
# =====================================================================

Reference_Check_2B.src <- data.frame(
  
  Genus = eskape_genera.src,
  
  Reference_KW_p = c(
    "0.0425",
    "0.0635",
    "0.109",
    "3.32e-06",
    "0.0876",
    "0.52",
    "0.599"
  ),
  
  Reference_FDR = c(
    "0.148",
    "0.148",
    "0.153",
    "2.32e-05",
    "0.153",
    "0.599",
    "0.599"
  ),
  
  stringsAsFactors = FALSE
)

k2b <- match(
  
  Reference_Check_2B.src$Genus,
  
  as.character(kw_results_2B_ABC.src$Genus)
)

Reference_Check_2B.src$Calculated_KW_p <- vapply(
  
  kw_results_2B_ABC.src$KW_p[k2b],
  
  format_p_2B.src,
  
  character(1)
)

Reference_Check_2B.src$Calculated_FDR <- vapply(
  
  kw_results_2B_ABC.src$FDR[k2b],
  
  format_p_2B.src,
  
  character(1)
)

Reference_Check_2B.src$Match <- with(
  
  Reference_Check_2B.src,
  
  as.numeric(Reference_KW_p) ==
    as.numeric(Calculated_KW_p) &
    
    as.numeric(Reference_FDR) ==
    as.numeric(Calculated_FDR)
)

print(Reference_Check_2B.src)


# ---------------------------------------------------------------------
# VERIFY FIGURE 2D
# ---------------------------------------------------------------------

Reference_Check_2D.src <- data.frame(
  
  Test = c(
    "Kruskal-Wallis",
    "A-B",
    "A-C",
    "B-C"
  ),
  
  Reference_p = c(
    0.00374,
    0.56053,
    0.01398,
    0.01676
  )
)

keys_2D.src <- paste(
  
  pairwise_results_2D_ABC.src$group1,
  
  pairwise_results_2D_ABC.src$group2,
  
  sep = "-"
)

Reference_Check_2D.src$Calculated_p <- c(
  
  KW_p_2D_ABC.src,
  
  pairwise_results_2D_ABC.src$P.adj[
    
    match(
      c("A-B", "A-C", "B-C"),
      keys_2D.src
    )
  ]
)

Reference_Check_2D.src$Match <- with(
  
  Reference_Check_2D.src,
  
  round(Calculated_p, 5) == Reference_p
)

print(Reference_Check_2D.src)


# ---------------------------------------------------------------------
# VERIFY FIGURE 2B SIGNIFICANCE BRACKETS
# ---------------------------------------------------------------------

reference_brackets_2B.src <- c(
  "Escherichia-Shigella:1:3:****",
  "Escherichia-Shigella:2:3:***"
)

calculated_brackets_2B.src <- with(
  
  pairwise_plot_2B_ABC.src,
  
  paste(
    as.character(Genus),
    xmin,
    xmax,
    Significance,
    sep = ":"
  )
)

stopifnot(
  
  isTRUE(
    all(PCA_Reference_Check_ABC.src$Matches_Reference)
  ),
  
  isTRUE(
    all(Reference_Check_2B.src$Match)
  ),
  
  isTRUE(
    all(Reference_Check_2D.src$Match)
  ),
  
  length(calculated_brackets_2B.src) == 2L,
  
  setequal(
    calculated_brackets_2B.src,
    reference_brackets_2B.src
  )
)

cat("\nAll reference statistical checks passed.\n")


# =====================================================================
# DISPLAY ALL FOUR FINAL FIGURES
# =====================================================================

print(Figure_2A_ABC.src)

print(Figure_2B_ABC.src)

draw_heatmap_2C_ABC.src()

print(Figure_2D_ABC.src)


# =====================================================================
# 60. EXPORT ALL FOUR FIGURES AT ORIGINAL TIFF DIMENSIONS
# =====================================================================

if (export_figures_2A_to_2D.src) {
  
  dir.create(
    output_dir_2A_to_2D.src,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  export_gg_2.src <- function(plot, filename) {
    
    ggplot2::ggsave(
      
      filename = file.path(
        output_dir_2A_to_2D.src,
        filename
      ),
      
      plot = plot,
      
      width = 3140 / 300,
      
      height = 2278 / 300,
      
      units = "in",
      
      dpi = 300,
      
      device = "tiff",
      
      compression = "lzw",
      
      bg = "white"
    )
  }
  
  
  # FIGURE 2A
  
  export_gg_2.src(
    Figure_2A_ABC.src,
    "Figure_2A_Reproduced.tiff"
  )
  
  
  # FIGURE 2B
  
  export_gg_2.src(
    Figure_2B_ABC.src,
    "Figure_2B_Reproduced.tiff"
  )
  
  
  # FIGURE 2C
  
  grDevices::tiff(
    
    file.path(
      output_dir_2A_to_2D.src,
      "Figure_2C_Reproduced.tiff"
    ),
    
    width = 5850,
    
    height = 3930,
    
    units = "px",
    
    res = 300,
    
    compression = "lzw",
    
    bg = "white"
  )
  
  tryCatch(
    
    draw_heatmap_2C_ABC.src(),
    
    finally = grDevices::dev.off()
  )
  
  
  # FIGURE 2D
  
  export_gg_2.src(
    Figure_2D_ABC.src,
    "Figure_2D_Reproduced.tiff"
  )
}


# =====================================================================
# 61. RECORD SOFTWARE AND PACKAGE VERSIONS
# =====================================================================

sessionInfo()


# =====================================================================
# END OF SCRIPT
# =====================================================================