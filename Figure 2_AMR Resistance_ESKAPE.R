suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})


###############################################################################
# 1. INPUT VALIDATION
###############################################################################

if (!exists("rgi_ABC.src", envir = .GlobalEnv)) {
  stop("Object rgi_ABC.src was not found.")
}

if (!exists("ps.src", envir = .GlobalEnv)) {
  stop("Object ps.src was not found.")
}

if (!inherits(ps.src, "phyloseq")) {
  stop("ps.src must be a phyloseq object.")
}

if (!is.data.frame(rgi_ABC.src)) {
  stop("rgi_ABC.src must be a data.frame or tibble.")
}

required_RGI_columns.src <- c(
  "Contig",
  "Drug Class",
  "Antibiotic"
)

missing_RGI_columns.src <- setdiff(
  required_RGI_columns.src,
  colnames(rgi_ABC.src)
)

if (length(missing_RGI_columns.src) > 0L) {
  stop(
    "Missing RGI columns: ",
    paste(missing_RGI_columns.src, collapse = ", ")
  )
}

if (is.null(sample_data(ps.src, errorIfNULL = FALSE))) {
  stop("ps.src does not contain sample metadata.")
}

if (is.null(tax_table(ps.src, errorIfNULL = FALSE))) {
  stop("ps.src does not contain a taxonomy table.")
}

if (is.null(otu_table(ps.src, errorIfNULL = FALSE))) {
  stop("ps.src does not contain an OTU table.")
}

if (!"Group" %in% colnames(sample_data(ps.src))) {
  stop("The sample metadata must contain a column named Group.")
}

if (!"Genus" %in% colnames(tax_table(ps.src))) {
  stop("The taxonomy table must contain a column named Genus.")
}


###############################################################################
# 2. SETTINGS
###############################################################################

group_order.src <- c(
  "A",
  "B",
  "C"
)

group_colors.src <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)

genus_order.src <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

output_dir.src <- "ESKAPE_RGI_Figures_2E_2F_2G"

if (!dir.exists(output_dir.src)) {
  dir.create(
    output_dir.src,
    recursive = TRUE
  )
}

set.seed(123)


###############################################################################
# 3. SAMPLE METADATA
###############################################################################

# Convert phyloseq sample_data to a plain base data.frame.
# This avoids passing the S4 sample_data object into tibble functions.

metadata_object.src <- sample_data(ps.src)

metadata.src <- methods::as(
  metadata_object.src,
  "data.frame"
)

metadata.src <- base::data.frame(
  metadata.src,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

class(metadata.src) <- "data.frame"

metadata.src$Sample <- rownames(metadata.src)

metadata.src$Sample <- as.character(
  metadata.src$Sample
)

metadata.src$Group <- trimws(
  as.character(metadata.src$Group)
)

if (anyNA(metadata.src$Sample) ||
    any(metadata.src$Sample == "")) {
  stop("Missing sample names in sample_data(ps.src).")
}

if (anyDuplicated(metadata.src$Sample)) {
  stop("Duplicate sample names in sample_data(ps.src).")
}

# Retain only the three specified groups.

metadata.src <- metadata.src[
  metadata.src$Group %in% group_order.src,
  ,
  drop = FALSE
]

if (nrow(metadata.src) == 0L) {
  stop("No samples with Group A, B or C were found.")
}

metadata.src$Group <- factor(
  metadata.src$Group,
  levels = group_order.src
)

group_counts.src <- table(
  factor(
    metadata.src$Group,
    levels = group_order.src
  )
)

if (any(group_counts.src == 0L)) {
  stop(
    "At least one group is absent. Observed groups: ",
    paste(
      names(group_counts.src)[group_counts.src > 0],
      collapse = ", "
    )
  )
}

metadata.src <- metadata.src[
  order(
    metadata.src$Group,
    metadata.src$Sample
  ),
  ,
  drop = FALSE
]

cat("\n========== SAMPLE COUNTS ==========\n")
print(group_counts.src)


###############################################################################
# 4. OTU COUNT MATRIX
###############################################################################

otu_count.src <- as(
  otu_table(ps.src),
  "matrix"
)

# Ensure rows = samples and columns = ASVs.

if (taxa_are_rows(ps.src)) {
  otu_count.src <- t(otu_count.src)
}

storage.mode(otu_count.src) <- "numeric"

if (is.null(rownames(otu_count.src)) ||
    is.null(colnames(otu_count.src))) {
  stop("The OTU matrix must have sample names and ASV names.")
}

if (anyDuplicated(rownames(otu_count.src))) {
  stop("Duplicate sample names in the OTU matrix.")
}

if (anyDuplicated(colnames(otu_count.src))) {
  stop("Duplicate ASV names in the OTU matrix.")
}

if (any(!is.finite(otu_count.src))) {
  stop("The OTU matrix contains NA, NaN or infinite values.")
}

if (any(otu_count.src < 0)) {
  stop("The OTU matrix contains negative values.")
}

missing_samples.src <- setdiff(
  metadata.src$Sample,
  rownames(otu_count.src)
)

if (length(missing_samples.src) > 0L) {
  stop(
    "Metadata samples missing from the OTU matrix: ",
    paste(missing_samples.src, collapse = ", ")
  )
}

# Retain samples in metadata order.

otu_count.src <- otu_count.src[
  metadata.src$Sample,
  ,
  drop = FALSE
]

sample_total_reads.src <- rowSums(
  otu_count.src
)

if (any(!is.finite(sample_total_reads.src)) ||
    any(sample_total_reads.src <= 0)) {
  stop("One or more samples have zero or invalid library sizes.")
}

# Relative abundance matrix.

otu_rel.src <- sweep(
  otu_count.src,
  MARGIN = 1,
  STATS = sample_total_reads.src,
  FUN = "/"
)

if (any(!is.finite(otu_rel.src))) {
  stop("Non-finite values found in the relative abundance matrix.")
}


###############################################################################
# 5. TAXONOMY TABLE
###############################################################################

taxonomy_matrix.src <- as(
  tax_table(ps.src),
  "matrix"
)

taxonomy.src <- base::as.data.frame(
  taxonomy_matrix.src,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

taxonomy.src$ASV <- rownames(taxonomy.src)

taxonomy.src$Genus <- as.character(
  taxonomy.src$Genus
)

taxonomy.src$Genus[
  is.na(taxonomy.src$Genus) |
    trimws(taxonomy.src$Genus) == ""
] <- "Unclassified"

taxonomy.src <- taxonomy.src %>%
  transmute(
    ASV = as.character(ASV),
    Genus = trimws(Genus)
  )

if (anyDuplicated(taxonomy.src$ASV)) {
  stop("Duplicate ASV identifiers in the taxonomy table.")
}


###############################################################################
# 6. CLEAN RGI ANNOTATIONS
###############################################################################

rgi_clean.src <- rgi_ABC.src %>%
  transmute(
    Contig = trimws(as.character(Contig)),
    Drug_Class_raw = as.character(`Drug Class`),
    Antibiotic_raw = as.character(Antibiotic)
  ) %>%
  filter(
    !is.na(Contig),
    Contig != ""
  )

# Drug Class annotations.

rgi_class.src <- rgi_clean.src %>%
  filter(
    !is.na(Drug_Class_raw),
    trimws(Drug_Class_raw) != ""
  ) %>%
  tidyr::separate_rows(
    Drug_Class_raw,
    sep = "\\s*[;|]\\s*"
  ) %>%
  transmute(
    Contig,
    Drug_Class = trimws(Drug_Class_raw)
  ) %>%
  filter(
    !is.na(Drug_Class),
    Drug_Class != ""
  ) %>%
  distinct(
    Contig,
    Drug_Class
  )

# Antibiotic annotations.

rgi_antibiotic.src <- rgi_clean.src %>%
  filter(
    !is.na(Antibiotic_raw),
    trimws(Antibiotic_raw) != ""
  ) %>%
  tidyr::separate_rows(
    Antibiotic_raw,
    sep = "\\s*[;|]\\s*"
  ) %>%
  transmute(
    Contig,
    Antibiotic = trimws(Antibiotic_raw)
  ) %>%
  filter(
    !is.na(Antibiotic),
    Antibiotic != ""
  ) %>%
  distinct(
    Contig,
    Antibiotic
  )

if (nrow(rgi_class.src) == 0L) {
  stop("No valid Drug Class annotations were found.")
}

if (nrow(rgi_antibiotic.src) == 0L) {
  stop("No valid Antibiotic annotations were found.")
}

# Match RGI Contigs to ASVs in the phyloseq object.

matched_class.src <- rgi_class.src %>%
  filter(
    Contig %in% colnames(otu_count.src)
  )

matched_antibiotic.src <- rgi_antibiotic.src %>%
  filter(
    Contig %in% colnames(otu_count.src)
  )

if (nrow(matched_class.src) == 0L) {
  stop("No RGI Drug Class Contigs match taxa_names(ps.src).")
}

if (nrow(matched_antibiotic.src) == 0L) {
  stop("No RGI Antibiotic Contigs match taxa_names(ps.src).")
}

cat("\n========== RGI MAPPING VALIDATION ==========\n")

cat(
  "RGI input records:",
  nrow(rgi_ABC.src),
  "\n"
)

cat(
  "Unique RGI Contigs:",
  dplyr::n_distinct(rgi_clean.src$Contig),
  "\n"
)

cat(
  "Unique ASV-Drug Class pairs:",
  nrow(rgi_class.src),
  "\n"
)

cat(
  "Matched ASV-Drug Class pairs:",
  nrow(matched_class.src),
  "\n"
)

cat(
  "Unique ASV-Antibiotic pairs:",
  nrow(rgi_antibiotic.src),
  "\n"
)

cat(
  "Matched ASV-Antibiotic pairs:",
  nrow(matched_antibiotic.src),
  "\n"
)


###############################################################################
# 7. FIGURE 2E
# COMMUNITY-LEVEL PREDICTED AMR SCORE
###############################################################################

# For each sample:
# 1. Sum raw read counts for ASVs belonging to each Drug Class.
# 2. Include zero contributions for absent Drug Classes.
# 3. Calculate the arithmetic mean across Drug Classes.

drug_class_order.src <- sort(
  unique(matched_class.src$Drug_Class)
)

n_drug_classes.src <- length(
  drug_class_order.src
)

if (n_drug_classes.src == 0L) {
  stop("No Drug Classes are available for Figure 2E.")
}

class_contribution_matrix.src <- matrix(
  0,
  nrow = nrow(otu_count.src),
  ncol = n_drug_classes.src,
  dimnames = list(
    rownames(otu_count.src),
    drug_class_order.src
  )
)

for (j in seq_along(drug_class_order.src)) {
  
  this_class.src <- drug_class_order.src[j]
  
  this_asvs.src <- unique(
    matched_class.src$Contig[
      matched_class.src$Drug_Class == this_class.src
    ]
  )
  
  this_asvs.src <- intersect(
    this_asvs.src,
    colnames(otu_count.src)
  )
  
  if (length(this_asvs.src) > 0L) {
    
    class_contribution_matrix.src[, j] <- rowSums(
      otu_count.src[
        ,
        this_asvs.src,
        drop = FALSE
      ],
      na.rm = TRUE
    )
    
  }
}

figure2E_scores.src <- data.frame(
  Sample = rownames(class_contribution_matrix.src),
  Weighted_Predicted_AMR_Score = rowMeans(
    class_contribution_matrix.src
  ),
  stringsAsFactors = FALSE
) %>%
  left_join(
    metadata.src[, c("Sample", "Group"), drop = FALSE],
    by = "Sample"
  )

figure2E_scores.src$Group <- factor(
  figure2E_scores.src$Group,
  levels = group_order.src
)

if (anyNA(figure2E_scores.src$Group)) {
  stop("Some Figure 2E samples did not map to a group.")
}

if (any(!is.finite(
  figure2E_scores.src$Weighted_Predicted_AMR_Score
))) {
  stop("Invalid Figure 2E score values.")
}

kw_2E.src <- stats::kruskal.test(
  Weighted_Predicted_AMR_Score ~ Group,
  data = figure2E_scores.src
)

cat("\n========== FIGURE 2E RESULTS ==========\n")

print(
  figure2E_scores.src %>%
    group_by(Group) %>%
    summarise(
      N = n(),
      Mean = mean(Weighted_Predicted_AMR_Score),
      Median = median(Weighted_Predicted_AMR_Score),
      IQR = IQR(Weighted_Predicted_AMR_Score),
      .groups = "drop"
    )
)

cat(
  "Kruskal-Wallis p-value:",
  signif(kw_2E.src$p.value, 5),
  "\n"
)

cat(
  "Number of Drug Classes:",
  n_drug_classes.src,
  "\n"
)

# Figure 2E plot.

p_2E.src <- ggplot(
  figure2E_scores.src,
  aes(
    x = Group,
    y = Weighted_Predicted_AMR_Score,
    fill = Group
  )
) +
  
  geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    alpha = 0.65,
    color = "#333333",
    linewidth = 0.65
  ) +
  
  geom_jitter(
    aes(color = Group),
    width = 0.075,
    height = 0,
    size = 2.0,
    alpha = 0.72
  ) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3.2,
    fill = "white",
    color = "black",
    stroke = 0.8
  ) +
  
  annotate(
    "text",
    x = 2,
    y = 3850,
    label = paste0(
      "Kruskal-Wallis p = ",
      format.pval(
        kw_2E.src$p.value,
        digits = 3,
        eps = 0.001
      )
    ),
    fontface = "bold",
    size = 4
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_color_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_x_discrete(
    limits = group_order.src,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 4000, by = 500),
    expand = expansion(
      mult = c(0, 0.015)
    )
  ) +
  
  coord_cartesian(
    ylim = c(0, 4000),
    clip = "on"
  ) +
  
  labs(
    title = "Community-level predicted AMR score",
    x = NULL,
    y = "Weighted predicted AMR score"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    axis.title = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(
      color = "black",
      size = 10
    ),
    legend.position = "none",
    plot.margin = margin(8, 12, 8, 8)
  )


###############################################################################
# 8. FIGURE 2F
# PCA OF ABUNDANCE-WEIGHTED RGI ANNOTATION SCORES
###############################################################################

pca_input_2F.src <- class_contribution_matrix.src

# Remove zero-variance Drug Class columns.

pca_sd_2F.src <- apply(
  pca_input_2F.src,
  2,
  stats::sd
)

keep_2F.src <- is.finite(pca_sd_2F.src) &
  pca_sd_2F.src > 0

if (sum(keep_2F.src) < 2L) {
  stop(
    "Fewer than two variable Drug Classes are available for PCA."
  )
}

pca_input_2F.src <- pca_input_2F.src[
  ,
  keep_2F.src,
  drop = FALSE
]

if (nrow(pca_input_2F.src) < 3L) {
  stop("At least three samples are required for PCA.")
}

# PCA.

pca_2F.src <- stats::prcomp(
  pca_input_2F.src,
  center = TRUE,
  scale. = TRUE
)

pca_variance_2F.src <- (
  pca_2F.src$sdev^2 /
    sum(pca_2F.src$sdev^2)
) * 100

if (length(pca_variance_2F.src) < 2L) {
  stop("PCA did not return two principal components.")
}

pc1_percent_2F.src <- pca_variance_2F.src[1]
pc2_percent_2F.src <- pca_variance_2F.src[2]

pca_scores_2F.src <- base::as.data.frame(
  pca_2F.src$x[, 1:2, drop = FALSE]
)

pca_scores_2F.src$Sample <- rownames(
  pca_scores_2F.src
)

pca_scores_2F.src <- pca_scores_2F.src %>%
  left_join(
    metadata.src[, c("Sample", "Group"), drop = FALSE],
    by = "Sample"
  )

pca_scores_2F.src$Group <- factor(
  pca_scores_2F.src$Group,
  levels = group_order.src
)

if (anyNA(pca_scores_2F.src$Group)) {
  stop("Some PCA samples did not map to a group.")
}

cat("\n========== FIGURE 2F PCA ==========\n")

cat(
  "PC1:",
  round(pc1_percent_2F.src, 2),
  "%\n"
)

cat(
  "PC2:",
  round(pc2_percent_2F.src, 2),
  "%\n"
)

cat("Reference PC1: 37.4%\n")
cat("Reference PC2: 11.98%\n")

# PCA plot.

p_2F.src <- ggplot(
  pca_scores_2F.src,
  aes(
    x = PC1,
    y = PC2,
    color = Group,
    fill = Group
  )
) +
  
  stat_ellipse(
    geom = "polygon",
    type = "t",
    level = 0.95,
    alpha = 0.15,
    linewidth = 0.65,
    show.legend = FALSE
  ) +
  
  geom_point(
    size = 2.6,
    alpha = 0.90
  ) +
  
  scale_color_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = group_colors.src,
    drop = FALSE
  ) +
  
  coord_cartesian(
    xlim = c(-13.8, 11.0),
    ylim = c(-5.5, 7.1)
  ) +
  
  labs(
    title = "PCA of Abundance-Weighted RGI Annotation Scores",
    x = paste0(
      "PC1 (",
      sprintf("%.1f", pc1_percent_2F.src),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      sprintf("%.2f", pc2_percent_2F.src),
      "%)"
    ),
    color = "Group",
    fill = "Group"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    axis.title = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(
      color = "black",
      size = 10
    ),
    legend.title = element_text(
      face = "bold",
      size = 11
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.position = "right",
    plot.margin = margin(8, 10, 8, 8)
  )


###############################################################################
# 9. FIGURE 2G
# ANTIBIOTIC-ASSOCIATED ESKAPE RESISTANCE SCORES
###############################################################################

# Map unique ASV-antibiotic pairs to genus.

rgi_antibiotic_genus.src <- matched_antibiotic.src %>%
  left_join(
    taxonomy.src,
    by = c("Contig" = "ASV")
  ) %>%
  filter(
    Genus %in% genus_order.src
  ) %>%
  distinct(
    Contig,
    Genus,
    Antibiotic
  )

if (nrow(rgi_antibiotic_genus.src) == 0L) {
  stop("No ESKAPE genus-associated antibiotic annotations were found.")
}

antibiotic_order.src <- sort(
  unique(rgi_antibiotic_genus.src$Antibiotic)
)

annotated_asvs_2G.src <- unique(
  rgi_antibiotic_genus.src$Contig
)

annotated_asvs_2G.src <- intersect(
  annotated_asvs_2G.src,
  colnames(otu_rel.src)
)

if (length(annotated_asvs_2G.src) == 0L) {
  stop("No annotated ESKAPE ASVs are present in the abundance matrix.")
}

# Extract relative abundance of annotated ASVs.

rel_long_2G.src <- base::as.data.frame(
  otu_rel.src[
    ,
    annotated_asvs_2G.src,
    drop = FALSE
  ],
  check.names = FALSE
)

rel_long_2G.src$Sample <- rownames(
  rel_long_2G.src
)

rel_long_2G.src <- tidyr::pivot_longer(
  rel_long_2G.src,
  cols = -Sample,
  names_to = "ASV",
  values_to = "Relative_Abundance"
)

# Calculate sample-level genus-antibiotic contributions.

antibiotic_sample_contribution.src <- rel_long_2G.src %>%
  inner_join(
    rgi_antibiotic_genus.src,
    by = c("ASV" = "Contig")
  ) %>%
  group_by(
    Sample,
    Genus,
    Antibiotic
  ) %>%
  summarise(
    Weighted_Predicted_Score = sum(
      Relative_Abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

# Complete sample x genus x antibiotic combinations.
# Missing combinations are set to zero.

sample_genus_antibiotic_grid.src <- tidyr::expand_grid(
  Sample = metadata.src$Sample,
  Genus = genus_order.src,
  Antibiotic = antibiotic_order.src
)

antibiotic_sample_complete.src <- sample_genus_antibiotic_grid.src %>%
  left_join(
    antibiotic_sample_contribution.src,
    by = c(
      "Sample",
      "Genus",
      "Antibiotic"
    )
  ) %>%
  mutate(
    Weighted_Predicted_Score = tidyr::replace_na(
      Weighted_Predicted_Score,
      0
    )
  ) %>%
  left_join(
    metadata.src[, c("Sample", "Group"), drop = FALSE],
    by = "Sample"
  )

# Group-level arithmetic mean.

figure2G_data.src <- antibiotic_sample_complete.src %>%
  group_by(
    Group,
    Genus,
    Antibiotic
  ) %>%
  summarise(
    Weighted_Predicted_Score = mean(
      Weighted_Predicted_Score,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

if (nrow(figure2G_data.src) == 0L) {
  stop("Figure 2G data table is empty.")
}

max_score_2G.src <- max(
  figure2G_data.src$Weighted_Predicted_Score,
  na.rm = TRUE
)

if (!is.finite(max_score_2G.src) ||
    max_score_2G.src <= 0) {
  stop("All Figure 2G scores are zero or non-finite.")
}

# Normalize score to 0-1 for the colour scale.

figure2G_data.src <- figure2G_data.src %>%
  mutate(
    Normalized_Score =
      Weighted_Predicted_Score / max_score_2G.src,
    
    Group = factor(
      Group,
      levels = group_order.src
    ),
    
    Genus = factor(
      Genus,
      levels = genus_order.src
    ),
    
    Antibiotic = factor(
      Antibiotic,
      levels = rev(antibiotic_order.src)
    )
  )

# Cap only the bubble-size mapping at the reference legend maximum.
# The original Weighted_Predicted_Score is retained unchanged.

figure2G_data.src <- figure2G_data.src %>%
  mutate(
    Bubble_Size_Score = pmin(
      pmax(Weighted_Predicted_Score, 0),
      0.20
    )
  )

figure2G_plot.src <- figure2G_data.src %>%
  filter(
    Weighted_Predicted_Score > 0
  )

cat("\n========== FIGURE 2G ==========\n")

cat(
  "Number of antibiotics:",
  length(antibiotic_order.src),
  "\n"
)

cat(
  "ESKAPE genera detected:",
  paste(
    sort(unique(as.character(rgi_antibiotic_genus.src$Genus))),
    collapse = ", "
  ),
  "\n"
)

cat(
  "Maximum group-level score:",
  max_score_2G.src,
  "\n"
)

# Figure 2G bubble plot.

p_2G.src <- ggplot(
  figure2G_plot.src,
  aes(
    x = Genus,
    y = Antibiotic,
    size = Bubble_Size_Score,
    color = Normalized_Score
  )
) +
  
  geom_point(
    alpha = 0.90
  ) +
  
  facet_grid(
    . ~ Group,
    scales = "fixed",
    space = "fixed"
  ) +
  
  # IMPORTANT:
  # No oob argument is supplied to scale_size_continuous().
  # This avoids the unused-argument error from your ggplot2 version.
  
  scale_size_continuous(
    name = "Weighted predicted\nresistance score",
    limits = c(0, 0.20),
    breaks = c(
      0,
      0.05,
      0.10,
      0.15,
      0.20
    ),
    range = c(0.5, 5.5)
  ) +
  
  scale_color_gradientn(
    name = "Normalized score",
    colors = c(
      "#20B8E8",
      "#7B45E8",
      "#D02BE8"
    ),
    limits = c(0, 1),
    breaks = c(
      0,
      0.25,
      0.50,
      0.75,
      1
    )
  ) +
  
  scale_x_discrete(
    limits = genus_order.src,
    drop = FALSE
  ) +
  
  labs(
    title = paste(
      "Antibiotic-Associated Predicted Resistance",
      "Scores of ESKAPE Genera"
    ),
    x = "ESKAPE genera",
    y = "Antibiotics"
  ) +
  
  theme_bw(
    base_size = 10
  ) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    axis.title = element_text(
      face = "bold",
      size = 10
    ),
    
    axis.text.x = element_text(
      angle = 55,
      hjust = 1,
      vjust = 1,
      color = "black",
      size = 7.5
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 7
    ),
    
    strip.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.7
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 10,
      color = "black"
    ),
    
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    
    legend.title = element_text(
      face = "bold",
      size = 8
    ),
    
    legend.text = element_text(
      size = 7
    ),
    
    legend.position = "right",
    
    panel.spacing.x = grid::unit(
      0.08,
      "cm"
    ),
    
    plot.margin = margin(
      8,
      8,
      8,
      8
    )
  )


###############################################################################
# 10. SAVE FIGURES
###############################################################################

# Figure 2E

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2E_Weighted_Predicted_AMR_Score.pdf"
  ),
  plot = p_2E.src,
  width = 6,
  height = 6,
  units = "in"
)

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2E_Weighted_Predicted_AMR_Score.tiff"
  ),
  plot = p_2E.src,
  width = 6,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# Figure 2F

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2F_Abundance_Weighted_RGI_PCA.pdf"
  ),
  plot = p_2F.src,
  width = 10,
  height = 6,
  units = "in"
)

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2F_Abundance_Weighted_RGI_PCA.tiff"
  ),
  plot = p_2F.src,
  width = 10,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# Figure 2G

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2G_ESKAPE_Antibiotic_Bubble_Plot.pdf"
  ),
  plot = p_2G.src,
  width = 12,
  height = 8,
  units = "in"
)

ggsave(
  filename = file.path(
    output_dir.src,
    "Figure_2G_ESKAPE_Antibiotic_Bubble_Plot.tiff"
  ),
  plot = p_2G.src,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)


###############################################################################
# 11. EXPORT NUMERICAL TABLES
###############################################################################

utils::write.csv(
  figure2E_scores.src,
  file.path(
    output_dir.src,
    "Figure_2E_Sample_Scores.csv"
  ),
  row.names = FALSE
)

class_matrix_export.src <- base::as.data.frame(
  class_contribution_matrix.src,
  check.names = FALSE
)

class_matrix_export.src$Sample <- rownames(
  class_matrix_export.src
)

class_matrix_export.src <- class_matrix_export.src[
  ,
  c(
    "Sample",
    setdiff(
      colnames(class_matrix_export.src),
      "Sample"
    )
  ),
  drop = FALSE
]

utils::write.csv(
  class_matrix_export.src,
  file.path(
    output_dir.src,
    "Figure_2E_2F_Drug_Class_Matrix.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  pca_scores_2F.src,
  file.path(
    output_dir.src,
    "Figure_2F_PCA_Scores.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  figure2G_data.src,
  file.path(
    output_dir.src,
    "Figure_2G_Antibiotic_Scores.csv"
  ),
  row.names = FALSE
)

utils::write.csv(
  data.frame(
    Test = "Kruskal-Wallis",
    P_value = kw_2E.src$p.value
  ),
  file.path(
    output_dir.src,
    "Figure_2E_Statistics.csv"
  ),
  row.names = FALSE
)


###############################################################################
# 12. REPRODUCIBILITY INFORMATION
###############################################################################

capture.output(
  utils::sessionInfo(),
  file = file.path(
    output_dir.src,
    "R_Session_Information.txt"
  )
)

writeLines(
  c(
    paste("Run date:", as.character(Sys.time())),
    paste("Samples:", nrow(metadata.src)),
    paste("A samples:", sum(metadata.src$Group == "A")),
    paste("B samples:", sum(metadata.src$Group == "B")),
    paste("C samples:", sum(metadata.src$Group == "C")),
    paste("Drug Classes:", length(drug_class_order.src)),
    paste("Antibiotics:", length(antibiotic_order.src)),
    paste("Figure 2E KW p:", signif(kw_2E.src$p.value, 8)),
    paste("Figure 2F PC1:", signif(pc1_percent_2F.src, 8)),
    paste("Figure 2F PC2:", signif(pc2_percent_2F.src, 8))
  ),
  con = file.path(
    output_dir.src,
    "Analysis_Run_Summary.txt"
  )
)


###############################################################################
# 13. FINAL VALIDATION REPORT
###############################################################################

cat("\n")
cat("====================================================\n")
cat("          FIGURES 2E, 2F AND 2G COMPLETE             \n")
cat("====================================================\n")

cat("\nGROUP COUNTS:\n")
print(group_counts.src)

cat("\nFIGURE 2E SCORE SUMMARY:\n")
print(
  summary(
    figure2E_scores.src$Weighted_Predicted_AMR_Score
  )
)

cat("\nFIGURE 2E KRUSKAL-WALLIS:\n")
print(kw_2E.src)

cat("\nFIGURE 2F PCA VARIANCE:\n")
print(
  round(
    pca_variance_2F.src[
      1:min(5, length(pca_variance_2F.src))
    ],
    3
  )
)

cat("\nFIGURE 2G WEIGHTED SCORE RANGE:\n")
print(
  range(
    figure2G_data.src$Weighted_Predicted_Score,
    na.rm = TRUE
  )
)

cat("\nFIGURE 2G NORMALIZED SCORE RANGE:\n")
print(
  range(
    figure2G_data.src$Normalized_Score,
    na.rm = TRUE
  )
)

cat("\nOUTPUT DIRECTORY:\n")
cat(
  normalizePath(output_dir.src),
  "\n"
)

cat("\nPDF, TIFF, CSV and session-information files saved.\n")


###############################################################################
# 14. DISPLAY FIGURES
###############################################################################

print(p_2E.src)
print(p_2F.src)
print(p_2G.src)
