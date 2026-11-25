
# ============================================================
# FIGURE 1D: COMMUNITY-LEVEL PREDICTED AMR SCORE
# Control vs Diseased
#
# Input objects:
#   1. ps_new.src
#   2. rgi.src
#
# Method:
#   Abundance-weighted RGI contribution
#   Community-level drug-class score
#   Wilcoxon rank-sum test
# ============================================================


# ============================================================
# 1. LOAD PACKAGES
# ============================================================

required_packages <- c(
  "phyloseq",
  "dplyr",
  "tidyr",
  "tibble",
  "ggplot2"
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
library(tidyr)
library(tibble)
library(ggplot2)


# ============================================================
# 2. CHECK INPUT OBJECTS
# ============================================================

if (!exists("ps_new.src", inherits = TRUE) ||
    !inherits(ps_new.src, "phyloseq")) {
  stop("A valid phyloseq object named ps_new.src is required.")
}

if (!exists("rgi.src", inherits = TRUE)) {
  stop("The RGI annotation object rgi.src was not found.")
}

if (!is.data.frame(rgi.src)) {
  stop("rgi.src must be a data.frame or tibble.")
}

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
  "Control" = "#619CFF",
  "Diseased" = "#FE786F"
)


# ============================================================
# 3. EXTRACT OTU MATRIX
# ============================================================

otu <- as(
  phyloseq::otu_table(ps_new.src),
  "matrix"
)

# Standardize orientation:
# Rows = samples
# Columns = taxa / contigs

if (phyloseq::taxa_are_rows(ps_new.src)) {
  otu <- t(otu)
}

otu <- as.matrix(otu)
storage.mode(otu) <- "numeric"

if (is.null(rownames(otu)) ||
    is.null(colnames(otu)) ||
    anyDuplicated(rownames(otu)) ||
    anyDuplicated(colnames(otu))) {
  stop("OTU matrix must have unique sample and taxon identifiers.")
}

if (any(!is.finite(otu)) || any(otu < 0)) {
  stop("OTU matrix contains invalid or negative abundance values.")
}

cat("\nOTU matrix dimensions (samples x taxa):\n")
print(dim(otu))


# ============================================================
# 4. EXTRACT AND ALIGN SAMPLE METADATA
# ============================================================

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

if (is.null(rownames(metadata)) ||
    anyDuplicated(rownames(metadata))) {
  stop("Metadata must have unique sample IDs.")
}

metadata$Group <- trimws(
  as.character(metadata$Group)
)

# Standardize group names
metadata$Group[
  !is.na(metadata$Group) &
    metadata$Group == "Controls"
] <- "Control"

# Retain only the two study groups
metadata <- metadata[
  !is.na(metadata$Group) &
    metadata$Group %in% c("Control", "Diseased"),
  ,
  drop = FALSE
]

# Align metadata and OTU matrix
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
  stop("Sample alignment between OTU matrix and metadata failed.")
}

metadata$Group <- factor(
  metadata$Group,
  levels = c("Control", "Diseased")
)

if (anyNA(metadata$Group)) {
  stop("Missing group assignments remain in metadata.")
}

group_counts <- table(metadata$Group)

cat("\nSample counts:\n")
print(group_counts)

if (any(group_counts < 2)) {
  stop("Both groups must contain at least two samples.")
}

sample_map <- data.frame(
  SampleID = rownames(metadata),
  Group = as.character(metadata$Group),
  stringsAsFactors = FALSE
)


# ============================================================
# 5. EXTRACT AND ALIGN TAXONOMY
# ============================================================

taxonomy <- as(
  phyloseq::tax_table(ps_new.src),
  "matrix"
)

taxonomy <- base::as.data.frame(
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
  stop("OTU and taxonomy alignment failed.")
}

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

taxonomy_map <- data.frame(
  Contig = rownames(taxonomy),
  Genus = taxonomy$Genus,
  stringsAsFactors = FALSE
)


# ============================================================
# 6. CALCULATE TOTAL READS AND RELATIVE ABUNDANCE
# ============================================================

# IMPORTANT:
# Denominator includes ALL taxa in each sample.

sample_totals <- rowSums(otu)

if (any(!is.finite(sample_totals)) ||
    any(sample_totals <= 0)) {
  stop("One or more samples have zero or invalid total reads.")
}

otu_relative <- sweep(
  otu,
  MARGIN = 1,
  STATS = sample_totals,
  FUN = "/"
)

if (any(!is.finite(otu_relative))) {
  stop("Relative abundance calculation produced invalid values.")
}


# ============================================================
# 7. CREATE CONTIG-LEVEL ABUNDANCE TABLE
# ============================================================

# Convert to taxa x samples before pivoting.
# check.names = FALSE preserves sample identifiers.

contig_abundance <- as.data.frame(
  t(otu_relative),
  check.names = FALSE
) %>%
  tibble::rownames_to_column("Contig") %>%
  tidyr::pivot_longer(
    cols = -Contig,
    names_to = "SampleID",
    values_to = "Relative_Abundance"
  ) %>%
  dplyr::left_join(
    taxonomy_map,
    by = "Contig"
  ) %>%
  dplyr::left_join(
    sample_map,
    by = "SampleID"
  ) %>%
  dplyr::filter(
    !is.na(Genus),
    Genus %in% eskape_genera
  )

if (nrow(contig_abundance) == 0) {
  stop("No abundance records were found for the seven ESKAPE genera.")
}

cat("\nESKAPE contig abundance records:\n")
print(nrow(contig_abundance))

cat("\nESKAPE genera detected:\n")
print(sort(unique(contig_abundance$Genus)))


# ============================================================
# 8. PREPARE RGI ANNOTATIONS FROM rgi.src
# ============================================================

rgi <- base::as.data.frame(
  rgi.src,
  stringsAsFactors = FALSE
)

if (nrow(rgi) == 0) {
  stop("rgi.src contains no RGI annotation records.")
}

cat("\nColumns in rgi.src:\n")
print(names(rgi))

# Normalize column names for robust identification
normalized_names <- tolower(
  gsub(
    "[^A-Za-z0-9]",
    "",
    names(rgi)
  )
)

# Identify Contig column
contig_index <- which(
  normalized_names == "contig"
)

# Identify Drug Class column
drug_index <- which(
  normalized_names == "drugclass"
)

if (length(contig_index) != 1) {
  stop(
    "Could not uniquely identify the Contig column in rgi.src. ",
    "Inspect names(rgi.src)."
  )
}

if (length(drug_index) != 1) {
  stop(
    "Could not uniquely identify the Drug Class column in rgi.src. ",
    "Inspect names(rgi.src)."
  )
}

# Extract only the required columns
rgi_clean <- data.frame(
  Contig = trimws(
    as.character(rgi[[contig_index]])
  ),
  Drug_Class = as.character(
    rgi[[drug_index]]
  ),
  stringsAsFactors = FALSE
)

# Remove missing annotations
rgi_clean <- rgi_clean %>%
  dplyr::filter(
    !is.na(Contig),
    Contig != "",
    !is.na(Drug_Class),
    Drug_Class != ""
  )

if (nrow(rgi_clean) == 0) {
  stop("No valid Contig and Drug Class records were found in rgi.src.")
}


# ============================================================
# 9. CLEAN AND DEDUPLICATE DRUG CLASS ANNOTATIONS
# ============================================================

rgi_annotations <- rgi_clean %>%
  tidyr::separate_rows(
    Drug_Class,
    sep = ";"
  ) %>%
  dplyr::mutate(
    Drug_Class = trimws(Drug_Class)
  ) %>%
  dplyr::filter(
    !is.na(Drug_Class),
    Drug_Class != ""
  ) %>%
  dplyr::distinct(
    Contig,
    Drug_Class
  )

if (nrow(rgi_annotations) == 0) {
  stop("No valid Contig-Drug_Class associations remain.")
}

all_drug_classes <- sort(
  unique(rgi_annotations$Drug_Class)
)

cat("\nNumber of unique RGI contigs:\n")
print(length(unique(rgi_annotations$Contig)))

cat("\nNumber of unique drug classes:\n")
print(length(all_drug_classes))

cat("\nRGI drug-class distribution:\n")

print(
  rgi_annotations %>%
    dplyr::count(
      Drug_Class,
      sort = TRUE
    )
)


# ============================================================
# 10. MATCH RGI CONTIGS WITH ESKAPE ABUNDANCE
# ============================================================

amr_data <- contig_abundance %>%
  dplyr::inner_join(
    rgi_annotations,
    by = "Contig"
  )

if (nrow(amr_data) == 0) {
  stop(
    "No matching RGI contigs were found. ",
    "Check whether Contig IDs in rgi.src match the taxon IDs in ps_new.src."
  )
}

cat("\nMatched RGI abundance records:\n")
print(nrow(amr_data))

cat("\nMatched unique RGI contigs:\n")
print(length(unique(amr_data$Contig)))

cat("\nMatched ESKAPE genera:\n")
print(sort(unique(amr_data$Genus)))

# Check that matched annotations belong to the intended genera
if (!all(amr_data$Genus %in% eskape_genera)) {
  stop("Unexpected genus detected in matched RGI data.")
}


# ============================================================
# 11. CALCULATE ABUNDANCE-WEIGHTED CONTRIBUTION
# ============================================================

# Weighted contribution = relative abundance of RGI-annotated contig

amr_weighted <- amr_data %>%
  dplyr::mutate(
    Weighted_Contribution = Relative_Abundance
  )

if (any(!is.finite(amr_weighted$Weighted_Contribution)) ||
    any(amr_weighted$Weighted_Contribution < 0)) {
  stop("Invalid abundance-weighted contributions detected.")
}


# ============================================================
# 12. SAMPLE x GENUS x DRUG CLASS AMR SCORE
# ============================================================

sample_genus_drug_observed <- amr_weighted %>%
  dplyr::group_by(
    SampleID,
    Group,
    Genus,
    Drug_Class
  ) %>%
  dplyr::summarise(
    Weighted_AMR_Score = sum(
      Weighted_Contribution,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

if (nrow(sample_genus_drug_observed) == 0) {
  stop("No sample-level genus-drug-class AMR scores were generated.")
}


# ============================================================
# 13. COMPLETE ZERO-ABUNDANCE COMBINATIONS
# ============================================================

# Create every sample x genus x drug-class combination.
# This retains zero scores for undetected combinations.

complete_grid <- expand.grid(
  SampleID = sample_map$SampleID,
  Genus = eskape_genera,
  Drug_Class = all_drug_classes,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

complete_grid <- complete_grid %>%
  dplyr::left_join(
    sample_map,
    by = "SampleID"
  ) %>%
  dplyr::left_join(
    sample_genus_drug_observed,
    by = c(
      "SampleID",
      "Group",
      "Genus",
      "Drug_Class"
    )
  ) %>%
  dplyr::mutate(
    Weighted_AMR_Score = tidyr::replace_na(
      Weighted_AMR_Score,
      0
    )
  )

if (anyNA(complete_grid$Group) ||
    anyNA(complete_grid$Weighted_AMR_Score)) {
  stop("Missing values remain in the completed AMR score table.")
}

sample_genus_drug_score <- complete_grid


# ============================================================
# 14. CALCULATE COMMUNITY-LEVEL AMR SCORE
# ============================================================

# First:
# Sum contributions across the seven ESKAPE genera
# within each sample and drug class.
#
# Second:
# Calculate the mean across all drug classes in rgi.src.
#
# This preserves the scoring method in your original script.

community_amr_score <- sample_genus_drug_score %>%
  dplyr::group_by(
    SampleID,
    Group,
    Drug_Class
  ) %>%
  dplyr::summarise(
    Drug_Class_Score = sum(
      Weighted_AMR_Score,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::group_by(
    SampleID,
    Group
  ) %>%
  dplyr::summarise(
    Predicted_AMR_Score = mean(
      Drug_Class_Score,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

community_amr_score$Group <- factor(
  community_amr_score$Group,
  levels = c("Control", "Diseased")
)

# Validate one score per sample
if (nrow(community_amr_score) != nrow(sample_map)) {
  stop(
    "Community-level AMR score table does not contain exactly ",
    "one row per sample."
  )
}

if (anyDuplicated(community_amr_score$SampleID)) {
  stop("Duplicate sample-level AMR scores were detected.")
}

if (any(!is.finite(community_amr_score$Predicted_AMR_Score)) ||
    any(community_amr_score$Predicted_AMR_Score < 0)) {
  stop("Invalid community-level AMR scores were detected.")
}

cat("\nCommunity-level AMR score summary:\n")

amr_summary <- community_amr_score %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    Samples = dplyr::n(),
    Mean = mean(Predicted_AMR_Score),
    Median = median(Predicted_AMR_Score),
    SD = sd(Predicted_AMR_Score),
    IQR = IQR(Predicted_AMR_Score),
    Minimum = min(Predicted_AMR_Score),
    Maximum = max(Predicted_AMR_Score),
    .groups = "drop"
  )

print(amr_summary, n = Inf)


# ============================================================
# 15. WILCOXON RANK-SUM TEST
# ============================================================

control_scores <- community_amr_score$Predicted_AMR_Score[
  community_amr_score$Group == "Control"
]

diseased_scores <- community_amr_score$Predicted_AMR_Score[
  community_amr_score$Group == "Diseased"
]

if (length(control_scores) < 2 ||
    length(diseased_scores) < 2) {
  stop("Insufficient observations for the Wilcoxon rank-sum test.")
}

if (length(unique(c(control_scores, diseased_scores))) == 1) {
  
  wilcox_p <- 1
  
} else {
  
  wilcox_result <- stats::wilcox.test(
    control_scores,
    diseased_scores,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE
  )
  
  wilcox_p <- wilcox_result$p.value
}

if (!is.finite(wilcox_p) ||
    wilcox_p < 0 ||
    wilcox_p > 1) {
  stop("The Wilcoxon test returned an invalid P-value.")
}

wilcox_label <- if (wilcox_p < 0.001) {
  "Wilcoxon P < 0.001"
} else {
  paste0(
    "Wilcoxon P = ",
    formatC(
      wilcox_p,
      format = "f",
      digits = 4
    )
  )
}

cat("\nWilcoxon rank-sum test:\n")
print(wilcox_result)


# ============================================================
# 16. CALCULATE MEDIAN DIFFERENCE
# ============================================================

median_difference <- median(diseased_scores) -
  median(control_scores)

cat("\nMedian difference (Diseased - Control):\n")
print(median_difference)


# ============================================================
# 17. CALCULATE DYNAMIC ANNOTATION POSITION
# ============================================================

observed_min <- min(
  community_amr_score$Predicted_AMR_Score
)

observed_max <- max(
  community_amr_score$Predicted_AMR_Score
)

observed_range <- observed_max - observed_min

# Handle constant or nearly constant scores
if (!is.finite(observed_range) ||
    observed_range <= 0) {
  observed_range <- max(
    abs(observed_max),
    0.01
  )
}

annotation_y <- observed_max + 0.16 * observed_range

bracket_lower <- annotation_y - 0.06 * observed_range

label_y <- annotation_y + 0.045 * observed_range

plot_upper <- label_y + 0.08 * observed_range

plot_lower <- min(
  0,
  observed_min - 0.08 * observed_range
)


# ============================================================
# 18. FIGURE 1D: COMMUNITY-LEVEL AMR BOXPLOT
# ============================================================

amr_boxplot <- ggplot(
  community_amr_score,
  aes(
    x = Group,
    y = Predicted_AMR_Score,
    fill = Group
  )
) +
  
  # Boxplot
  geom_boxplot(
    width = 0.50,
    alpha = 0.70,
    outlier.shape = NA,
    linewidth = 0.55,
    colour = "grey25"
  ) +
  
  # Individual samples
  geom_jitter(
    aes(colour = Group),
    width = 0.12,
    height = 0,
    size = 2,
    alpha = 0.65
  ) +
  
  # Horizontal significance bracket
  geom_segment(
    aes(
      x = 1,
      xend = 2,
      y = annotation_y,
      yend = annotation_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  
  # Left bracket end
  geom_segment(
    aes(
      x = 1,
      xend = 1,
      y = bracket_lower,
      yend = annotation_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  
  # Right bracket end
  geom_segment(
    aes(
      x = 2,
      xend = 2,
      y = bracket_lower,
      yend = annotation_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  
  # P-value annotation
  annotate(
    "text",
    x = 1.5,
    y = label_y,
    label = wilcox_label,
    fontface = "bold",
    size = 3.5
  ) +
  
  scale_fill_manual(
    values = group_colors
  ) +
  
  scale_colour_manual(
    values = group_colors
  ) +
  
  scale_x_discrete(
    limits = c("Control", "Diseased")
  ) +
  
  coord_cartesian(
    ylim = c(plot_lower, plot_upper),
    clip = "off"
  ) +
  
  labs(
    title = "Community-level predicted AMR score",
    x = NULL,
    y = "Weighted predicted AMR score"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 13
    ),
    axis.text = element_text(
      size = 11,
      colour = "black"
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "none",
    plot.margin = margin(
      10, 15, 10, 10
    )
  )

# Display Figure 1D
print(amr_boxplot)


# ============================================================
# 19. PREPARE GENUS x DRUG CLASS BUBBLE PLOT DATA
# ============================================================

bubble_data <- sample_genus_drug_score %>%
  dplyr::group_by(
    Group,
    Genus,
    Drug_Class
  ) %>%
  dplyr::summarise(
    Weighted_Predicted_Score = mean(
      Weighted_AMR_Score,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

bubble_data$Genus <- factor(
  bubble_data$Genus,
  levels = eskape_genera
)

bubble_data$Group <- factor(
  bubble_data$Group,
  levels = c("Control", "Diseased")
)

# Ensure the bubble data are valid
if (anyNA(bubble_data$Weighted_Predicted_Score) ||
    any(!is.finite(bubble_data$Weighted_Predicted_Score))) {
  stop("Invalid values detected in bubble_data.")
}

cat("\nBubble plot data dimensions:\n")
print(dim(bubble_data))

cat("\nBubble plot data preview:\n")
print(head(bubble_data, 10))

cat("\nFigure 1D analysis completed.\n")


###############################################################################
# FIGURE 1E — ESKAPE-ASSOCIATED PREDICTED ANTIMICROBIAL RESISTANCE
# Control vs Diseased
#
# Input:
# sample_genus_drug_score
#
# Required columns:
# SampleID, Group, Genus, Drug_Class, Weighted_AMR_Score
#
# Output:
# Figure_1E_ESKAPE_AMR_Bubble_Plot.png
# Figure_1E_ESKAPE_AMR_Bubble_Plot.pdf
# Figure_1E_ESKAPE_AMR_Bubble_Plot_Statistics.csv
# Figure_1E_ESKAPE_AMR_Bubble_Plot_Data.csv
###############################################################################


# =============================================================================
# 1. PACKAGES
# =============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "rstatix",
  "scales"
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
  stop(
    "Install the following packages first: ",
    paste(missing_packages, collapse = ", ")
  )
}

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)


# =============================================================================
# 2. CHECK INPUT
# =============================================================================

if (!exists("sample_genus_drug_score")) {
  stop("Object 'sample_genus_drug_score' was not found.")
}

required_columns <- c(
  "SampleID",
  "Group",
  "Genus",
  "Drug_Class",
  "Weighted_AMR_Score"
)

missing_columns <- setdiff(
  required_columns,
  colnames(sample_genus_drug_score)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# =============================================================================
# 3. DEFINE ESKAPE GENERA AND DISPLAY ORDER
# =============================================================================

eskape_genera <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

# ggplot displays the first factor level at the bottom.
# Therefore, reverse the order to put Acinetobacter at the top.

genus_order <- rev(eskape_genera)


# =============================================================================
# 4. CLEAN INPUT DATA
# =============================================================================

bubble_source <- as.data.frame(sample_genus_drug_score) %>%
  transmute(
    SampleID = trimws(as.character(SampleID)),
    Group = trimws(as.character(Group)),
    Genus = trimws(as.character(Genus)),
    Drug_Class = trimws(as.character(Drug_Class)),
    Weighted_AMR_Score = as.numeric(Weighted_AMR_Score)
  ) %>%
  mutate(
    Group = dplyr::recode(
      Group,
      "Controls" = "Control"
    )
  ) %>%
  filter(
    Group %in% c("Control", "Diseased"),
    Genus %in% eskape_genera,
    !is.na(SampleID),
    !is.na(Drug_Class),
    Drug_Class != "",
    !is.na(Weighted_AMR_Score),
    is.finite(Weighted_AMR_Score)
  )

if (nrow(bubble_source) == 0) {
  stop("No valid ESKAPE observations were found.")
}

if (any(bubble_source$Weighted_AMR_Score < 0)) {
  stop("Negative weighted AMR scores were detected.")
}


# =============================================================================
# 5. PRESERVE ANTIBIOTIC / DRUG CLASS ORDER
# =============================================================================

drug_order <- unique(
  trimws(as.character(sample_genus_drug_score$Drug_Class))
)

drug_order <- drug_order[
  !is.na(drug_order) &
    drug_order != "" &
    drug_order %in% unique(bubble_source$Drug_Class)
]

if (length(drug_order) == 0) {
  stop("No valid drug classes were found.")
}


# =============================================================================
# 6. CHECK DUPLICATE SAMPLE-LEVEL RECORDS
# =============================================================================

duplicate_records <- bubble_source %>%
  count(
    SampleID,
    Group,
    Genus,
    Drug_Class,
    name = "n"
  ) %>%
  filter(n > 1)

if (nrow(duplicate_records) > 0) {
  print(duplicate_records)
  
  stop(
    "Duplicate sample × group × genus × drug-class records detected. ",
    "Resolve these before continuing."
  )
}


# =============================================================================
# 7. PREPARE BUBBLE PLOT DATA
# =============================================================================

bubble_data <- bubble_source %>%
  group_by(
    Group,
    Genus,
    Drug_Class
  ) %>%
  summarise(
    Weighted_Predicted_Score = mean(
      Weighted_AMR_Score,
      na.rm = TRUE
    ),
    N_Samples = n_distinct(SampleID),
    .groups = "drop"
  )

# Complete missing group-level combinations with zero.
# This assumes the sample-level input is already zero-completed.

bubble_data <- bubble_data %>%
  complete(
    Group,
    Genus,
    Drug_Class,
    fill = list(
      Weighted_Predicted_Score = 0,
      N_Samples = 0
    )
  ) %>%
  mutate(
    Group = factor(
      Group,
      levels = c("Control", "Diseased")
    ),
    Genus = factor(
      Genus,
      levels = genus_order
    ),
    Drug_Class = factor(
      Drug_Class,
      levels = drug_order
    )
  )


# =============================================================================
# 8. DUNN'S TEST FOR GENUS × DRUG CLASS COMPARISONS
# =============================================================================

bubble_dunn_results <- sample_genus_drug_score %>%
  as.data.frame() %>%
  mutate(
    Group = trimws(as.character(Group)),
    Group = dplyr::recode(
      Group,
      "Controls" = "Control"
    ),
    Genus = trimws(as.character(Genus)),
    Drug_Class = trimws(as.character(Drug_Class)),
    Weighted_AMR_Score = as.numeric(Weighted_AMR_Score)
  ) %>%
  filter(
    Group %in% c("Control", "Diseased"),
    Genus %in% eskape_genera,
    Drug_Class %in% drug_order,
    !is.na(Weighted_AMR_Score),
    is.finite(Weighted_AMR_Score)
  ) %>%
  group_by(
    Genus,
    Drug_Class
  ) %>%
  group_modify(
    ~ {
      if (
        dplyr::n_distinct(.x$Group) < 2 ||
        any(table(factor(
          .x$Group,
          levels = c("Control", "Diseased")
        )) < 2)
      ) {
        return(tibble())
      }
      
      tryCatch(
        rstatix::dunn_test(
          .x,
          Weighted_AMR_Score ~ Group,
          p.adjust.method = "BH"
        ),
        error = function(e) {
          tibble()
        }
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    p.adj.signif = case_when(
      is.na(p.adj) ~ NA_character_,
      p.adj < 0.0001 ~ "****",
      p.adj < 0.001 ~ "***",
      p.adj < 0.01 ~ "**",
      p.adj < 0.05 ~ "*",
      TRUE ~ "NS"
    )
  )

cat("\nDunn's test results:\n")

print(
  as.data.frame(bubble_dunn_results),
  row.names = FALSE
)


# =============================================================================
# 9. FIXED BUBBLE SIZE AND COLOUR SCALE
# =============================================================================

score_limits <- c(0, 0.125)

score_breaks <- seq(
  0,
  0.125,
  by = 0.025
)

# Cap values for visualisation only.
# Original Weighted_Predicted_Score remains unchanged.

bubble_data <- bubble_data %>%
  mutate(
    Plot_Score = pmin(
      Weighted_Predicted_Score,
      score_limits[2]
    )
  )

cat(
  "\nValues exceeding 0.125:",
  sum(bubble_data$Weighted_Predicted_Score > 0.125),
  "\n"
)


# =============================================================================
# 10. CREATE FIGURE 1E
# =============================================================================

bubble_plot <- ggplot(
  bubble_data,
  aes(
    x = Drug_Class,
    y = Genus,
    size = Plot_Score,
    colour = Plot_Score
  )
) +
  
  geom_point(
    alpha = 0.85
  ) +
  
  # Separate Control and Diseased panels vertically.
  # Control appears above Diseased.
  
  facet_grid(
    rows = vars(Group),
    switch = "y"
  ) +
  
  # Bubble size scale.
  # Capping Plot_Score above avoids the unsupported oob argument.
  
  scale_size_continuous(
    name = "Predicted\nResistance",
    limits = score_limits,
    breaks = score_breaks,
    range = c(1, 8)
  ) +
  
  # Viridis colour scale matching the reference image:
  # purple → blue → teal → green → yellow.
  
  scale_colour_viridis_c(
    option = "D",
    direction = 1,
    name = "Predicted\nResistance",
    limits = score_limits,
    breaks = score_breaks
  ) +
  
  labs(
    title = "ESKAPE-associated predicted antimicrobial resistance",
    x = "Antibiotic",
    y = "ESKAPE genus"
  ) +
  
  theme_bw(
    base_size = 10
  ) +
  
  theme(
    # Facet strips on the right.
    strip.placement = "outside",
    
    strip.background = element_rect(
      fill = "grey85",
      colour = "grey65",
      linewidth = 0.4
    ),
    
    strip.text.y.right = element_text(
      angle = 270,
      face = "bold",
      size = 10
    ),
    
    # Antibiotic labels vertical.
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      colour = "black",
      size = 5.5
    ),
    
    axis.text.y = element_text(
      colour = "black",
      face = "italic",
      size = 8
    ),
    
    axis.title.x = element_text(
      face = "bold",
      size = 11,
      margin = margin(t = 12)
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 11,
      margin = margin(r = 10)
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 13,
      hjust = 0.5,
      margin = margin(b = 8)
    ),
    
    # Light vertical gridlines.
    panel.grid.major.x = element_line(
      colour = "grey88",
      linewidth = 0.35
    ),
    
    panel.grid.minor.x = element_line(
      colour = "grey94",
      linewidth = 0.2
    ),
    
    panel.grid.major.y = element_blank(),
    
    panel.grid.minor.y = element_blank(),
    
    panel.border = element_rect(
      colour = "grey65",
      fill = NA,
      linewidth = 0.4
    ),
    
    axis.ticks = element_line(
      colour = "grey55",
      linewidth = 0.3
    ),
    
    # Separate legends for colour and size.
    legend.position = "right",
    
    legend.title = element_text(
      size = 9
    ),
    
    legend.text = element_text(
      size = 8
    ),
    
    legend.key.height = grid::unit(
      0.45,
      "cm"
    ),
    
    panel.spacing.y = grid::unit(
      0.12,
      "cm"
    ),
    
    plot.margin = margin(
      8, 12, 8, 8
    )
  ) +
  
  guides(
    colour = guide_colourbar(
      order = 1,
      title.position = "top",
      barheight = grid::unit(3.2, "cm"),
      barwidth = grid::unit(0.35, "cm")
    ),
    
    size = guide_legend(
      order = 2,
      title.position = "top",
      override.aes = list(
        colour = "grey55",
        alpha = 1
      )
    )
  )


# =============================================================================
# 11. DISPLAY FIGURE
# =============================================================================

print(bubble_plot)


# =============================================================================
# 12. SAVE PUBLICATION-QUALITY PNG
# =============================================================================

ggsave(
  filename = "Figure_1E_ESKAPE_AMR_Bubble_Plot.png",
  plot = bubble_plot,
  width = 16,
  height = 10,
  units = "in",
  dpi = 600,
  bg = "white"
)


# =============================================================================
# 13. SAVE PUBLICATION-QUALITY PDF
# =============================================================================

ggsave(
  filename = "Figure_1E_ESKAPE_AMR_Bubble_Plot.pdf",
  plot = bubble_plot,
  width = 16,
  height = 10,
  units = "in",
  device = grDevices::cairo_pdf,
  bg = "white"
)


# =============================================================================
# 14. EXPORT DUNN'S TEST RESULTS
# =============================================================================

write.csv(
  bubble_dunn_results,
  file = "Figure_1E_ESKAPE_AMR_Bubble_Plot_Statistics.csv",
  row.names = FALSE
)


# =============================================================================
# 15. EXPORT BUBBLE PLOT DATA
# =============================================================================

write.csv(
  bubble_data,
  file = "Figure_1E_ESKAPE_AMR_Bubble_Plot_Data.csv",
  row.names = FALSE
)


# =============================================================================
# 16. FINAL CHECK
# =============================================================================

cat("\n")
cat("===============================================\n")
cat("FIGURE 1E — AMR BUBBLE PLOT COMPLETED\n")
cat("===============================================\n")

cat(
  "\nNumber of ESKAPE genera:",
  length(eskape_genera),
  "\n"
)

cat(
  "Number of drug classes:",
  length(drug_order),
  "\n"
)

cat(
  "Number of plotted observations:",
  nrow(bubble_data),
  "\n"
)

cat(
  "Number of Dunn's test comparisons:",
  nrow(bubble_dunn_results),
  "\n"
)

cat("\nOutput files saved successfully if no errors occurred.\n")
