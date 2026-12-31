# =============================================================================
# ESKAPE ALPHA DIVERSITY
#
# Control vs Diseased: ps_new.src (83 participants)
# A vs B vs C: ps_ABC_final (82 participants)
#
# Original axis values, colours and annotation positions retained
# Seven ESKAPE genera
# All zero-ESKAPE participants retained
# Observed, Shannon and Simpson diversity
# =============================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(FSA)
library(patchwork)

set.seed(123)

# =============================================================================
# 1. VALIDATE STARTING PHYLOSEQ OBJECTS
# =============================================================================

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
  
  all(
    sample_names(ps_ABC_final) %in%
      sample_names(ps_new.src)
  )
)

# =============================================================================
# 2. DEFINE ESKAPE GENERA
# =============================================================================

eskape_genera_alpha.src <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

alpha_metrics.src <- c(
  "Observed",
  "Shannon",
  "Simpson"
)

# =============================================================================
# 3. ORIGINAL GROUP COLOURS
# =============================================================================

group_colors_alpha_CD.src <- c(
  "Control" = "#619CFF",
  "Diseased" = "#F8766D"
)

group_colors_alpha_ABC.src <- c(
  "A" = "#F8766D",
  "B" = "#00BFC4",
  "C" = "#619CFF"
)

# =============================================================================
# 4. COMMON ESKAPE ABUNDANCE EXTRACTION FUNCTION
# =============================================================================

prepare_eskape_alpha.src <- function(
    ps_object,
    comparison = c("CD", "ABC")
) {
  
  comparison <- match.arg(comparison)
  
  # Extract ASV abundance matrix
  
  otu <- as(
    otu_table(ps_object),
    "matrix"
  )
  
  if (!taxa_are_rows(ps_object)) {
    otu <- t(otu)
  }
  
  stopifnot(
    all(is.finite(otu)),
    all(otu >= 0),
    all(otu == round(otu))
  )
  
  # Extract and align taxonomy
  
  taxonomy <- as(
    tax_table(ps_object),
    "matrix"
  )
  
  stopifnot(
    "Genus" %in% colnames(taxonomy)
  )
  
  taxonomy <- taxonomy[
    rownames(otu),
    ,
    drop = FALSE
  ]
  
  genus <- trimws(
    as.character(taxonomy[, "Genus"])
  )
  
  # Extract metadata
  
  metadata <- as(
    sample_data(ps_object),
    "data.frame"
  )
  
  stopifnot(
    "Group" %in% colnames(metadata),
    setequal(
      rownames(metadata),
      colnames(otu)
    )
  )
  
  metadata <- metadata[
    colnames(otu),
    ,
    drop = FALSE
  ]
  
  metadata$Sample <- rownames(metadata)
  
  metadata$Group <- trimws(
    as.character(metadata$Group)
  )
  
  # Standardize group labels
  
  if (comparison == "CD") {
    
    metadata$Group <- dplyr::case_when(
      
      tolower(metadata$Group) %in%
        c("control", "controls", "c") ~ "Control",
      
      tolower(metadata$Group) %in%
        c("diseased", "disease", "a", "b") ~ "Diseased",
      
      TRUE ~ NA_character_
    )
    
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
    )
  )
  
  # Select ESKAPE-associated ASVs
  
  keep <- !is.na(genus) &
    genus %in% eskape_genera_alpha.src
  
  stopifnot(any(keep))
  
  otu_eskape <- otu[
    keep,
    ,
    drop = FALSE
  ]
  
  # Aggregate ASVs at genus level
  
  aggregated <- rowsum(
    otu_eskape,
    group = genus[keep],
    reorder = FALSE
  )
  
  # Complete seven-genus abundance matrix
  
  genus_matrix <- matrix(
    0,
    nrow = 7,
    ncol = ncol(otu),
    dimnames = list(
      eskape_genera_alpha.src,
      colnames(otu)
    )
  )
  
  genus_matrix[
    rownames(aggregated),
    colnames(aggregated)
  ] <- aggregated
  
  # Verify that all ESKAPE reads are retained
  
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
  
  total_reads <- rowSums(abundance_matrix)
  
  positive <- total_reads > 0
  
  zero <- total_reads == 0
  
  metadata$Total_ESKAPE_Reads <-
    unname(total_reads)
  
  metadata$ESKAPE_Status <- ifelse(
    positive,
    "Positive",
    "Zero"
  )
  
  # Within-ESKAPE relative abundance
  # No pseudocounts introduced
  
  relative_abundance <- sweep(
    abundance_matrix,
    MARGIN = 1,
    STATS = pmax(total_reads, 1),
    FUN = "/"
  )
  
  stopifnot(
    nrow(abundance_matrix) ==
      nsamples(ps_object),
    
    ncol(abundance_matrix) == 7,
    
    identical(
      rownames(abundance_matrix),
      rownames(metadata)
    ),
    
    all(is.finite(relative_abundance))
  )
  
  return(
    list(
      genus_matrix = genus_matrix,
      abundance_matrix = abundance_matrix,
      relative_abundance = relative_abundance,
      metadata = metadata,
      total_reads = total_reads,
      positive = positive,
      zero = zero,
      zero_samples =
        rownames(abundance_matrix)[zero]
    )
  )
}

# =============================================================================
# 5. COMMON ALPHA DIVERSITY CALCULATION FUNCTION
# =============================================================================

calculate_eskape_alpha.src <- function(
    prepared_data
) {
  
  abundance <- prepared_data$abundance_matrix
  
  metadata <- prepared_data$metadata
  
  positive <- rowSums(abundance) > 0
  
  zero <- rowSums(abundance) == 0
  
  # Observed genus richness
  
  observed <- rowSums(
    abundance > 0
  )
  
  # Shannon diversity
  
  shannon <- numeric(
    nrow(abundance)
  )
  
  if (any(positive)) {
    
    shannon[positive] <- vegan::diversity(
      abundance[
        positive,
        ,
        drop = FALSE
      ],
      index = "shannon",
      MARGIN = 1,
      base = exp(1)
    )
  }
  
  # Gini-Simpson diversity
  
  simpson <- numeric(
    nrow(abundance)
  )
  
  if (any(positive)) {
    
    simpson[positive] <- vegan::diversity(
      abundance[
        positive,
        ,
        drop = FALSE
      ],
      index = "simpson",
      MARGIN = 1
    )
  }
  
  # Remove negligible numerical artefacts
  
  shannon <- pmax(shannon, 0)
  
  simpson <- pmax(simpson, 0)
  
  # Participant-level alpha diversity table
  
  alpha_df <- data.frame(
    Sample = rownames(abundance),
    Group = metadata$Group,
    Total_ESKAPE_Reads =
      metadata$Total_ESKAPE_Reads,
    ESKAPE_Status =
      metadata$ESKAPE_Status,
    Observed = unname(observed),
    Shannon = unname(shannon),
    Simpson = unname(simpson)
  )
  
  # Validate alpha diversity calculations
  
  stopifnot(
    all(alpha_df$Observed[zero] == 0),
    all(alpha_df$Shannon[zero] == 0),
    all(alpha_df$Simpson[zero] == 0),
    
    all(alpha_df$Observed >= 0),
    all(alpha_df$Observed <= 7),
    
    all(alpha_df$Shannon >= 0),
    all(alpha_df$Shannon <= log(7) + 1e-10),
    
    all(alpha_df$Simpson >= 0),
    all(alpha_df$Simpson <= 1 - 1/7 + 1e-10),
    
    !anyDuplicated(alpha_df$Sample)
  )
  
  return(alpha_df)
}

# =============================================================================
# 6. PREPARE CONTROL VS DISEASED DATA
# =============================================================================

eskape_alpha_input_CD.src <-
  prepare_eskape_alpha.src(
    ps_object = ps_new.src,
    comparison = "CD"
  )

alpha_diversity.src <-
  calculate_eskape_alpha.src(
    eskape_alpha_input_CD.src
  )

# =============================================================================
# 7. PREPARE A VS B VS C DATA
# =============================================================================

eskape_alpha_input_ABC.src <-
  prepare_eskape_alpha.src(
    ps_object = ps_ABC_final,
    comparison = "ABC"
  )

eskape_alpha_df_ABC.src <-
  calculate_eskape_alpha.src(
    eskape_alpha_input_ABC.src
  )

stopifnot(
  nrow(alpha_diversity.src) == 83,
  nrow(eskape_alpha_df_ABC.src) == 82
)

# =============================================================================
# 8. CONVERT DATA TO LONG FORMAT
# =============================================================================

alpha_long.src <- alpha_diversity.src %>%
  
  pivot_longer(
    cols = all_of(alpha_metrics.src),
    names_to = "Measure",
    values_to = "Alpha_Diversity"
  ) %>%
  
  mutate(
    Measure = factor(
      Measure,
      levels = alpha_metrics.src
    ),
    
    Group = factor(
      Group,
      levels = c("Control", "Diseased")
    ),
    
    Group_x = as.numeric(Group)
  )

eskape_alpha_long_ABC.src <-
  eskape_alpha_df_ABC.src %>%
  
  pivot_longer(
    cols = all_of(alpha_metrics.src),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  
  mutate(
    Metric = factor(
      Metric,
      levels = alpha_metrics.src
    ),
    
    Group = factor(
      Group,
      levels = c("A", "B", "C")
    ),
    
    Group_x = as.numeric(Group)
  )

stopifnot(
  nrow(alpha_long.src) == 83 * 3,
  nrow(eskape_alpha_long_ABC.src) == 82 * 3
)

# =============================================================================
# 9. EFFECT SIZE AND SIGNIFICANCE FUNCTIONS
# =============================================================================

calculate_cliffs_delta_alpha.src <- function(x, y) {
  
  mean(
    sign(
      outer(x, y, "-")
    )
  )
}

classify_effect_alpha.src <- function(delta) {
  
  dplyr::case_when(
    abs(delta) < 0.147 ~ "Negligible",
    abs(delta) < 0.330 ~ "Small",
    abs(delta) < 0.474 ~ "Medium",
    TRUE ~ "Large"
  )
}

classify_significance_alpha.src <- function(p) {
  
  dplyr::case_when(
    p <= 0.0001 ~ "****",
    p <= 0.001 ~ "***",
    p <= 0.01 ~ "**",
    p <= 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

# =============================================================================
# PART I. CONTROL VS DISEASED ALPHA DIVERSITY
# =============================================================================

# =============================================================================
# 10. DESCRIPTIVE STATISTICS
# =============================================================================

alpha_summary.src <- alpha_long.src %>%
  
  group_by(
    Measure,
    Group
  ) %>%
  
  summarise(
    N = n(),
    Mean = mean(Alpha_Diversity),
    SD = sd(Alpha_Diversity),
    Median = median(Alpha_Diversity),
    IQR = IQR(Alpha_Diversity),
    Q1 = quantile(Alpha_Diversity, 0.25),
    Q3 = quantile(Alpha_Diversity, 0.75),
    Minimum = min(Alpha_Diversity),
    Maximum = max(Alpha_Diversity),
    .groups = "drop"
  ) %>%
  
  mutate(
    Lower_SD = Mean - SD,
    Upper_SD = Mean + SD,
    Group_x = as.numeric(Group)
  )

# =============================================================================
# 11. WILCOXON RANK-SUM TEST
# =============================================================================

alpha_wilcox.src <- bind_rows(
  
  lapply(
    alpha_metrics.src,
    
    function(metric) {
      
      dat <- alpha_long.src %>%
        filter(Measure == metric)
      
      control <- dat$Alpha_Diversity[
        dat$Group == "Control"
      ]
      
      diseased <- dat$Alpha_Diversity[
        dat$Group == "Diseased"
      ]
      
      test <- stats::wilcox.test(
        x = control,
        y = diseased,
        alternative = "two.sided",
        paired = FALSE,
        exact = FALSE,
        correct = TRUE
      )
      
      delta <- calculate_cliffs_delta_alpha.src(
        control,
        diseased
      )
      
      data.frame(
        Measure = metric,
        Group1 = "Control",
        Group2 = "Diseased",
        N_Control = length(control),
        N_Diseased = length(diseased),
        W = unname(test$statistic),
        p = test$p.value,
        Cliffs_Delta = delta
      )
    }
  )
  
) %>%
  
  mutate(
    Measure = factor(
      Measure,
      levels = alpha_metrics.src
    ),
    
    FDR = p.adjust(
      p,
      method = "BH"
    ),
    
    Significance =
      classify_significance_alpha.src(p),
    
    FDR_Significance =
      classify_significance_alpha.src(FDR),
    
    Effect_Size =
      classify_effect_alpha.src(Cliffs_Delta)
  )

# =============================================================================
# 12. ORIGINAL ANNOTATION POSITIONS AND PANEL RANGES
# =============================================================================

alpha_positions_CD.src <- data.frame(
  
  Measure = factor(
    alpha_metrics.src,
    levels = alpha_metrics.src
  ),
  
  Bracket_Y = c(
    7.84,
    1.56,
    0.805
  ),
  
  Bracket_Tip = c(
    0.24,
    0.05,
    0.027
  ),
  
  P_Label_Y = c(
    8.28,
    1.66,
    0.855
  ),
  
  Star_Label_Y = c(
    8.79,
    1.77,
    0.912
  ),
  
  Panel_Top = c(
    9.78,
    1.98,
    1.027
  ),
  
  Panel_Bottom = c(
    -0.32,
    -0.225,
    -0.126
  )
)

alpha_annotations.src <- alpha_wilcox.src %>%
  
  left_join(
    alpha_positions_CD.src,
    by = "Measure"
  ) %>%
  
  mutate(
    P_Label = paste0(
      "p = ",
      formatC(
        p,
        format = "e",
        digits = 2
      )
    )
  )

# =============================================================================
# 13. INDEPENDENT FACET RANGES
# =============================================================================

alpha_limits_CD.src <- bind_rows(
  
  alpha_positions_CD.src %>%
    transmute(
      Measure,
      Group_x = 1.5,
      Value = Panel_Top
    ),
  
  alpha_positions_CD.src %>%
    transmute(
      Measure,
      Group_x = 1.5,
      Value = Panel_Bottom
    )
)

# =============================================================================
# 14. GENERATE CONTROL VS DISEASED PLOT
#
# Observed: 0, 2, 4, 6, 8
# Shannon:  0.0, 0.5, 1.0, 1.5
# Simpson:  0.0, 0.2, 0.4, 0.6, 0.8, 1.0
# =============================================================================

alpha_plot.src <- ggplot(
  
  alpha_long.src,
  
  aes(
    x = Group_x,
    y = Alpha_Diversity,
    group = Group,
    fill = Group
  )
  
) +
  
  # Preserve original independent panel ranges
  
  geom_blank(
    data = alpha_limits_CD.src,
    aes(
      x = Group_x,
      y = Value
    ),
    inherit.aes = FALSE
  ) +
  
  # Boxplots
  
  geom_boxplot(
    width = 0.55,
    alpha = 0.65,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.85
  ) +
  
  # Individual participant observations
  
  geom_point(
    aes(colour = Group),
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 123
    ),
    size = 2.8,
    alpha = 0.75
  ) +
  
  # Mean +/- SD error bars
  
  geom_errorbar(
    data = alpha_summary.src,
    aes(
      x = Group_x,
      ymin = Lower_SD,
      ymax = Upper_SD
    ),
    inherit.aes = FALSE,
    width = 0.16,
    linewidth = 0.75,
    colour = "black"
  ) +
  
  # White diamonds representing arithmetic means
  
  geom_point(
    data = alpha_summary.src,
    aes(
      x = Group_x,
      y = Mean
    ),
    inherit.aes = FALSE,
    shape = 23,
    size = 4,
    stroke = 0.85,
    fill = "white",
    colour = "black"
  ) +
  
  # Horizontal significance bracket
  
  geom_segment(
    data = alpha_annotations.src,
    aes(
      x = 1,
      xend = 2,
      y = Bracket_Y,
      yend = Bracket_Y
    ),
    inherit.aes = FALSE,
    linewidth = 0.75,
    colour = "black"
  ) +
  
  # Left bracket tip
  
  geom_segment(
    data = alpha_annotations.src,
    aes(
      x = 1,
      xend = 1,
      y = Bracket_Y,
      yend = Bracket_Y - Bracket_Tip
    ),
    inherit.aes = FALSE,
    linewidth = 0.75
  ) +
  
  # Right bracket tip
  
  geom_segment(
    data = alpha_annotations.src,
    aes(
      x = 2,
      xend = 2,
      y = Bracket_Y,
      yend = Bracket_Y - Bracket_Tip
    ),
    inherit.aes = FALSE,
    linewidth = 0.75
  ) +
  
  # Wilcoxon raw p-values
  
  geom_text(
    data = alpha_annotations.src,
    aes(
      x = 1.5,
      y = P_Label_Y,
      label = P_Label
    ),
    inherit.aes = FALSE,
    size = 4.5,
    fontface = "bold",
    colour = "black"
  ) +
  
  # Significance stars
  
  geom_text(
    data = alpha_annotations.src,
    aes(
      x = 1.5,
      y = Star_Label_Y,
      label = Significance
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold",
    colour = "black"
  ) +
  
  # Three independent alpha diversity facets
  
  facet_wrap(
    ~ Measure,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_fill_manual(
    values = group_colors_alpha_CD.src
  ) +
  
  scale_colour_manual(
    values = group_colors_alpha_CD.src
  ) +
  
  # Original X-axis
  
  scale_x_continuous(
    breaks = c(1, 2),
    labels = c(
      "Control",
      "Diseased"
    ),
    expand = expansion(add = 0.6)
  ) +
  
  # ---------------------------------------------------------------------------
# EXACT ORIGINAL Y-AXIS TICK VALUES
# ---------------------------------------------------------------------------

scale_y_continuous(
  
  breaks = function(limits) {
    
    if (limits[2] > 4) {
      
      # Observed
      
      seq(0, 8, by = 2)
      
    } else if (limits[2] > 1.5) {
      
      # Shannon
      
      seq(0, 1.5, by = 0.5)
      
    } else {
      
      # Simpson
      
      seq(0, 1.0, by = 0.2)
    }
  },
  
  labels = function(breaks) {
    
    if (any(breaks > 4, na.rm = TRUE)) {
      
      sprintf("%.0f", breaks)
      
    } else {
      
      sprintf("%.1f", breaks)
    }
  },
  
  expand = expansion(mult = 0)
) +
  
  labs(
    title =
      "ESKAPE Alpha Diversity: Control vs Diseased",
    x = NULL,
    y = "Alpha diversity"
  ) +
  
  theme_bw(base_size = 14) +
  
  theme(
    
    plot.title = element_text(
      size = 19,
      face = "bold",
      hjust = 0.5,
      colour = "black",
      margin = margin(b = 12)
    ),
    
    strip.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.7
    ),
    
    strip.text = element_text(
      size = 16,
      face = "bold",
      colour = "black",
      margin = margin(
        t = 6,
        b = 6
      )
    ),
    
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    
    panel.grid.major = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    panel.spacing = grid::unit(
      1.2,
      "cm"
    ),
    
    axis.title.y = element_text(
      size = 16,
      face = "bold",
      colour = "black",
      margin = margin(r = 12)
    ),
    
    axis.text.x = element_text(
      size = 14,
      face = "bold",
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 13,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.6
    ),
    
    legend.position = "none",
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    plot.margin = margin(
      12, 12, 12, 12
    )
  )

alpha_plot_CD.src <- alpha_plot.src

print(alpha_plot_CD.src)

# =============================================================================
# PART II. A VS B VS C ALPHA DIVERSITY
# =============================================================================

# =============================================================================
# 15. DESCRIPTIVE STATISTICS
# =============================================================================

alpha_summary_ABC.src <-
  eskape_alpha_long_ABC.src %>%
  
  group_by(
    Metric,
    Group
  ) %>%
  
  summarise(
    N = n(),
    Mean = mean(Value),
    SD = sd(Value),
    Median = median(Value),
    IQR = IQR(Value),
    Q1 = quantile(Value, 0.25),
    Q3 = quantile(Value, 0.75),
    Minimum = min(Value),
    Maximum = max(Value),
    .groups = "drop"
  ) %>%
  
  mutate(
    Group_x = as.numeric(Group)
  )

# =============================================================================
# 16. KRUSKAL-WALLIS TEST
# =============================================================================

kw_alpha_ABC.src <- bind_rows(
  
  lapply(
    alpha_metrics.src,
    
    function(metric) {
      
      dat <- eskape_alpha_long_ABC.src %>%
        filter(Metric == metric)
      
      test <- stats::kruskal.test(
        x = dat$Value,
        g = dat$Group
      )
      
      H <- unname(test$statistic)
      
      N <- nrow(dat)
      
      data.frame(
        Metric = metric,
        N = N,
        H = H,
        Df = unname(test$parameter),
        P_value = test$p.value,
        Epsilon_squared = H / (N - 1)
      )
    }
  )
  
) %>%
  
  mutate(
    Metric = factor(
      Metric,
      levels = alpha_metrics.src
    ),
    
    FDR = p.adjust(
      P_value,
      method = "BH"
    ),
    
    Significance =
      classify_significance_alpha.src(P_value),
    
    FDR_Significance =
      classify_significance_alpha.src(FDR)
  )

# =============================================================================
# 17. DUNN'S PAIRWISE POST-HOC TEST
#
# BH correction independently within each metric
# =============================================================================

dunn_alpha_ABC.src <- bind_rows(
  
  lapply(
    alpha_metrics.src,
    
    function(metric) {
      
      dat <- eskape_alpha_long_ABC.src %>%
        filter(Metric == metric)
      
      test <- FSA::dunnTest(
        x = dat$Value,
        g = dat$Group,
        method = "bh",
        two.sided = TRUE
      )
      
      result <- as.data.frame(
        test$res
      )
      
      result$Metric <- metric
      
      result
    }
  )
  
) %>%
  
  mutate(
    
    Metric = factor(
      Metric,
      levels = alpha_metrics.src
    ),
    
    Group1 = trimws(
      sub(
        " - .*",
        "",
        Comparison
      )
    ),
    
    Group2 = trimws(
      sub(
        ".* - ",
        "",
        Comparison
      )
    ),
    
    xmin = pmin(
      match(Group1, c("A", "B", "C")),
      match(Group2, c("A", "B", "C"))
    ),
    
    xmax = pmax(
      match(Group1, c("A", "B", "C")),
      match(Group2, c("A", "B", "C"))
    ),
    
    Pair = paste(
      c("A", "B", "C")[xmin],
      c("A", "B", "C")[xmax],
      sep = " vs "
    ),
    
    Significance =
      classify_significance_alpha.src(P.adj)
  )

stopifnot(
  nrow(dunn_alpha_ABC.src) == 9,
  !anyNA(dunn_alpha_ABC.src$xmin),
  !anyNA(dunn_alpha_ABC.src$xmax)
)

# =============================================================================
# 18. PAIRWISE CLIFF'S DELTA
# =============================================================================

dunn_alpha_ABC.src$Cliffs_Delta <- vapply(
  
  seq_len(nrow(dunn_alpha_ABC.src)),
  
  function(i) {
    
    metric <- as.character(
      dunn_alpha_ABC.src$Metric[i]
    )
    
    group1 <- c("A", "B", "C")[
      dunn_alpha_ABC.src$xmin[i]
    ]
    
    group2 <- c("A", "B", "C")[
      dunn_alpha_ABC.src$xmax[i]
    ]
    
    dat <- eskape_alpha_long_ABC.src %>%
      filter(Metric == metric)
    
    x <- dat$Value[
      dat$Group == group1
    ]
    
    y <- dat$Value[
      dat$Group == group2
    ]
    
    calculate_cliffs_delta_alpha.src(
      x,
      y
    )
  },
  
  numeric(1)
)

dunn_alpha_ABC.src <- dunn_alpha_ABC.src %>%
  
  mutate(
    Effect_Size =
      classify_effect_alpha.src(Cliffs_Delta)
  )

# =============================================================================
# 19. ORIGINAL ABC ANNOTATION POSITIONS AND PANEL RANGES
#
# Bottom bracket: A vs B
# Middle bracket: B vs C
# Top bracket: A vs C
# =============================================================================

alpha_positions_ABC.src <- data.frame(
  
  Metric = factor(
    alpha_metrics.src,
    levels = alpha_metrics.src
  ),
  
  AB_Y = c(
    7.63,
    1.635,
    0.872
  ),
  
  BC_Y = c(
    8.60,
    1.845,
    0.984
  ),
  
  AC_Y = c(
    9.59,
    2.055,
    1.096
  ),
  
  Bracket_Tip = c(
    0.17,
    0.036,
    0.019
  ),
  
  Text_Offset = c(
    0.25,
    0.054,
    0.029
  ),
  
  Panel_Max = c(
    10.37,
    2.225,
    1.185
  ),
  
  Panel_Min = c(
    -0.17,
    -0.037,
    -0.020
  )
)

# =============================================================================
# 20. PREPARE DUNN'S BRACKET ANNOTATIONS
# =============================================================================

dunn_annotations_alpha_ABC.src <-
  dunn_alpha_ABC.src %>%
  
  left_join(
    alpha_positions_ABC.src,
    by = "Metric"
  ) %>%
  
  mutate(
    
    y.position = case_when(
      Pair == "A vs B" ~ AB_Y,
      Pair == "B vs C" ~ BC_Y,
      Pair == "A vs C" ~ AC_Y
    ),
    
    y.tip = y.position - Bracket_Tip,
    
    y.text = y.position + Text_Offset,
    
    xmid = (xmin + xmax) / 2,
    
    Label = paste0(
      "p = ",
      sprintf("%.4f", P.adj)
    )
  )

# =============================================================================
# 21. ORIGINAL GROUP SAMPLE-SIZE LABELS
# =============================================================================

group_labels_ABC.src <- c(
  "A\n(n = 15)",
  "B\n(n = 23)",
  "C\n(n = 44)"
)

# =============================================================================
# 22. FUNCTION TO GENERATE INDIVIDUAL ABC PANELS
#
# Observed: 0, 1, 2, 3, 4, 5, 6, 7
# Shannon:  0.00, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50
# Simpson:  0.0, 0.2, 0.4, 0.6, 0.8
# =============================================================================

plot_alpha_ABC.src <- function(metric) {
  
  plot_data <- eskape_alpha_long_ABC.src %>%
    filter(Metric == metric)
  
  mean_data <- alpha_summary_ABC.src %>%
    filter(Metric == metric)
  
  annotations <- dunn_annotations_alpha_ABC.src %>%
    filter(Metric == metric)
  
  kw <- kw_alpha_ABC.src %>%
    filter(Metric == metric)
  
  panel <- alpha_positions_ABC.src %>%
    filter(Metric == metric)
  
  # ---------------------------------------------------------------------------
  # EXACT ORIGINAL Y-AXIS TICK VALUES
  # ---------------------------------------------------------------------------
  
  y_breaks <- switch(
    
    metric,
    
    "Observed" = seq(
      0, 7, by = 1
    ),
    
    "Shannon" = seq(
      0, 1.50, by = 0.25
    ),
    
    "Simpson" = seq(
      0, 0.80, by = 0.20
    )
  )
  
  # Original Y-axis decimal formatting
  
  y_labels <- if (metric == "Observed") {
    
    function(x) {
      sprintf("%.0f", x)
    }
    
  } else if (metric == "Shannon") {
    
    function(x) {
      sprintf("%.2f", x)
    }
    
  } else {
    
    function(x) {
      sprintf("%.1f", x)
    }
  }
  
  # Kruskal-Wallis p-value and FDR subtitle
  
  subtitle_text <- paste0(
    "Kruskal-Wallis p = ",
    sprintf("%.4f", kw$P_value),
    "\nFDR = ",
    sprintf("%.4f", kw$FDR)
  )
  
  ggplot(
    
    plot_data,
    
    aes(
      x = Group_x,
      y = Value,
      group = Group,
      fill = Group
    )
    
  ) +
    
    # Boxplot whisker caps
    
    stat_boxplot(
      geom = "errorbar",
      width = 0.24,
      linewidth = 0.65,
      colour = "grey20"
    ) +
    
    # Boxplots
    
    geom_boxplot(
      width = 0.50,
      alpha = 0.25,
      linewidth = 0.75,
      colour = "grey20",
      outlier.shape = NA
    ) +
    
    # Individual participant observations
    
    geom_point(
      aes(colour = Group),
      position = position_jitter(
        width = 0.10,
        height = 0,
        seed = 123
      ),
      size = 2.5,
      alpha = 0.85
    ) +
    
    # White diamonds representing arithmetic means
    
    geom_point(
      data = mean_data,
      aes(
        x = Group_x,
        y = Mean
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 4.2,
      stroke = 0.85,
      fill = "white",
      colour = "black"
    ) +
    
    # Horizontal pairwise brackets
    
    geom_segment(
      data = annotations,
      aes(
        x = xmin,
        xend = xmax,
        y = y.position,
        yend = y.position
      ),
      inherit.aes = FALSE,
      linewidth = 0.65,
      colour = "black"
    ) +
    
    # Left bracket tips
    
    geom_segment(
      data = annotations,
      aes(
        x = xmin,
        xend = xmin,
        y = y.position,
        yend = y.tip
      ),
      inherit.aes = FALSE,
      linewidth = 0.65
    ) +
    
    # Right bracket tips
    
    geom_segment(
      data = annotations,
      aes(
        x = xmax,
        xend = xmax,
        y = y.position,
        yend = y.tip
      ),
      inherit.aes = FALSE,
      linewidth = 0.65
    ) +
    
    # BH-adjusted Dunn's pairwise p-values
    
    geom_text(
      data = annotations,
      aes(
        x = xmid,
        y = y.text,
        label = Label
      ),
      inherit.aes = FALSE,
      size = 3.8,
      colour = "black"
    ) +
    
    # Original group colours
    
    scale_fill_manual(
      values = group_colors_alpha_ABC.src
    ) +
    
    scale_colour_manual(
      values = group_colors_alpha_ABC.src
    ) +
    
    # Original X-axis labels
    
    scale_x_continuous(
      breaks = c(1, 2, 3),
      labels = group_labels_ABC.src,
      expand = expansion(add = 0)
    ) +
    
    # -------------------------------------------------------------------------
  # ORIGINAL INDEPENDENT Y-AXIS TICK VALUES
  # -------------------------------------------------------------------------
  
  scale_y_continuous(
    breaks = y_breaks,
    labels = y_labels,
    expand = expansion(mult = 0)
  ) +
    
    # Preserve reference panel ranges
    
    coord_cartesian(
      xlim = c(
        0.27,
        3.73
      ),
      ylim = c(
        min(
          panel$Panel_Min,
          plot_data$Value
        ),
        max(
          panel$Panel_Max,
          plot_data$Value
        )
      ),
      expand = FALSE
    ) +
    
    labs(
      title = metric,
      subtitle = subtitle_text,
      x = NULL,
      y = metric
    ) +
    
    theme_classic(
      base_size = 14
    ) +
    
    theme(
      
      plot.title = element_text(
        size = 20,
        face = "bold",
        hjust = 0.5,
        colour = "black",
        margin = margin(b = 8)
      ),
      
      plot.subtitle = element_text(
        size = 13,
        hjust = 0.5,
        colour = "black",
        lineheight = 1.15,
        margin = margin(b = 10)
      ),
      
      axis.title.y = element_text(
        size = 17,
        face = "plain",
        colour = "black",
        margin = margin(r = 10)
      ),
      
      axis.text.x = element_text(
        size = 13,
        face = "plain",
        colour = "black",
        lineheight = 1.2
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
      
      axis.ticks.length = grid::unit(
        0.15,
        "cm"
      ),
      
      legend.position = "none",
      
      panel.grid = element_blank(),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.margin = margin(
        10, 12, 10, 12
      )
    )
}

# =============================================================================
# 23. GENERATE INDIVIDUAL ABC PANELS
# =============================================================================

observed_alpha_ABC.src <-
  plot_alpha_ABC.src(
    "Observed"
  )

shannon_alpha_ABC.src <-
  plot_alpha_ABC.src(
    "Shannon"
  )

simpson_alpha_ABC.src <-
  plot_alpha_ABC.src(
    "Simpson"
  )

# =============================================================================
# 24. COMBINE ABC PANELS
# =============================================================================

eskape_alpha_plot_ABC.src <- (
  
  observed_alpha_ABC.src |
    shannon_alpha_ABC.src |
    simpson_alpha_ABC.src
  
) +
  
  plot_layout(
    widths = c(1, 1, 1)
  )

alpha_plot_ABC.src <- eskape_alpha_plot_ABC.src

print(alpha_plot_ABC.src)

# =============================================================================
# PART III. VALIDATION AND STATISTICAL RESULTS
# =============================================================================

# =============================================================================
# 25. PARTICIPANT RETENTION SUMMARY
# =============================================================================

Sample_Retention_Alpha.src <- bind_rows(
  
  alpha_diversity.src %>%
    group_by(Group) %>%
    summarise(
      Total_N = n(),
      
      Positive_ESKAPE = sum(
        ESKAPE_Status == "Positive"
      ),
      
      Zero_ESKAPE = sum(
        ESKAPE_Status == "Zero"
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Group = as.character(Group),
      Comparison = "Control vs Diseased"
    ),
  
  eskape_alpha_df_ABC.src %>%
    group_by(Group) %>%
    summarise(
      Total_N = n(),
      
      Positive_ESKAPE = sum(
        ESKAPE_Status == "Positive"
      ),
      
      Zero_ESKAPE = sum(
        ESKAPE_Status == "Zero"
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Group = as.character(Group),
      Comparison = "A vs B vs C"
    )
)

# =============================================================================
# 26. VERIFY SHARED PARTICIPANTS
# =============================================================================

shared_alpha_samples.src <- intersect(
  alpha_diversity.src$Sample,
  eskape_alpha_df_ABC.src$Sample
)

stopifnot(
  length(shared_alpha_samples.src) == 82
)

shared_alpha_CD.src <- alpha_diversity.src[
  match(
    shared_alpha_samples.src,
    alpha_diversity.src$Sample
  ),
  alpha_metrics.src,
  drop = FALSE
]

shared_alpha_ABC.src <- eskape_alpha_df_ABC.src[
  match(
    shared_alpha_samples.src,
    eskape_alpha_df_ABC.src$Sample
  ),
  alpha_metrics.src,
  drop = FALSE
]

shared_genus_CD.src <-
  eskape_alpha_input_CD.src$abundance_matrix[
    shared_alpha_samples.src,
    ,
    drop = FALSE
  ]

shared_genus_ABC.src <-
  eskape_alpha_input_ABC.src$abundance_matrix[
    shared_alpha_samples.src,
    ,
    drop = FALSE
  ]

Alpha_Consistency_Check.src <- data.frame(
  
  Shared_N = length(
    shared_alpha_samples.src
  ),
  
  Identical_Genus_Counts = isTRUE(
    all.equal(
      shared_genus_CD.src,
      shared_genus_ABC.src,
      tolerance = 0
    )
  ),
  
  Identical_Observed = isTRUE(
    all.equal(
      shared_alpha_CD.src$Observed,
      shared_alpha_ABC.src$Observed,
      tolerance = 0
    )
  ),
  
  Identical_Shannon = isTRUE(
    all.equal(
      shared_alpha_CD.src$Shannon,
      shared_alpha_ABC.src$Shannon,
      tolerance = 1e-12
    )
  ),
  
  Identical_Simpson = isTRUE(
    all.equal(
      shared_alpha_CD.src$Simpson,
      shared_alpha_ABC.src$Simpson,
      tolerance = 1e-12
    )
  )
)

# =============================================================================
# 27. VERIFY CONTROL VS DISEASED REFERENCE P-VALUES
#
# Reference values are only used for validation
# =============================================================================

Reference_Alpha_Check_CD.src <-
  alpha_wilcox.src %>%
  
  mutate(
    
    Reference_p = c(
      0.0305,
      0.0157,
      0.0131
    ),
    
    Calculated_p = round(
      p,
      4
    ),
    
    Matches_Reference =
      abs(Calculated_p - Reference_p) < 1e-10
  ) %>%
  
  dplyr::select(
    Measure,
    Calculated_p,
    Reference_p,
    Matches_Reference
  )

# =============================================================================
# 28. VERIFY KRUSKAL-WALLIS REFERENCE RESULTS
# =============================================================================

Reference_KW_Check_ABC.src <-
  kw_alpha_ABC.src %>%
  
  mutate(
    
    Reference_p = c(
      0.0958,
      0.0503,
      0.0419
    ),
    
    Reference_FDR = c(
      0.0958,
      0.0755,
      0.0755
    ),
    
    Calculated_p = round(
      P_value,
      4
    ),
    
    Calculated_FDR = round(
      FDR,
      4
    ),
    
    Matches_p =
      abs(Calculated_p - Reference_p) < 1e-10,
    
    Matches_FDR =
      abs(Calculated_FDR - Reference_FDR) < 1e-10
  ) %>%
  
  dplyr::select(
    Metric,
    Calculated_p,
    Reference_p,
    Calculated_FDR,
    Reference_FDR,
    Matches_p,
    Matches_FDR
  )

# =============================================================================
# 29. VERIFY DUNN'S PAIRWISE REFERENCE RESULTS
# =============================================================================

Reference_Dunn_ABC.src <- data.frame(
  
  Metric = factor(
    rep(alpha_metrics.src, each = 3),
    levels = alpha_metrics.src
  ),
  
  Pair = rep(
    c(
      "A vs B",
      "A vs C",
      "B vs C"
    ),
    times = 3
  ),
  
  Reference_p = c(
    
    # Observed
    
    0.5502,
    0.3811,
    0.1083,
    
    # Shannon
    
    0.4883,
    0.3055,
    0.0532,
    
    # Simpson
    
    0.4496,
    0.3053,
    0.0425
  )
)

Reference_Dunn_Check_ABC.src <-
  dunn_alpha_ABC.src %>%
  
  left_join(
    Reference_Dunn_ABC.src,
    by = c(
      "Metric",
      "Pair"
    )
  ) %>%
  
  mutate(
    
    Calculated_p = round(
      P.adj,
      4
    ),
    
    Matches_Reference =
      abs(Calculated_p - Reference_p) < 1e-10
  ) %>%
  
  dplyr::select(
    Metric,
    Pair,
    Calculated_p,
    Reference_p,
    Matches_Reference
  )

# =============================================================================
# 30. COMPILE CONTROL VS DISEASED STATISTICAL TABLE
# =============================================================================

Supplementary_Alpha_Diversity_CVD.src <-
  alpha_summary.src %>%
  
  left_join(
    
    alpha_wilcox.src %>%
      dplyr::select(
        Measure,
        W,
        p,
        FDR,
        Cliffs_Delta,
        Effect_Size,
        Significance,
        FDR_Significance
      ),
    
    by = "Measure"
  )

# =============================================================================
# 31. COMPILE A VS B VS C STATISTICAL TABLES
# =============================================================================

Kruskal_Wallis_Table_ABC.src <-
  kw_alpha_ABC.src

Dunn_Table_ABC.src <-
  dunn_alpha_ABC.src %>%
  
  dplyr::select(
    Metric,
    Pair,
    Z,
    P.unadj,
    P.adj,
    Cliffs_Delta,
    Effect_Size,
    Significance
  )

Alpha_Statistics_Final_ABC.src <-
  Dunn_Table_ABC.src %>%
  
  left_join(
    
    kw_alpha_ABC.src %>%
      
      transmute(
        Metric,
        KW_H = H,
        KW_Df = Df,
        KW_p = P_value,
        KW_FDR = FDR,
        Epsilon_squared
      ),
    
    by = "Metric"
  )

# =============================================================================
# 32. PRINT ALL STATISTICAL RESULTS
# =============================================================================

cat(
  "\n========== CONTROL VS DISEASED: WILCOXON ==========\n"
)

print(
  as_tibble(alpha_wilcox.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== CONTROL VS DISEASED: DESCRIPTIVE STATISTICS ==========\n"
)

print(
  as_tibble(alpha_summary.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== A VS B VS C: KRUSKAL-WALLIS ==========\n"
)

print(
  as_tibble(Kruskal_Wallis_Table_ABC.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== A VS B VS C: DUNN'S PAIRWISE TESTS ==========\n"
)

print(
  as_tibble(Dunn_Table_ABC.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== A VS B VS C: DESCRIPTIVE STATISTICS ==========\n"
)

print(
  as_tibble(alpha_summary_ABC.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== PARTICIPANT RETENTION ==========\n"
)

print(
  as_tibble(Sample_Retention_Alpha.src),
  n = Inf,
  width = Inf
)

cat(
  "\n========== SHARED PARTICIPANT CONSISTENCY ==========\n"
)

print(
  Alpha_Consistency_Check.src,
  row.names = FALSE
)

# =============================================================================
# 33. PRINT REFERENCE FIGURE STATISTICAL VERIFICATION
# =============================================================================

cat(
  "\n========== REFERENCE CD STATISTICS ==========\n"
)

print(
  Reference_Alpha_Check_CD.src,
  row.names = FALSE
)

cat(
  "\n========== REFERENCE KRUSKAL-WALLIS STATISTICS ==========\n"
)

print(
  Reference_KW_Check_ABC.src,
  row.names = FALSE
)

cat(
  "\n========== REFERENCE DUNN STATISTICS ==========\n"
)

print(
  Reference_Dunn_Check_ABC.src,
  row.names = FALSE
)

# =============================================================================
# 34. FINAL REFERENCE STATISTICAL VALIDATION
# =============================================================================

all_reference_stats_match.src <- all(
  
  Reference_Alpha_Check_CD.src$Matches_Reference,
  
  Reference_KW_Check_ABC.src$Matches_p,
  
  Reference_KW_Check_ABC.src$Matches_FDR,
  
  Reference_Dunn_Check_ABC.src$Matches_Reference
)

if (all_reference_stats_match.src) {
  
  cat(
    "\nAll calculated statistics match the reference figures.\n"
  )
  
} else {
  
  warning(
    paste(
      "Some calculated statistics differ",
      "from the reference figures.",
      "Inspect the reference verification tables."
    )
  )
}

# =============================================================================
# 35. FINAL PARTICIPANT RETENTION VALIDATION
# =============================================================================

stopifnot(
  
  nrow(alpha_diversity.src) == 83,
  
  nrow(eskape_alpha_df_ABC.src) == 82,
  
  all(
    eskape_alpha_input_CD.src$zero_samples %in%
      alpha_diversity.src$Sample
  ),
  
  all(
    eskape_alpha_input_ABC.src$zero_samples %in%
      eskape_alpha_df_ABC.src$Sample
  ),
  
  setequal(
    alpha_diversity.src$Sample,
    sample_names(ps_new.src)
  ),
  
  setequal(
    eskape_alpha_df_ABC.src$Sample,
    sample_names(ps_ABC_final)
  )
)

# =============================================================================
# 36. VERIFY DISPLAYED Y-AXIS BREAKS
# =============================================================================

# Control vs Diseased

alpha_build_CD.src <- ggplot_build(
  alpha_plot_CD.src
)

cat(
  "\n========== CONTROL VS DISEASED Y-AXIS VALUES ==========\n"
)

for (i in seq_along(alpha_metrics.src)) {
  
  cat(
    "\n",
    alpha_metrics.src[i],
    ":\n"
  )
  
  print(
    alpha_build_CD.src$layout$
      panel_params[[i]]$y$get_breaks()
  )
}

# A vs B vs C

cat(
  "\n========== A VS B VS C Y-AXIS VALUES ==========\n"
)

alpha_individual_plots_ABC.src <- list(
  Observed = observed_alpha_ABC.src,
  Shannon = shannon_alpha_ABC.src,
  Simpson = simpson_alpha_ABC.src
)

for (metric in alpha_metrics.src) {
  
  cat(
    "\n",
    metric,
    ":\n"
  )
  
  print(
    ggplot_build(
      alpha_individual_plots_ABC.src[[metric]]
    )$layout$panel_params[[1]]$y$get_breaks()
  )
}

# =============================================================================
# 37. DISPLAY FINAL FIGURES
# =============================================================================

alpha_plot_CD.src <- alpha_plot.src

alpha_plot_ABC.src <- eskape_alpha_plot_ABC.src

print(alpha_plot_CD.src)

print(alpha_plot_ABC.src)

cat("\n========================================\n")
cat("ESKAPE ALPHA DIVERSITY ANALYSIS COMPLETE\n")
cat("All participants retained.\n")
cat("========================================\n")

# =============================================================================
# END OF SCRIPT
# =============================================================================