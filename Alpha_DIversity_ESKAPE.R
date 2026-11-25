# =============================================================================
# ALPHA DIVERSITY ANALYSIS
# Controls vs Diseased and Groups A vs B vs C
# =============================================================================


# =============================================================================
# 1. LOAD REQUIRED PACKAGES
# =============================================================================

library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(FSA)


# =============================================================================
# 2. SELECT PHYLOSEQ OBJECTS
# =============================================================================

# Controls vs Diseased
ps_pairwise <- ps_new

# Groups A vs B vs C
ps_threeway <- ps_all_combined


# =============================================================================
# 3. CREATE OUTPUT DIRECTORIES
# =============================================================================

output_pairwise <- "Alpha_Diversity_Control_vs_Diseased"
output_threeway <- "Alpha_Diversity_A_vs_B_vs_C"

dir.create(
  output_pairwise,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_threeway,
  recursive = TRUE,
  showWarnings = FALSE
)


# =============================================================================
# 4. DEFINE ALPHA DIVERSITY METRICS
# =============================================================================

alpha_metrics <- c(
  "Observed",
  "Chao1",
  "Shannon",
  "Simpson"
)


# =============================================================================
# 5. DEFINE GROUP COLOURS
# =============================================================================

colors_control_disease <- c(
  "Controls" = "#FE786F",
  "Diseased" = "#00A4A9"
)

colors_ABC <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)


# =============================================================================
# 6. STATISTICAL HELPER FUNCTIONS
# =============================================================================

# -----------------------------------------------------------------------------
# 6.1. Calculate Cliff's Delta
# -----------------------------------------------------------------------------

cliffs_delta <- function(x, y) {
  
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  
  if (
    length(x) == 0 ||
    length(y) == 0
  ) {
    return(NA_real_)
  }
  
  comparisons <- outer(
    x,
    y,
    FUN = function(a, b) sign(a - b)
  )
  
  mean(comparisons)
}


# -----------------------------------------------------------------------------
# 6.2. Wilcoxon Test and Cliff's Delta
# -----------------------------------------------------------------------------

wilcox_pair <- function(x, y) {
  
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  
  if (
    length(x) == 0 ||
    length(y) == 0
  ) {
    return(
      list(
        W = NA_real_,
        p = NA_real_,
        delta = NA_real_
      )
    )
  }
  
  test <- wilcox.test(
    x,
    y,
    exact = FALSE
  )
  
  list(
    W = unname(test$statistic),
    p = test$p.value,
    delta = cliffs_delta(x, y)
  )
}


# -----------------------------------------------------------------------------
# 6.3. Format P-values
# -----------------------------------------------------------------------------

format_p <- function(p) {
  
  if (is.na(p)) {
    return("NA")
  }
  
  if (p < 0.001) {
    return("<0.001")
  }
  
  formatC(
    p,
    format = "f",
    digits = 3
  )
}


# -----------------------------------------------------------------------------
# 6.4. Assign Statistical Significance Labels
# -----------------------------------------------------------------------------

significance_label <- function(p) {
  
  case_when(
    is.na(p) ~ "NA",
    p < 0.0001 ~ "****",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "NS"
  )
}


# =============================================================================
# 7. FUNCTION TO EXTRACT ALPHA DIVERSITY
# =============================================================================

extract_alpha <- function(ps_object) {
  
  metadata <- data.frame(
    sample_data(ps_object)
  )
  
  if (!"Group" %in% colnames(metadata)) {
    stop("Metadata must contain a column named 'Group'.")
  }
  
  alpha_values <- estimate_richness(
    ps_object,
    measures = alpha_metrics
  ) %>%
    as.data.frame()
  
  # Use phyloseq sample names as the joining key
  alpha_values$.SampleID <- rownames(alpha_values)
  metadata$.SampleID <- rownames(metadata)
  
  alpha_data <- alpha_values %>%
    left_join(
      metadata %>%
        select(
          .SampleID,
          Group
        ),
      by = ".SampleID"
    ) %>%
    rename(
      SampleID = .SampleID
    ) %>%
    filter(
      !is.na(Group)
    )
  
  alpha_data$Group <- as.character(
    alpha_data$Group
  )
  
  # Convert alpha diversity data into long format
  alpha_long <- alpha_data %>%
    pivot_longer(
      cols = all_of(alpha_metrics),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    filter(
      !is.na(Value),
      is.finite(Value)
    )
  
  list(
    alpha_data = alpha_data,
    alpha_long = alpha_long
  )
}


# =============================================================================
# 8. FUNCTION TO CALCULATE KRUSKAL-WALLIS TEST
# =============================================================================

calculate_kw <- function(alpha_long_data) {
  
  results <- lapply(
    alpha_metrics,
    function(metric) {
      
      dat <- alpha_long_data %>%
        filter(
          Metric == metric,
          !is.na(Group),
          is.finite(Value)
        )
      
      if (
        nrow(dat) < 2 ||
        n_distinct(dat$Group) < 2
      ) {
        return(
          data.frame(
            Metric = metric,
            KW_statistic = NA_real_,
            KW_df = NA_real_,
            KW_P_value = NA_real_
          )
        )
      }
      
      test <- kruskal.test(
        Value ~ Group,
        data = dat
      )
      
      data.frame(
        Metric = metric,
        KW_statistic = unname(test$statistic),
        KW_df = unname(test$parameter),
        KW_P_value = test$p.value
      )
    }
  ) %>%
    bind_rows()
  
  results$KW_FDR <- p.adjust(
    results$KW_P_value,
    method = "BH"
  )
  
  results
}


# =============================================================================
# 9. FUNCTION TO GENERATE INDIVIDUAL ALPHA DIVERSITY PLOTS
# =============================================================================

make_individual_plots <- function(
    plot_data,
    color_values,
    output_folder,
    filename_prefix
) {
  
  for (metric in alpha_metrics) {
    
    dat <- plot_data %>%
      filter(
        Metric == metric,
        !is.na(Group),
        is.finite(Value)
      )
    
    if (nrow(dat) == 0) {
      next
    }
    
    p <- ggplot(
      dat,
      aes(
        x = Group,
        y = Value
      )
    ) +
      
      geom_boxplot(
        aes(fill = Group),
        width = 0.65,
        alpha = 0.35,
        outlier.shape = NA,
        colour = "black",
        linewidth = 0.5
      ) +
      
      geom_jitter(
        aes(color = Group),
        width = 0.12,
        size = 1.5,
        alpha = 0.75
      ) +
      
      scale_fill_manual(
        values = color_values
      ) +
      
      scale_color_manual(
        values = color_values
      ) +
      
      labs(
        title = metric,
        x = "Group",
        y = metric,
        fill = "Group",
        color = "Group"
      ) +
      
      theme_classic(
        base_size = 13
      ) +
      
      theme(
        plot.title = element_text(
          face = "bold",
          hjust = 0.5
        ),
        axis.title = element_text(
          face = "bold"
        ),
        legend.position = "right"
      )
    
    print(p)
    
    # Save PDF
    ggsave(
      filename = file.path(
        output_folder,
        paste0(filename_prefix, "_", metric, ".pdf")
      ),
      plot = p,
      width = 6,
      height = 5,
      units = "in"
    )
    
    # Save 600-DPI TIFF
    ggsave(
      filename = file.path(
        output_folder,
        paste0(filename_prefix, "_", metric, "_600dpi.tiff")
      ),
      plot = p,
      width = 6,
      height = 5,
      units = "in",
      dpi = 600,
      compression = "lzw"
    )
  }
}


# =============================================================================
# 10. CONTROLS VS DISEASED ANALYSIS
# =============================================================================

# -----------------------------------------------------------------------------
# 10.1. Extract Alpha Diversity Data
# -----------------------------------------------------------------------------

pairwise_extracted <- extract_alpha(ps_pairwise)

alpha_pairwise <- pairwise_extracted$alpha_data


# -----------------------------------------------------------------------------
# 10.2. Standardize Group Names
# -----------------------------------------------------------------------------

alpha_pairwise <- alpha_pairwise %>%
  mutate(
    Group = case_when(
      Group %in% c("Control", "Controls") ~ "Controls",
      Group == "Diseased" ~ "Diseased",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(Group)
  )


# -----------------------------------------------------------------------------
# 10.3. Convert Data into Long Format
# -----------------------------------------------------------------------------

alpha_pairwise_long <- alpha_pairwise %>%
  pivot_longer(
    cols = all_of(alpha_metrics),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  filter(
    !is.na(Value),
    is.finite(Value)
  )

alpha_pairwise$Group <- factor(
  alpha_pairwise$Group,
  levels = c("Controls", "Diseased")
)

alpha_pairwise_long$Group <- factor(
  alpha_pairwise_long$Group,
  levels = c("Controls", "Diseased")
)


# -----------------------------------------------------------------------------
# 10.4. Export Alpha Diversity Data
# -----------------------------------------------------------------------------

write.csv(
  alpha_pairwise,
  file.path(
    output_pairwise,
    "Control_Diseased_Alpha_Data.csv"
  ),
  row.names = FALSE
)

write.csv(
  alpha_pairwise_long,
  file.path(
    output_pairwise,
    "Control_Diseased_Alpha_Long.csv"
  ),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 10.5. Perform Wilcoxon Tests
# -----------------------------------------------------------------------------

control_disease_stats <- lapply(
  alpha_metrics,
  function(metric) {
    
    dat <- alpha_pairwise_long %>%
      filter(
        Metric == metric
      )
    
    x <- dat %>%
      filter(
        Group == "Controls"
      ) %>%
      pull(Value)
    
    y <- dat %>%
      filter(
        Group == "Diseased"
      ) %>%
      pull(Value)
    
    result <- wilcox_pair(x, y)
    
    data.frame(
      Metric = metric,
      N_Controls = length(x),
      N_Diseased = length(y),
      W = result$W,
      P_value = result$p,
      Cliff_delta = result$delta
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    FDR = p.adjust(P_value, method = "BH"),
    Significance = significance_label(FDR)
  )


# -----------------------------------------------------------------------------
# 10.6. Perform Kruskal-Wallis Tests
# -----------------------------------------------------------------------------

control_disease_kw <- calculate_kw(
  alpha_pairwise_long
)


# -----------------------------------------------------------------------------
# 10.7. Combine Statistical Results
# -----------------------------------------------------------------------------

control_disease_stats <- control_disease_stats %>%
  left_join(
    control_disease_kw,
    by = "Metric"
  )


# -----------------------------------------------------------------------------
# 10.8. Export Statistical Results
# -----------------------------------------------------------------------------

write.csv(
  control_disease_stats,
  file.path(
    output_pairwise,
    "Control_Diseased_Statistics.csv"
  ),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 10.9. Prepare Plot Annotations
# -----------------------------------------------------------------------------

control_disease_annotations <- alpha_pairwise_long %>%
  group_by(Metric) %>%
  summarise(
    y_max = max(Value, na.rm = TRUE),
    y_min = min(Value, na.rm = TRUE),
    y_range = y_max - y_min,
    .groups = "drop"
  ) %>%
  left_join(
    control_disease_stats,
    by = "Metric"
  ) %>%
  mutate(
    annotation_y = y_max +
      ifelse(
        y_range == 0,
        abs(y_max) * 0.15 + 0.1,
        y_range * 0.15
      ),
    annotation = paste0(
      "Wilcoxon p = ",
      vapply(P_value, format_p, character(1)),
      "\nFDR = ",
      vapply(FDR, format_p, character(1)),
      "\nCliff's delta = ",
      sprintf("%.2f", Cliff_delta)
    )
  )


# -----------------------------------------------------------------------------
# 10.10. Generate Combined Alpha Diversity Plot
# -----------------------------------------------------------------------------

p_control_disease <- ggplot(
  alpha_pairwise_long,
  aes(
    x = Group,
    y = Value
  )
) +
  
  geom_boxplot(
    aes(fill = Group),
    width = 0.65,
    alpha = 0.35,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.5
  ) +
  
  geom_jitter(
    aes(color = Group),
    width = 0.12,
    size = 1.4,
    alpha = 0.75
  ) +
  
  facet_wrap(
    ~Metric,
    nrow = 2,
    scales = "free_y"
  ) +
  
  geom_text(
    data = control_disease_annotations,
    aes(
      x = 1.5,
      y = annotation_y,
      label = annotation
    ),
    inherit.aes = FALSE,
    size = 3.2
  ) +
  
  scale_fill_manual(
    values = colors_control_disease
  ) +
  
  scale_color_manual(
    values = colors_control_disease
  ) +
  
  labs(
    x = "Group",
    y = "Alpha Diversity Measure",
    fill = "Group",
    color = "Group"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey90",
      colour = "black",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    panel.spacing = grid::unit(0.8, "lines")
  )


# -----------------------------------------------------------------------------
# 10.11. Display and Export Combined Plot
# -----------------------------------------------------------------------------

print(p_control_disease)

ggsave(
  file.path(
    output_pairwise,
    "Control_vs_Diseased_Alpha_Diversity.pdf"
  ),
  p_control_disease,
  width = 10,
  height = 7,
  units = "in"
)

ggsave(
  file.path(
    output_pairwise,
    "Control_vs_Diseased_Alpha_Diversity_600dpi.tiff"
  ),
  p_control_disease,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  compression = "lzw"
)


# -----------------------------------------------------------------------------
# 10.12. Generate Individual Metric Plots
# -----------------------------------------------------------------------------

make_individual_plots(
  alpha_pairwise_long,
  colors_control_disease,
  output_pairwise,
  "Control_Diseased"
)


# =============================================================================
# 11. THREE-WAY ANALYSIS: GROUP A VS GROUP B VS GROUP C
# =============================================================================

# -----------------------------------------------------------------------------
# 11.1. Extract Alpha Diversity Data
# -----------------------------------------------------------------------------

threeway_extracted <- extract_alpha(ps_threeway)

alpha_threeway <- threeway_extracted$alpha_data %>%
  filter(
    Group %in% c("A", "B", "C")
  )


# -----------------------------------------------------------------------------
# 11.2. Convert Data into Long Format
# -----------------------------------------------------------------------------

alpha_threeway_long <- alpha_threeway %>%
  pivot_longer(
    cols = all_of(alpha_metrics),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  filter(
    !is.na(Value),
    is.finite(Value)
  )

alpha_threeway$Group <- factor(
  alpha_threeway$Group,
  levels = c("A", "B", "C")
)

alpha_threeway_long$Group <- factor(
  alpha_threeway_long$Group,
  levels = c("A", "B", "C")
)


# -----------------------------------------------------------------------------
# 11.3. Export Alpha Diversity Data
# -----------------------------------------------------------------------------

write.csv(
  alpha_threeway,
  file.path(
    output_threeway,
    "ABC_Alpha_Data.csv"
  ),
  row.names = FALSE
)

write.csv(
  alpha_threeway_long,
  file.path(
    output_threeway,
    "ABC_Alpha_Long.csv"
  ),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 11.4. Perform Kruskal-Wallis Tests
# -----------------------------------------------------------------------------

abc_kw <- calculate_kw(
  alpha_threeway_long
)

write.csv(
  abc_kw,
  file.path(
    output_threeway,
    "ABC_Kruskal_Wallis_Statistics.csv"
  ),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 11.5. Perform Dunn's Post-hoc Tests
# Method: Benjamini-Hochberg correction
# Comparisons: A vs B, A vs C, B vs C
# -----------------------------------------------------------------------------

abc_dunn <- lapply(
  alpha_metrics,
  function(metric) {
    
    dat <- alpha_threeway_long %>%
      filter(
        Metric == metric,
        !is.na(Group),
        is.finite(Value)
      )
    
    if (
      nrow(dat) < 2 ||
      n_distinct(dat$Group) < 2
    ) {
      return(
        data.frame(
          Comparison = character(),
          Z = numeric(),
          P.unadj = numeric(),
          P.adj = numeric(),
          Metric = character()
        )
      )
    }
    
    dunn_result <- FSA::dunnTest(
      Value ~ Group,
      data = dat,
      method = "bh"
    )
    
    dunn_result$res %>%
      mutate(
        Metric = metric
      )
  }
) %>%
  bind_rows() %>%
  select(
    Metric,
    Comparison,
    Z,
    P.unadj,
    P.adj
  )


# -----------------------------------------------------------------------------
# 11.6. Export Dunn's Post-hoc Results
# -----------------------------------------------------------------------------

write.csv(
  abc_dunn,
  file.path(
    output_threeway,
    "ABC_Dunn_Posthoc_BH_Statistics.csv"
  ),
  row.names = FALSE
)

print(abc_dunn)


# -----------------------------------------------------------------------------
# 11.7. Calculate Cliff's Delta for Pairwise Comparisons
# -----------------------------------------------------------------------------

abc_effect_sizes <- lapply(
  alpha_metrics,
  function(metric) {
    
    dat <- alpha_threeway_long %>%
      filter(
        Metric == metric
      )
    
    comparisons <- list(
      c("A", "B"),
      c("A", "C"),
      c("B", "C")
    )
    
    lapply(
      comparisons,
      function(comp) {
        
        x <- dat %>%
          filter(
            Group == comp[1]
          ) %>%
          pull(Value)
        
        y <- dat %>%
          filter(
            Group == comp[2]
          ) %>%
          pull(Value)
        
        data.frame(
          Metric = metric,
          Group1 = comp[1],
          Group2 = comp[2],
          N1 = length(x),
          N2 = length(y),
          Cliff_delta = cliffs_delta(x, y)
        )
      }
    ) %>%
      bind_rows()
  }
) %>%
  bind_rows()


# -----------------------------------------------------------------------------
# 11.8. Combine Dunn's Test and Effect Sizes
# -----------------------------------------------------------------------------

abc_dunn_final <- abc_dunn %>%
  mutate(
    Group1 = sub(
      " - .*",
      "",
      Comparison
    ),
    Group2 = sub(
      ".* - ",
      "",
      Comparison
    )
  ) %>%
  left_join(
    abc_effect_sizes,
    by = c(
      "Metric",
      "Group1",
      "Group2"
    )
  ) %>%
  mutate(
    Significance = significance_label(P.adj)
  )


# -----------------------------------------------------------------------------
# 11.9. Export Final Dunn's Test and Effect Size Table
# -----------------------------------------------------------------------------

write.csv(
  abc_dunn_final,
  file.path(
    output_threeway,
    "ABC_Dunn_Posthoc_BH_CliffsDelta.csv"
  ),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 11.10. Prepare Figure Annotations
# -----------------------------------------------------------------------------

abc_annotation <- abc_dunn_final %>%
  group_by(Metric) %>%
  mutate(
    comparison_label = paste0(
      Comparison,
      ": FDR = ",
      vapply(P.adj, format_p, character(1)),
      " (",
      Significance,
      ")"
    )
  ) %>%
  summarise(
    pairwise_label = paste(
      comparison_label,
      collapse = "\n"
    ),
    .groups = "drop"
  ) %>%
  right_join(
    abc_kw,
    by = "Metric"
  )


# -----------------------------------------------------------------------------
# 11.11. Calculate Annotation Positions
# -----------------------------------------------------------------------------

abc_plot_positions <- alpha_threeway_long %>%
  group_by(Metric) %>%
  summarise(
    y_max = max(Value, na.rm = TRUE),
    y_min = min(Value, na.rm = TRUE),
    y_range = y_max - y_min,
    .groups = "drop"
  ) %>%
  left_join(
    abc_annotation,
    by = "Metric"
  ) %>%
  mutate(
    annotation_y = y_max +
      ifelse(
        y_range == 0,
        abs(y_max) * 0.20 + 0.1,
        y_range * 0.20
      ),
    annotation = paste0(
      "Kruskal-Wallis p = ",
      vapply(KW_P_value, format_p, character(1)),
      "\n",
      ifelse(
        is.na(pairwise_label),
        "Pairwise comparisons unavailable",
        pairwise_label
      )
    )
  )


# -----------------------------------------------------------------------------
# 11.12. Generate Combined A/B/C Alpha Diversity Plot
# -----------------------------------------------------------------------------

p_abc <- ggplot(
  alpha_threeway_long,
  aes(
    x = Group,
    y = Value
  )
) +
  
  geom_boxplot(
    aes(fill = Group),
    width = 0.65,
    alpha = 0.35,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.5
  ) +
  
  geom_jitter(
    aes(color = Group),
    width = 0.12,
    size = 1.4,
    alpha = 0.75
  ) +
  
  facet_wrap(
    ~Metric,
    nrow = 2,
    scales = "free_y"
  ) +
  
  geom_text(
    data = abc_plot_positions,
    aes(
      x = 2,
      y = annotation_y,
      label = annotation
    ),
    inherit.aes = FALSE,
    size = 2.7,
    lineheight = 0.95
  ) +
  
  scale_fill_manual(
    values = colors_ABC
  ) +
  
  scale_color_manual(
    values = colors_ABC
  ) +
  
  labs(
    x = "Group",
    y = "Alpha Diversity Measure",
    fill = "Group",
    color = "Group"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    strip.background = element_rect(
      fill = "grey90",
      colour = "black",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    axis.text = element_text(size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    panel.spacing = grid::unit(0.8, "lines")
  )


# -----------------------------------------------------------------------------
# 11.13. Display and Export Combined A/B/C Plot
# -----------------------------------------------------------------------------

print(p_abc)

ggsave(
  file.path(
    output_threeway,
    "ABC_Alpha_Diversity.pdf"
  ),
  p_abc,
  width = 12,
  height = 8,
  units = "in"
)

ggsave(
  file.path(
    output_threeway,
    "ABC_Alpha_Diversity_600dpi.tiff"
  ),
  p_abc,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)


# -----------------------------------------------------------------------------
# 11.14. Generate Individual A/B/C Metric Plots
# -----------------------------------------------------------------------------

make_individual_plots(
  alpha_threeway_long,
  colors_ABC,
  output_threeway,
  "ABC"
)


# =============================================================================
# 12. SAVE R SESSION INFORMATION
# =============================================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_pairwise,
    "sessionInfo.txt"
  )
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_threeway,
    "sessionInfo.txt"
  )
)


# =============================================================================
# 13. DISPLAY FINAL STATISTICAL RESULTS
# =============================================================================

# Controls vs Diseased
print(control_disease_stats)

# A vs B vs C: Kruskal-Wallis
print(abc_kw)

# A vs B vs C: Dunn's post-hoc test and Cliff's delta
print(abc_dunn_final)


# =============================================================================
# END OF ALPHA DIVERSITY ANALYSIS
# =============================================================================