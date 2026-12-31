# =====================================================================
# COMPLETE SCRIPT: FIGURES 2E, 2F AND 2G
# ESKAPE-ASSOCIATED PREDICTED AMR ANALYSIS
# =====================================================================
#
# Starting phyloseq object: ps_new.src
#
# Required input files:
#
# 1. Figure_1D_Weighted_Predicted_AMR_Scores_Revised.csv
# 2. Control_RGI_results.txt
# 3. Diseased_RGI_results.txt
#
# Group A = NB with renal deterioration (n = 15)
# Group B = NB without renal deterioration (n = 23)
# Group C = Controls (n = 44)
#
# Total participants = 82
# D42 excluded
#
# Figure 2E: Cumulative weighted AMR scores
# Figure 2F: PCA of 34 CARD drug-class profiles
# Figure 2G: 34 individual antibiotic profiles
#
# =====================================================================


# =====================================================================
# 1. LOAD REQUIRED PACKAGES
# =====================================================================

library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
library(rstatix)
library(ggpubr)
library(vegan)
library(scales)

set.seed(123)


# =====================================================================
# 2. VALIDATE STARTING PHYLOSEQ OBJECT
# =====================================================================

stopifnot(
  exists("ps_new.src"),
  inherits(ps_new.src, "phyloseq"),
  nsamples(ps_new.src) == 83L,
  "D42" %in% sample_names(ps_new.src)
)

print(ps_new.src)


# =====================================================================
# 3. DEFINE GROUP ORDER AND COLOURS
# =====================================================================

group_order <- c("A", "B", "C")

group_colors <- c(
  "A" = "#FE786F",
  "B" = "#00A4A9",
  "C" = "#619CFF"
)


# =====================================================================
# =====================================================================
#
# FIGURE 2E
# COMMUNITY-LEVEL WEIGHTED PREDICTED AMR SCORES
# DERIVED DIRECTLY FROM FIGURE 1D
#
# =====================================================================
# =====================================================================


# =====================================================================
# 4. IMPORT ORIGINAL FIGURE 1D PARTICIPANT SCORES
# =====================================================================

message(
  "Select Figure_1D_Weighted_Predicted_AMR_Scores_Revised.csv"
)

master_1D <- read.csv(
  file.choose(),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(
  nrow(master_1D) == 83L,
  
  all(
    c("Sample", "Group", "Weighted_AMR_Score") %in%
      names(master_1D)
  ),
  
  !anyDuplicated(master_1D$Sample),
  
  all(is.finite(master_1D$Weighted_AMR_Score)),
  
  setequal(
    master_1D$Sample,
    sample_names(ps_new.src)
  ),
  
  sum(master_1D$Group == "Control") == 44L,
  
  sum(master_1D$Group == "Diseased") == 39L
)

print(table(master_1D$Group))


# =====================================================================
# 5. DEFINE GROUP A PARTICIPANTS
# =====================================================================

group_A <- c(
  "D1",
  "D10",
  "D11",
  "D12",
  "D19",
  "D21",
  "D24",
  "D25",
  "D28",
  "D30",
  "D32",
  "D37",
  "D38",
  "D46",
  "D9"
)


# =====================================================================
# 6. DEFINE GROUP B PARTICIPANTS
# =====================================================================

group_B <- c(
  "D13",
  "D14",
  "D16",
  "D17",
  "D2",
  "D20",
  "D23",
  "D26",
  "D27",
  "D29",
  "D3",
  "D31",
  "D33",
  "D34",
  "D35",
  "D36",
  "D39",
  "D40",
  "D41",
  "D47",
  "D6",
  "D7",
  "D8"
)

stopifnot(
  length(group_A) == 15L,
  
  length(group_B) == 23L,
  
  length(intersect(group_A, group_B)) == 0L,
  
  !("D42" %in% c(group_A, group_B)),
  
  setequal(
    c(group_A, group_B, "D42"),
    master_1D$Sample[
      master_1D$Group == "Diseased"
    ]
  )
)


# =====================================================================
# 7. EXCLUDE D42 AND RECLASSIFY PARTICIPANTS
# =====================================================================

data_2E <- master_1D %>%
  
  filter(Sample != "D42") %>%
  
  mutate(
    
    Original_Group = Group,
    
    Group = case_when(
      
      Sample %in% group_A ~ "A",
      
      Sample %in% group_B ~ "B",
      
      Original_Group == "Control" ~ "C",
      
      TRUE ~ NA_character_
    ),
    
    Group = factor(
      Group,
      levels = group_order
    )
  ) %>%
  
  arrange(Group, Sample)

stopifnot(
  nrow(data_2E) == 82L,
  
  !anyNA(data_2E$Group),
  
  !anyDuplicated(data_2E$Sample),
  
  identical(
    as.integer(table(data_2E$Group)),
    c(15L, 23L, 44L)
  ),
  
  !("D42" %in% data_2E$Sample)
)

print(table(data_2E$Group))


# =====================================================================
# 8. VERIFY CONCORDANCE BETWEEN FIGURES 1D AND 2E
# =====================================================================

original_scores <- master_1D$Weighted_AMR_Score[
  match(
    data_2E$Sample,
    master_1D$Sample
  )
]

stopifnot(
  identical(
    data_2E$Weighted_AMR_Score,
    original_scores
  )
)

cat(
  "\nAll 82 participant-level AMR scores",
  "are identical to Figure 1D.\n"
)


# =====================================================================
# 9. CREATE COMMON REFERENCE OBJECT
#
# CRITICAL CORRECTION:
# This object is required by Figures 2F and 2G.
# =====================================================================

reference_2F.src <- data_2E %>%
  
  dplyr::select(
    Sample,
    Group,
    Weighted_AMR_Score
  )

reference_2F.src$Sample <- as.character(
  reference_2F.src$Sample
)

reference_2F.src$Group <- factor(
  reference_2F.src$Group,
  levels = group_order
)

stopifnot(
  nrow(reference_2F.src) == 82L,
  
  ncol(reference_2F.src) == 3L,
  
  !anyDuplicated(reference_2F.src$Sample),
  
  !anyNA(reference_2F.src$Group),
  
  all(
    is.finite(
      reference_2F.src$Weighted_AMR_Score
    )
  ),
  
  identical(
    as.integer(table(reference_2F.src$Group)),
    c(15L, 23L, 44L)
  )
)

print(dim(reference_2F.src))

print(table(reference_2F.src$Group))

print(head(reference_2F.src))


# =====================================================================
# 10. FIGURE 2E PARTICIPANT SCORE OBJECT
# =====================================================================

AMR_sample_scores_2E_ABC.src <- reference_2F.src %>%
  
  rename(
    Cumulative_Weighted_AMR_Score =
      Weighted_AMR_Score
  )

print(
  as.data.frame(AMR_sample_scores_2E_ABC.src),
  row.names = FALSE,
  digits = 17
)


# =====================================================================
# 11. DESCRIPTIVE STATISTICS
# =====================================================================

summary_2E <- data_2E %>%
  
  group_by(Group) %>%
  
  summarise(
    
    N = n(),
    
    Mean = mean(Weighted_AMR_Score),
    
    SD = sd(Weighted_AMR_Score),
    
    Median = median(Weighted_AMR_Score),
    
    Q1 = quantile(
      Weighted_AMR_Score,
      0.25
    ),
    
    Q3 = quantile(
      Weighted_AMR_Score,
      0.75
    ),
    
    IQR = IQR(Weighted_AMR_Score),
    
    Minimum = min(Weighted_AMR_Score),
    
    Maximum = max(Weighted_AMR_Score),
    
    Zero_Scores = sum(
      Weighted_AMR_Score == 0
    ),
    
    .groups = "drop"
  )

print(summary_2E, width = Inf)


# =====================================================================
# 12. KRUSKAL-WALLIS TEST
# =====================================================================

KW_2E <- kruskal.test(
  
  Weighted_AMR_Score ~ Group,
  
  data = data_2E
)

KW_p_2E_ABC.src <- KW_2E$p.value

KW_results_2E <- data.frame(
  
  Statistic = unname(
    KW_2E$statistic
  ),
  
  df = unname(
    KW_2E$parameter
  ),
  
  p_value = KW_2E$p.value
)

print(KW_2E)

print(KW_results_2E)


# =====================================================================
# 13. DUNN'S POST-HOC TEST WITH BH-FDR CORRECTION
# =====================================================================

Dunn_2E <- data_2E %>%
  
  dunn_test(
    
    Weighted_AMR_Score ~ Group,
    
    p.adjust.method = "BH",
    
    detailed = TRUE
  )

pairwise_results_2E_ABC.src <- Dunn_2E %>%
  
  transmute(
    
    group1 = group1,
    
    group2 = group2,
    
    P.adj = p.adj
  )

stopifnot(
  nrow(Dunn_2E) == 3L,
  
  all(is.finite(Dunn_2E$p.adj))
)

print(Dunn_2E, width = Inf)


# =====================================================================
# 14. PREPARE FIGURE 2E STATISTICAL ANNOTATIONS
# =====================================================================

plot_max <- max(
  data_2E$Weighted_AMR_Score
)

plot_reference <- max(
  plot_max,
  0.1
)

brackets_2E <- Dunn_2E %>%
  
  mutate(
    
    Comparison_Order = case_when(
      
      group1 == "A" &
        group2 == "B" ~ 1,
      
      group1 == "B" &
        group2 == "C" ~ 2,
      
      group1 == "A" &
        group2 == "C" ~ 3
    )
  ) %>%
  
  arrange(Comparison_Order) %>%
  
  mutate(
    
    y.position = plot_max +
      plot_reference *
      c(0.15, 0.30, 0.45),
    
    p_label = paste0(
      
      "p.adj = ",
      
      formatC(
        p.adj,
        format = "f",
        digits = 4
      )
    )
  )

stopifnot(
  nrow(brackets_2E) == 3L,
  
  !anyNA(brackets_2E$Comparison_Order)
)

KW_label <- if (KW_2E$p.value < 0.001) {
  
  "Kruskal-Wallis p < 0.001"
  
} else {
  
  paste0(
    
    "Kruskal-Wallis p = ",
    
    sprintf(
      "%.3f",
      KW_2E$p.value
    )
  )
}

print(brackets_2E)


# =====================================================================
# 15. GENERATE FIGURE 2E
# ORIGINAL PLOTTING AESTHETICS
# =====================================================================

Figure_2E_ABC.src <- ggplot(
  
  data_2E,
  
  aes(
    
    x = Group,
    
    y = Weighted_AMR_Score,
    
    fill = Group
  )
  
) +
  
  geom_boxplot(
    
    width = 0.52,
    
    outlier.shape = NA,
    
    alpha = 0.65,
    
    colour = "#333333",
    
    linewidth = 0.65
    
  ) +
  
  geom_point(
    
    aes(colour = Group),
    
    position = position_jitter(
      
      width = 0.075,
      
      height = 0,
      
      seed = 123
    ),
    
    size = 2,
    
    alpha = 0.72
    
  ) +
  
  stat_summary(
    
    fun = mean,
    
    geom = "point",
    
    shape = 23,
    
    size = 3.2,
    
    fill = "white",
    
    colour = "black",
    
    stroke = 0.8
    
  ) +
  
  stat_pvalue_manual(
    
    brackets_2E,
    
    label = "p_label",
    
    xmin = "group1",
    
    xmax = "group2",
    
    y.position = "y.position",
    
    tip.length = 0.015,
    
    bracket.size = 0.6,
    
    size = 3.6,
    
    inherit.aes = FALSE
    
  ) +
  
  annotate(
    
    "text",
    
    x = 2,
    
    y = plot_max +
      0.65 * plot_reference,
    
    label = KW_label,
    
    fontface = "bold",
    
    size = 4
    
  ) +
  
  scale_fill_manual(
    
    values = group_colors
    
  ) +
  
  scale_colour_manual(
    
    values = group_colors
    
  ) +
  
  coord_cartesian(
    
    ylim = c(
      
      -0.025 * plot_reference,
      
      plot_max +
        0.75 * plot_reference
    ),
    
    clip = "off"
    
  ) +
  
  labs(
    
    title = "Community-level predicted AMR scores",
    
    x = NULL,
    
    y = "Weighted predicted AMR score"
    
  ) +
  
  theme_classic(
    
    base_size = 12
    
  ) +
  
  theme(
    
    plot.title = element_text(
      
      face = "bold",
      
      hjust = 0.5,
      
      size = 13
    ),
    
    axis.title.y = element_text(
      
      face = "bold",
      
      size = 11
    ),
    
    axis.text = element_text(
      
      colour = "black",
      
      size = 10
    ),
    
    axis.text.x = element_text(
      
      face = "bold"
    ),
    
    legend.position = "none",
    
    plot.background = element_rect(
      
      fill = "white",
      
      colour = NA
    )
  )

Figure_2E_final <- Figure_2E_ABC.src

print(Figure_2E_ABC.src)


# =====================================================================
# 16. VALIDATE FIGURE 2E
# =====================================================================

Figure_2E_Build_ABC.src <- ggplot_build(
  Figure_2E_ABC.src
)

stopifnot(
  
  nrow(
    Figure_2E_Build_ABC.src$data[[1]]
  ) == 3L,
  
  nrow(
    Figure_2E_Build_ABC.src$data[[2]]
  ) == 82L,
  
  nrow(
    Figure_2E_Build_ABC.src$data[[3]]
  ) == 3L,
  
  all(
    is.finite(
      Figure_2E_Build_ABC.src$data[[2]]$y
    )
  )
)

cat(
  "\nFigure 2E validation passed.\n"
)


# =====================================================================
# 17. EXPORT ORIGINAL FIGURE 2E RESULTS
# =====================================================================

write.csv(
  
  data_2E,
  
  "Figure_2E_Final_Participant_Scores.csv",
  
  row.names = FALSE
)

write.csv(
  
  summary_2E,
  
  "Figure_2E_Final_Descriptive_Statistics.csv",
  
  row.names = FALSE
)

write.csv(
  
  KW_results_2E,
  
  "Figure_2E_Final_Kruskal_Wallis.csv",
  
  row.names = FALSE
)

write.csv(
  
  Dunn_2E,
  
  "Figure_2E_Final_Dunn_BH_FDR.csv",
  
  row.names = FALSE
)

ggsave(
  
  "Figure_2E_Final.png",
  
  plot = Figure_2E_ABC.src,
  
  width = 6,
  
  height = 6,
  
  dpi = 600,
  
  bg = "white"
)

ggsave(
  
  "Figure_2E_Final.tiff",
  
  plot = Figure_2E_ABC.src,
  
  width = 6,
  
  height = 6,
  
  dpi = 600,
  
  compression = "lzw",
  
  bg = "white"
)

cat(
  "\nFigure 2E and statistical outputs exported successfully.\n"
)

cat(
  "\nOutput directory:",
  getwd(),
  "\n"
)


# =====================================================================
# =====================================================================
#
# FIGURE 2G
# ANTIBIOTIC-ASSOCIATED PREDICTED RESISTANCE SCORES
# OF ESKAPE GENERA
#
# ALSO RECONSTRUCT THE 34-DRUG-CLASS MATRIX FOR FIGURE 2F
#
# =====================================================================
# =====================================================================


# =====================================================================
# 18. USE EXISTING FIGURE 2E REFERENCE OBJECT
# =====================================================================

meta_2G.src <- as.data.frame(
  reference_2F.src
)

meta_2G.src$Sample <- as.character(
  meta_2G.src$Sample
)

meta_2G.src$Group <- factor(
  
  meta_2G.src$Group,
  
  levels = c("A", "B", "C")
)

stopifnot(
  
  nrow(meta_2G.src) == 82L,
  
  !anyDuplicated(meta_2G.src$Sample),
  
  !anyNA(meta_2G.src$Group),
  
  identical(
    
    as.integer(table(meta_2G.src$Group)),
    
    c(15L, 23L, 44L)
  ),
  
  setequal(
    
    setdiff(
      
      sample_names(ps_new.src),
      
      meta_2G.src$Sample
    ),
    
    "D42"
  ),
  
  all(
    is.finite(
      meta_2G.src$Weighted_AMR_Score
    )
  )
)

print(table(meta_2G.src$Group))


# =====================================================================
# 19. DEFINE SEVEN ESKAPE GENERA
# =====================================================================

ESKAPE_genera_2G.src <- c(
  
  "Acinetobacter",
  
  "Enterobacter",
  
  "Enterococcus",
  
  "Escherichia-Shigella",
  
  "Klebsiella",
  
  "Pseudomonas",
  
  "Staphylococcus"
)


# =====================================================================
# 20. DEFINE 34 SELECTED INDIVIDUAL ANTIBIOTICS
# =====================================================================

antibiotic_panel_2G.src <- sort(c(
  
  # Beta-lactams
  
  "ampicillin",
  
  "aztreonam",
  
  "cefalexin",
  
  "cefadroxil",
  
  "cefalotin",
  
  "cefaloridine",
  
  "cefatrizine",
  
  "cefazolin",
  
  "ceftazidime",
  
  "ceftriaxone",
  
  "cefepime",
  
  "imipenem",
  
  "meropenem",
  
  # Aminoglycosides
  
  "amikacin",
  
  "gentamicin",
  
  "tobramycin",
  
  "kanamycin",
  
  "netilmicin",
  
  "dibekacin",
  
  "neomycin",
  
  # Glycopeptide
  
  "vancomycin",
  
  # Polymyxins
  
  "colistin",
  
  "polymyxin B",
  
  # Tetracyclines
  
  "tetracycline",
  
  "tigecycline",
  
  # Macrolide
  
  "erythromycin",
  
  # Lincosamides
  
  "clindamycin",
  
  "lincomycin",
  
  # Phenicols
  
  "chloramphenicol",
  
  "thiamphenicol",
  
  # Rifamycins
  
  "rifampicin",
  
  "rifaximin",
  
  # Other antibiotics
  
  "fosfomycin",
  
  "trimethoprim"
))

stopifnot(
  
  length(antibiotic_panel_2G.src) == 34L,
  
  !anyDuplicated(antibiotic_panel_2G.src)
)

print(antibiotic_panel_2G.src)


# =====================================================================
# 21. DEFINE ORIGINAL 34 CARD DRUG CLASSES
#
# These are the drug classes used for Figure 1D.
# They are distinct from the 34 individual antibiotics.
# =====================================================================

CARD_Drug_Classes_2F.src <- c(
  
  "aminocoumarin antibiotic",
  
  "aminoglycoside antibiotic",
  
  "antibacterial free fatty acids",
  
  "antibiotic without defined classification",
  
  "carbapenem",
  
  "cephalosporin",
  
  "diaminopyrimidine antibiotic",
  
  "disinfecting agents and antiseptics",
  
  "elfamycin antibiotic",
  
  "fluoroquinolone antibiotic",
  
  "fusidane antibiotic",
  
  "glycopeptide antibiotic",
  
  "glycylcycline",
  
  "lincosamide antibiotic",
  
  "macrolide antibiotic",
  
  "moenomycin antibiotic",
  
  "monobactam",
  
  "mupirocin-like antibiotic",
  
  "nitrofuran antibiotic",
  
  "nitroimidazole antibiotic",
  
  "nucleoside antibiotic",
  
  "oxazolidinone antibiotic",
  
  "penicillin beta-lactam",
  
  "peptide antibiotic",
  
  "phenicol antibiotic",
  
  "phosphonic acid antibiotic",
  
  "pleuromutilin antibiotic",
  
  "polyamine antibiotic",
  
  "rifamycin antibiotic",
  
  "streptogramin A antibiotic",
  
  "streptogramin B antibiotic",
  
  "streptogramin antibiotic",
  
  "sulfonamide antibiotic",
  
  "tetracycline antibiotic"
)

stopifnot(
  
  length(CARD_Drug_Classes_2F.src) == 34L,
  
  !anyDuplicated(CARD_Drug_Classes_2F.src)
)


# =====================================================================
# 22. EXTRACT ASV ABUNDANCE MATRIX
# =====================================================================

otu_2G.src <- as(
  
  otu_table(ps_new.src),
  
  "matrix"
)

if (taxa_are_rows(ps_new.src)) {
  
  otu_2G.src <- t(otu_2G.src)
}

otu_2G.src <- otu_2G.src[
  
  meta_2G.src$Sample,
  
  taxa_names(ps_new.src),
  
  drop = FALSE
]

stopifnot(
  
  nrow(otu_2G.src) == 82L,
  
  identical(
    
    rownames(otu_2G.src),
    
    meta_2G.src$Sample
  ),
  
  all(is.finite(otu_2G.src)),
  
  all(otu_2G.src >= 0),
  
  !anyDuplicated(rownames(otu_2G.src)),
  
  !anyDuplicated(colnames(otu_2G.src))
)

print(dim(otu_2G.src))


# =====================================================================
# 23. EXTRACT AND ALIGN TAXONOMY
# =====================================================================

taxonomy_2G.src <- as(
  
  tax_table(ps_new.src),
  
  "matrix"
)

stopifnot(
  
  "Genus" %in% colnames(taxonomy_2G.src)
)

taxonomy_2G.src <- taxonomy_2G.src[
  
  colnames(otu_2G.src),
  
  ,
  
  drop = FALSE
]

genus_2G.src <- as.character(
  
  taxonomy_2G.src[, "Genus"]
)

stopifnot(
  
  identical(
    
    rownames(taxonomy_2G.src),
    
    colnames(otu_2G.src)
  )
)


# =====================================================================
# 24. RECONSTRUCT HISTORICAL ASV IDENTIFIERS
#
# Assign identifiers BEFORE ESKAPE filtering.
#
# Historical numerical mapping is retained.
# Original FASTA files are required to independently verify
# the ASV-to-RGI sequence mapping.
# =====================================================================

ASV_ID_2G.src <- paste0(
  
  "ASV",
  
  seq_len(ncol(otu_2G.src))
)

ASV_Mapping_Audit_2G.src <- data.frame(
  
  Contig = ASV_ID_2G.src,
  
  Phyloseq_Taxon = colnames(otu_2G.src),
  
  Genus = genus_2G.src,
  
  stringsAsFactors = FALSE
)


# =====================================================================
# 25. EXTRACT ESKAPE-SPECIFIC ASVs
# =====================================================================

ESKAPE_filter_2G.src <-
  
  !is.na(genus_2G.src) &
  
  genus_2G.src %in%
  ESKAPE_genera_2G.src

otu_ESKAPE_2G.src <- otu_2G.src[
  
  ,
  
  ESKAPE_filter_2G.src,
  
  drop = FALSE
]

genus_ESKAPE_2G.src <- genus_2G.src[
  
  ESKAPE_filter_2G.src
]

colnames(otu_ESKAPE_2G.src) <- ASV_ID_2G.src[
  
  ESKAPE_filter_2G.src
]

stopifnot(
  
  setequal(
    
    unique(genus_ESKAPE_2G.src),
    
    ESKAPE_genera_2G.src
  )
)

print(dim(otu_ESKAPE_2G.src))

print(table(genus_ESKAPE_2G.src))


# =====================================================================
# 26. CALCULATE TOTAL ESKAPE READS
# =====================================================================

total_ESKAPE_reads_2G.src <- rowSums(
  
  otu_ESKAPE_2G.src
)

safe_denominator_2G.src <- pmax(
  
  total_ESKAPE_reads_2G.src,
  
  1
)

stopifnot(
  
  nrow(otu_ESKAPE_2G.src) == 82L,
  
  sum(total_ESKAPE_reads_2G.src) == 63052,
  
  sum(total_ESKAPE_reads_2G.src == 0) == 5L
)

cat(
  
  "\nTotal ESKAPE reads:",
  
  sum(total_ESKAPE_reads_2G.src),
  
  "\n"
)

cat(
  
  "Zero ESKAPE participants:",
  
  sum(total_ESKAPE_reads_2G.src == 0),
  
  "\n"
)


# =====================================================================
# 27. CALCULATE WITHIN-ESKAPE RELATIVE ABUNDANCE
# =====================================================================

ESKAPE_RA_2G.src <- sweep(
  
  otu_ESKAPE_2G.src,
  
  MARGIN = 1,
  
  STATS = safe_denominator_2G.src,
  
  FUN = "/"
)

stopifnot(
  
  all(is.finite(ESKAPE_RA_2G.src)),
  
  all(ESKAPE_RA_2G.src >= 0),
  
  all(
    
    abs(
      
      rowSums(ESKAPE_RA_2G.src) -
        
        as.numeric(
          total_ESKAPE_reads_2G.src > 0
        )
      
    ) < 1e-10
  )
)


# =====================================================================
# 28. IMPORT ORIGINAL CONTROL AND DISEASED RGI RESULTS
# =====================================================================

message(
  "Select Control_RGI_results.txt"
)

rgi_control_2G.src <- read.delim(
  
  file.choose(),
  
  check.names = FALSE,
  
  quote = "",
  
  stringsAsFactors = FALSE
)

message(
  "Select Diseased_RGI_results.txt"
)

rgi_diseased_2G.src <- read.delim(
  
  file.choose(),
  
  check.names = FALSE,
  
  quote = "",
  
  stringsAsFactors = FALSE
)

print(dim(rgi_control_2G.src))

print(dim(rgi_diseased_2G.src))


# =====================================================================
# 29. COMBINE ORIGINAL CARD-RGI ANNOTATIONS
# =====================================================================

required_columns_2G.src <- c(
  
  "Contig",
  
  "Drug Class",
  
  "Antibiotic"
)

stopifnot(
  
  all(
    
    required_columns_2G.src %in%
      
      colnames(rgi_control_2G.src)
  ),
  
  all(
    
    required_columns_2G.src %in%
      
      colnames(rgi_diseased_2G.src)
  )
)

rgi_combined_2G.src <- bind_rows(
  
  rgi_control_2G.src[
    
    ,
    
    required_columns_2G.src,
    
    drop = FALSE
  ],
  
  rgi_diseased_2G.src[
    
    ,
    
    required_columns_2G.src,
    
    drop = FALSE
  ]
)

print(dim(rgi_combined_2G.src))


# =====================================================================
# 30. FUNCTION TO EXTRACT UNIQUE ASV-ANNOTATION LINKS
# =====================================================================

get_links_2G.src <- function(column) {
  
  annotation_data <- data.frame(
    
    Contig = rgi_combined_2G.src$Contig,
    
    Label = rgi_combined_2G.src[[column]],
    
    stringsAsFactors = FALSE
  )
  
  annotation_data %>%
    
    separate_rows(
      
      Label,
      
      sep = "\\s*[;|]\\s*"
    ) %>%
    
    mutate(
      
      Label = trimws(Label)
    ) %>%
    
    filter(
      
      Contig %in%
        colnames(otu_ESKAPE_2G.src),
      
      !is.na(Label),
      
      !tolower(Label) %in%
        c(
          "",
          "na",
          "n/a",
          "none",
          "nan"
        )
    ) %>%
    
    distinct(
      
      Contig,
      
      Label
    )
}


# =====================================================================
# 31. FUNCTION TO CONSTRUCT BINARY ANNOTATION MATRIX
# =====================================================================

make_binary_2G.src <- function(
    annotation_data,
    labels
) {
  
  stopifnot(
    
    all(
      
      annotation_data$Contig %in%
        
        colnames(otu_ESKAPE_2G.src)
    ),
    
    all(
      annotation_data$Label %in% labels
    )
  )
  
  binary_matrix <- matrix(
    
    0,
    
    nrow = ncol(otu_ESKAPE_2G.src),
    
    ncol = length(labels),
    
    dimnames = list(
      
      colnames(otu_ESKAPE_2G.src),
      
      labels
    )
  )
  
  if (nrow(annotation_data) > 0) {
    
    binary_matrix[
      
      cbind(
        
        match(
          
          annotation_data$Contig,
          
          rownames(binary_matrix)
        ),
        
        match(
          
          annotation_data$Label,
          
          colnames(binary_matrix)
        )
      )
      
    ] <- 1
  }
  
  return(binary_matrix)
}


# =====================================================================
# 32. EXTRACT ORIGINAL CARD DRUG-CLASS ANNOTATIONS
# =====================================================================

drug_class_links_2G.src <- get_links_2G.src(
  
  "Drug Class"
)

drug_classes_2G.src <- sort(
  
  unique(
    drug_class_links_2G.src$Label
  )
)

stopifnot(
  
  length(drug_classes_2G.src) == 34L,
  
  setequal(
    
    drug_classes_2G.src,
    
    CARD_Drug_Classes_2F.src
  )
)

print(drug_classes_2G.src)


# =====================================================================
# 33. CONSTRUCT ASV x 34 DRUG-CLASS BINARY MATRIX
# =====================================================================

drug_class_binary_2G.src <- make_binary_2G.src(
  
  drug_class_links_2G.src,
  
  drug_classes_2G.src
)

stopifnot(
  
  ncol(drug_class_binary_2G.src) == 34L,
  
  all(
    
    drug_class_binary_2G.src %in%
      c(0, 1)
  ),
  
  identical(
    
    colnames(otu_ESKAPE_2G.src),
    
    rownames(drug_class_binary_2G.src)
  )
)

print(dim(drug_class_binary_2G.src))


# =====================================================================
# 34. RECONSTRUCT PARTICIPANT x 34 DRUG-CLASS MATRIX
#
# This matrix is the input for Figure 2F.
# =====================================================================

AMR_class_matrix_2G.src <- sweep(
  
  otu_ESKAPE_2G.src %*%
    drug_class_binary_2G.src,
  
  MARGIN = 1,
  
  STATS = safe_denominator_2G.src,
  
  FUN = "/"
)

stopifnot(
  
  identical(
    
    dim(AMR_class_matrix_2G.src),
    
    c(82L, 34L)
  ),
  
  all(is.finite(AMR_class_matrix_2G.src)),
  
  all(AMR_class_matrix_2G.src >= 0),
  
  all(AMR_class_matrix_2G.src <= 1 + 1e-10),
  
  identical(
    
    rownames(AMR_class_matrix_2G.src),
    
    meta_2G.src$Sample
  ),
  
  all(
    
    AMR_class_matrix_2G.src[
      
      total_ESKAPE_reads_2G.src == 0,
      
      ,
      
      drop = FALSE
      
    ] == 0
  )
)

print(dim(AMR_class_matrix_2G.src))


# =====================================================================
# 35. VERIFY CONCORDANCE WITH FIGURE 2E
# =====================================================================

concordance_2G.src <- data.frame(
  
  Sample = meta_2G.src$Sample,
  
  Group = meta_2G.src$Group,
  
  Figure_2E_Score =
    meta_2G.src$Weighted_AMR_Score,
  
  Reconstructed_Class_Score =
    unname(
      rowSums(AMR_class_matrix_2G.src)
    )
)

concordance_2G.src$Difference <-
  
  concordance_2G.src$Reconstructed_Class_Score -
  
  concordance_2G.src$Figure_2E_Score

print(
  
  concordance_2G.src,
  
  row.names = FALSE,
  
  digits = 17
)

stopifnot(
  
  max(
    abs(concordance_2G.src$Difference)
  ) < 1e-10
)

cat(
  
  "\nSUCCESS: Reconstructed 34-drug-class scores",
  
  "match Figure 2E within numerical tolerance.\n"
)


# =====================================================================
# 36. STORE VERIFIED DRUG-CLASS MATRIX
# =====================================================================

Figure_2E_Drug_Class_Matrix_ABC.src <-
  
  AMR_class_matrix_2G.src

print(
  dim(Figure_2E_Drug_Class_Matrix_ABC.src)
)


# =====================================================================
# 37. DEFINE ANTIBIOTIC ALIASES
# =====================================================================

antibiotic_alias_2G.src <- setNames(
  
  antibiotic_panel_2G.src,
  
  tolower(antibiotic_panel_2G.src)
)

extra_alias_2G.src <- c(
  
  "cephalexin" = "cefalexin",
  
  "cephalothin" = "cefalotin",
  
  "cefalothin" = "cefalotin",
  
  "cephaloridine" = "cefaloridine",
  
  "rifampin" = "rifampicin",
  
  "kanamycin a" = "kanamycin",
  
  "gentamicin a" = "gentamicin",
  
  "gentamicin b" = "gentamicin",
  
  "gentamicin c" = "gentamicin",
  
  "colistin a" = "colistin",
  
  "colistin b" = "colistin",
  
  "polymyxin e" = "colistin",
  
  "polymyxin b1" = "polymyxin B",
  
  "polymyxin b2" = "polymyxin B",
  
  "polymyxin b3" = "polymyxin B",
  
  "polymyxin b4" = "polymyxin B"
)

antibiotic_alias_2G.src <- c(
  
  antibiotic_alias_2G.src,
  
  extra_alias_2G.src
)


# =====================================================================
# 38. EXTRACT INDIVIDUAL ANTIBIOTIC ANNOTATIONS
# =====================================================================

antibiotic_links_2G.src <- get_links_2G.src(
  
  "Antibiotic"
)

antibiotic_links_2G.src$Panel_Antibiotic <-
  
  unname(
    
    antibiotic_alias_2G.src[
      
      tolower(
        antibiotic_links_2G.src$Label
      )
    ]
  )

panel_links_2G.src <- antibiotic_links_2G.src %>%
  
  filter(
    
    !is.na(Panel_Antibiotic)
  ) %>%
  
  transmute(
    
    Contig,
    
    Label = Panel_Antibiotic
  ) %>%
  
  distinct()

stopifnot(
  
  !anyDuplicated(
    
    panel_links_2G.src[
      
      c("Contig", "Label")
    ]
  )
)

print(head(panel_links_2G.src))


# =====================================================================
# 39. CONSTRUCT ASV x 34 ANTIBIOTIC BINARY MATRIX
# =====================================================================

antibiotic_binary_2G.src <- make_binary_2G.src(
  
  panel_links_2G.src,
  
  antibiotic_panel_2G.src
)

stopifnot(
  
  ncol(antibiotic_binary_2G.src) == 34L,
  
  all(
    
    antibiotic_binary_2G.src %in%
      c(0, 1)
  ),
  
  identical(
    
    colnames(otu_ESKAPE_2G.src),
    
    rownames(antibiotic_binary_2G.src)
  )
)

print(dim(antibiotic_binary_2G.src))


# =====================================================================
# 40. CALCULATE GENUS-SPECIFIC WEIGHTED AMR SCORES
#
# Denominator:
# Total reads across all seven ESKAPE genera.
#
# All 82 participants retained.
# =====================================================================

sample_genus_drug_score_2G.src <- bind_rows(
  
  lapply(
    
    ESKAPE_genera_2G.src,
    
    function(g) {
      
      genus_index <-
        
        genus_ESKAPE_2G.src == g
      
      genus_AMR_matrix <- sweep(
        
        otu_ESKAPE_2G.src[
          
          ,
          
          genus_index,
          
          drop = FALSE
          
        ] %*%
          
          antibiotic_binary_2G.src[
            
            genus_index,
            
            ,
            
            drop = FALSE
          ],
        
        MARGIN = 1,
        
        STATS = safe_denominator_2G.src,
        
        FUN = "/"
      )
      
      data.frame(
        
        Sample = rep(
          
          meta_2G.src$Sample,
          
          times = length(
            antibiotic_panel_2G.src
          )
        ),
        
        Group = rep(
          
          meta_2G.src$Group,
          
          times = length(
            antibiotic_panel_2G.src
          )
        ),
        
        Genus = g,
        
        Antibiotic = rep(
          
          antibiotic_panel_2G.src,
          
          each = nrow(meta_2G.src)
        ),
        
        Weighted_Predicted_Score =
          
          as.vector(genus_AMR_matrix),
        
        Total_ESKAPE_Reads = rep(
          
          unname(
            total_ESKAPE_reads_2G.src
          ),
          
          times = length(
            antibiotic_panel_2G.src
          )
        ),
        
        row.names = NULL
      )
    }
  )
)

stopifnot(
  
  nrow(sample_genus_drug_score_2G.src) ==
    
    82L * 7L * 34L,
  
  !anyDuplicated(
    
    sample_genus_drug_score_2G.src[
      
      c(
        "Sample",
        "Genus",
        "Antibiotic"
      )
    ]
  ),
  
  all(
    
    is.finite(
      
      sample_genus_drug_score_2G.src$
        Weighted_Predicted_Score
    )
  ),
  
  all(
    
    sample_genus_drug_score_2G.src$
      Weighted_Predicted_Score >= 0
  ),
  
  all(
    
    sample_genus_drug_score_2G.src$
      
      Weighted_Predicted_Score[
        
        sample_genus_drug_score_2G.src$
          
          Total_ESKAPE_Reads == 0
        
      ] == 0
  )
)

print(dim(sample_genus_drug_score_2G.src))


# =====================================================================
# 41. PREPARE GROUP-LEVEL BUBBLE PLOT DATA
# =====================================================================

bubble_data_2G.src <-
  
  sample_genus_drug_score_2G.src %>%
  
  group_by(
    
    Group,
    
    Genus,
    
    Antibiotic
  ) %>%
  
  summarise(
    
    N = n(),
    
    Positive_N = sum(
      
      Weighted_Predicted_Score > 0
    ),
    
    Zero_N = sum(
      
      Weighted_Predicted_Score == 0
    ),
    
    SD = sd(
      
      Weighted_Predicted_Score
    ),
    
    Median = median(
      
      Weighted_Predicted_Score
    ),
    
    IQR = IQR(
      
      Weighted_Predicted_Score
    ),
    
    Weighted_Predicted_Score = mean(
      
      Weighted_Predicted_Score
    ),
    
    .groups = "drop"
  )

stopifnot(
  
  nrow(bubble_data_2G.src) == 714L,
  
  all(
    
    bubble_data_2G.src$N ==
      
      c(
        
        A = 15,
        
        B = 23,
        
        C = 44
        
      )[
        
        as.character(
          bubble_data_2G.src$Group
        )
      ]
  ),
  
  all(
    
    bubble_data_2G.src$Positive_N +
      
      bubble_data_2G.src$Zero_N ==
      
      bubble_data_2G.src$N
  )
)

print(dim(bubble_data_2G.src))


# =====================================================================
# 42. CALCULATE GLOBAL NORMALIZED SCORES
# =====================================================================

max_score_2G.src <- max(
  
  bubble_data_2G.src$Weighted_Predicted_Score
)

stopifnot(
  
  max_score_2G.src > 0
)

bubble_data_2G.src <- bubble_data_2G.src %>%
  
  mutate(
    
    Normalized_Score =
      
      Weighted_Predicted_Score /
      
      max_score_2G.src,
    
    Group = factor(
      
      Group,
      
      levels = c("A", "B", "C")
    ),
    
    Genus = factor(
      
      Genus,
      
      levels = ESKAPE_genera_2G.src
    ),
    
    Antibiotic = factor(
      
      Antibiotic,
      
      levels = antibiotic_panel_2G.src
    )
  )

stopifnot(
  
  all(
    bubble_data_2G.src$Normalized_Score >= 0
  ),
  
  all(
    bubble_data_2G.src$Normalized_Score <= 1
  ),
  
  abs(
    
    max(
      bubble_data_2G.src$Normalized_Score
    ) - 1
    
  ) < 1e-10
)


# =====================================================================
# 43. FILTER POSITIVE BUBBLES FOR DISPLAY ONLY
# =====================================================================

bubble_plot_data_2G.src <-
  
  bubble_data_2G.src %>%
  
  filter(
    
    Weighted_Predicted_Score > 0
  )

cat(
  
  "\nMaximum weighted score:",
  
  max_score_2G.src,
  
  "\n"
)

cat(
  
  "Positive bubbles:",
  
  nrow(bubble_plot_data_2G.src),
  
  "\n"
)


# =====================================================================
# 44. GENERATE FIGURE 2G
# ORIGINAL PLOTTING AESTHETICS
# =====================================================================

Figure_2G.src <- ggplot(
  
  bubble_data_2G.src,
  
  aes(
    
    x = Genus,
    
    y = Antibiotic
  )
  
) +
  
  geom_blank() +
  
  geom_point(
    
    data = bubble_plot_data_2G.src,
    
    aes(
      
      size = Weighted_Predicted_Score,
      
      colour = Normalized_Score
    ),
    
    alpha = 0.95
    
  ) +
  
  facet_grid(
    
    . ~ Group,
    
    drop = FALSE
    
  ) +
  
  scale_x_discrete(
    
    drop = FALSE
    
  ) +
  
  scale_y_discrete(
    
    drop = FALSE
    
  ) +
  
  scale_size_area(
    
    name = "Weighted predicted\nresistance score",
    
    max_size = 6,
    
    limits = c(
      
      0,
      
      max_score_2G.src
    ),
    
    breaks = seq(
      
      max_score_2G.src / 4,
      
      max_score_2G.src,
      
      length.out = 4
    ),
    
    labels = function(x) {
      
      sprintf("%.3f", x)
    }
    
  ) +
  
  scale_colour_gradient(
    
    low = "#00BFFF",
    
    high = "#DF00F5",
    
    name = "Normalized score",
    
    limits = c(0, 1),
    
    breaks = seq(0, 1, 0.25)
    
  ) +
  
  guides(
    
    size = guide_legend(
      
      order = 1,
      
      override.aes = list(
        
        colour = "grey20"
      )
    ),
    
    colour = guide_colourbar(
      
      order = 2
    )
    
  ) +
  
  labs(
    
    title = paste(
      
      "Antibiotic-associated predicted",
      
      "resistance profiles of the seven selected bacterial taxa"
    ),
    
    x = "Selected bacterial taxa",
    
    y = "Antibiotics"
    
  ) +
  
  theme_bw(
    
    base_size = 11
    
  ) +
  
  theme(
    
    plot.title = element_text(
      
      face = "bold",
      
      hjust = 0.5,
      
      size = 13
    ),
    
    axis.title = element_text(
      
      face = "bold",
      
      size = 12
    ),
    
    axis.text.x = element_text(
      
      angle = 55,
      
      hjust = 1,
      
      vjust = 1,
      
      colour = "black",
      
      size = 8
    ),
    
    axis.text.y = element_text(
      
      colour = "black",
      
      size = 8
    ),
    
    strip.background = element_rect(
      
      fill = "white",
      
      colour = "black"
    ),
    
    strip.text = element_text(
      
      face = "bold",
      
      size = 12
    ),
    
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      
      colour = "black",
      
      fill = NA
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      
      face = "bold"
    ),
    
    panel.spacing = grid::unit(
      
      2,
      
      "mm"
    )
  )

print(Figure_2G.src)


# =====================================================================
# 45. FINAL VALIDATION OF FIGURE 2G
# =====================================================================

stopifnot(
  
  nrow(meta_2G.src) == 82L,
  
  nrow(sample_genus_drug_score_2G.src) == 19516L,
  
  nrow(bubble_data_2G.src) == 714L,
  
  length(
    unique(bubble_data_2G.src$Genus)
  ) == 7L,
  
  length(
    unique(bubble_data_2G.src$Antibiotic)
  ) == 34L,
  
  abs(
    
    max(
      bubble_data_2G.src$Normalized_Score
    ) - 1
    
  ) < 1e-10,
  
  !anyNA(
    
    bubble_data_2G.src[
      
      c("SD", "Median", "IQR")
    ]
  )
)

# Original reference figure contained 295 positive bubbles.
# Report any discrepancy without changing calculated values.

if (nrow(bubble_plot_data_2G.src) != 295L) {
  
  warning(
    
    paste(
      
      "Figure 2G positive bubble count differs",
      
      "from the original reference of 295.",
      
      "Calculated count:",
      
      nrow(bubble_plot_data_2G.src)
    ),
    
    call. = FALSE
  )
}

cat(
  
  "\nFigure 2G structural validation checks passed.\n"
)


# =====================================================================
# =====================================================================
#
# FIGURE 2F
# PCA OF ABUNDANCE-WEIGHTED CARD DRUG-CLASS PROFILES
#
# CORRECTED INPUT:
# EXACT 34-DRUG-CLASS MATRIX USED FOR FIGURE 2E
#
# =====================================================================
# =====================================================================


# =====================================================================
# 46. USE EXISTING FIGURE 2E REFERENCE OBJECT
# =====================================================================

set.seed(123)

meta_2F <- as.data.frame(
  
  reference_2F.src
)

meta_2F$Sample <- as.character(
  
  meta_2F$Sample
)

meta_2F$Group <- factor(
  
  meta_2F$Group,
  
  levels = c("A", "B", "C")
)

stopifnot(
  
  nrow(meta_2F) == 82L,
  
  all(
    
    c(
      "Sample",
      "Group",
      "Weighted_AMR_Score"
    ) %in% colnames(meta_2F)
  ),
  
  !anyDuplicated(meta_2F$Sample),
  
  !anyNA(meta_2F$Group),
  
  all(
    is.finite(meta_2F$Weighted_AMR_Score)
  ),
  
  identical(
    
    as.integer(table(meta_2F$Group)),
    
    c(15L, 23L, 44L)
  )
)

print(table(meta_2F$Group))


# =====================================================================
# 47. USE VERIFIED 34-DRUG-CLASS MATRIX
#
# CRITICAL CORRECTION:
#
# No separate CSV import.
# No all-antibiotic matrix.
# No restriction to the 34 individual antibiotics.
# =====================================================================

AMR_matrix_2F <- as.matrix(
  
  Figure_2E_Drug_Class_Matrix_ABC.src
)

stopifnot(
  
  identical(
    
    dim(AMR_matrix_2F),
    
    c(82L, 34L)
  ),
  
  all(is.finite(AMR_matrix_2F)),
  
  all(AMR_matrix_2F >= 0),
  
  !anyDuplicated(
    rownames(AMR_matrix_2F)
  ),
  
  !anyDuplicated(
    colnames(AMR_matrix_2F)
  ),
  
  setequal(
    
    colnames(AMR_matrix_2F),
    
    CARD_Drug_Classes_2F.src
  ),
  
  setequal(
    
    rownames(AMR_matrix_2F),
    
    meta_2F$Sample
  )
)


# =====================================================================
# 48. ALIGN MATRIX WITH FIGURE 2E REFERENCE
# =====================================================================

AMR_matrix_2F <- AMR_matrix_2F[
  
  meta_2F$Sample,
  
  ,
  
  drop = FALSE
]

stopifnot(
  
  identical(
    
    rownames(AMR_matrix_2F),
    
    meta_2F$Sample
  ),
  
  nrow(AMR_matrix_2F) == 82L,
  
  ncol(AMR_matrix_2F) == 34L
)

cat(
  
  "\nOriginal Figure 2F matrix dimensions:",
  
  dim(AMR_matrix_2F),
  
  "\n"
)


# =====================================================================
# 49. VERIFY EXACT CONCORDANCE BETWEEN FIGURES 2E AND 2F
# =====================================================================

Concordance_2F.src <- data.frame(
  
  Sample = meta_2F$Sample,
  
  Group = meta_2F$Group,
  
  Figure_2E_Score =
    
    meta_2F$Weighted_AMR_Score,
  
  Figure_2F_Reconstructed_Score =
    
    unname(
      rowSums(AMR_matrix_2F)
    )
)

Concordance_2F.src$Difference <-
  
  Concordance_2F.src$
  Figure_2F_Reconstructed_Score -
  
  Concordance_2F.src$
  Figure_2E_Score

print(
  
  Concordance_2F.src,
  
  row.names = FALSE,
  
  digits = 17
)

stopifnot(
  
  max(
    
    abs(Concordance_2F.src$Difference)
    
  ) < 1e-10
)

cat(
  
  "\nSUCCESS: All 82 participant-level scores",
  
  "match Figure 2E within numerical tolerance.\n"
)


# =====================================================================
# 50. REMOVE ZERO-VARIANCE DRUG-CLASS COLUMNS
#
# Only nonconstant columns can be standardized.
# All 82 participants remain in the PCA.
# =====================================================================

drug_class_sd_2F <- apply(
  
  AMR_matrix_2F,
  
  2,
  
  sd
)

Zero_Variance_Drug_Classes_2F.src <-
  
  names(drug_class_sd_2F)[
    
    drug_class_sd_2F == 0
  ]

AMR_matrix_2F_pca <- AMR_matrix_2F[
  
  ,
  
  drug_class_sd_2F > 0,
  
  drop = FALSE
]

stopifnot(
  
  nrow(AMR_matrix_2F_pca) == 82L,
  
  ncol(AMR_matrix_2F_pca) >= 2L,
  
  ncol(AMR_matrix_2F_pca) <= 34L,
  
  all(is.finite(AMR_matrix_2F_pca)),
  
  all(
    
    apply(
      
      AMR_matrix_2F_pca,
      
      2,
      
      sd
      
    ) > 0
  )
)

cat(
  
  "\nOriginal drug classes:",
  
  ncol(AMR_matrix_2F),
  
  "\n"
)

cat(
  
  "Drug classes used for PCA:",
  
  ncol(AMR_matrix_2F_pca),
  
  "\n"
)

cat(
  
  "Zero-variance drug classes removed:",
  
  length(Zero_Variance_Drug_Classes_2F.src),
  
  "\n"
)

print(Zero_Variance_Drug_Classes_2F.src)


# =====================================================================
# 51. PERFORM PCA
#
# Original PCA settings retained.
# =====================================================================

pca_2F <- prcomp(
  
  AMR_matrix_2F_pca,
  
  center = TRUE,
  
  scale. = TRUE
)

var_2F <- 100 *
  
  pca_2F$sdev^2 /
  
  sum(pca_2F$sdev^2)

cat(
  
  "\nPC1 =",
  
  round(var_2F[1], 2),
  
  "%\n"
)

cat(
  
  "PC2 =",
  
  round(var_2F[2], 2),
  
  "%\n"
)

cat(
  
  "Combined PC1 and PC2 =",
  
  round(sum(var_2F[1:2]), 2),
  
  "%\n"
)


# =====================================================================
# 52. PREPARE PCA PLOTTING TABLE
# =====================================================================

pca_scores_2F <- data.frame(
  
  Sample = meta_2F$Sample,
  
  Group = meta_2F$Group,
  
  PC1 = pca_2F$x[, 1],
  
  PC2 = pca_2F$x[, 2],
  
  Weighted_AMR_Score =
    
    meta_2F$Weighted_AMR_Score,
  
  row.names = NULL
)

stopifnot(
  
  nrow(pca_scores_2F) == 82L,
  
  !anyDuplicated(pca_scores_2F$Sample),
  
  all(is.finite(pca_scores_2F$PC1)),
  
  all(is.finite(pca_scores_2F$PC2)),
  
  identical(
    
    pca_scores_2F$Sample,
    
    rownames(AMR_matrix_2F_pca)
  )
)

print(head(pca_scores_2F))


# =====================================================================
# 53. CREATE STANDARDIZED PCA INPUT MATRIX
# =====================================================================

Standardized_Matrix_2F.src <- scale(
  
  AMR_matrix_2F_pca,
  
  center = TRUE,
  
  scale = TRUE
)

stopifnot(
  
  nrow(Standardized_Matrix_2F.src) == 82L,
  
  all(is.finite(Standardized_Matrix_2F.src))
)


# =====================================================================
# 54. CALCULATE EUCLIDEAN DISTANCES
# =====================================================================

dist_2F <- dist(
  
  Standardized_Matrix_2F.src,
  
  method = "euclidean"
)

stopifnot(
  
  attr(dist_2F, "Size") == 82L,
  
  all(is.finite(dist_2F))
)


# =====================================================================
# 55. PERMANOVA
#
# 9999 permutations
# Seed = 123
# =====================================================================

set.seed(123)

PERMANOVA_2F <- adonis2(
  
  dist_2F ~ Group,
  
  data = pca_scores_2F,
  
  permutations = 9999
)

print(PERMANOVA_2F)


# =====================================================================
# 56. VERIFY PERMANOVA TOTAL SUM OF SQUARES
#
# For a standardized Euclidean distance matrix:
#
# Total SS = (N - 1) x number of variables
# =====================================================================

Expected_Total_SS_2F.src <-
  
  (nrow(AMR_matrix_2F_pca) - 1) *
  
  ncol(AMR_matrix_2F_pca)

Observed_Total_SS_2F.src <-
  
  PERMANOVA_2F["Total", "SumOfSqs"]

stopifnot(
  
  isTRUE(
    
    all.equal(
      
      as.numeric(Observed_Total_SS_2F.src),
      
      as.numeric(Expected_Total_SS_2F.src),
      
      tolerance = 1e-10
    )
  )
)

cat(
  
  "\nExpected PERMANOVA total SS:",
  
  Expected_Total_SS_2F.src,
  
  "\n"
)

cat(
  
  "Observed PERMANOVA total SS:",
  
  Observed_Total_SS_2F.src,
  
  "\n"
)


# =====================================================================
# 57. PERMDISP
#
# Original settings retained.
# =====================================================================

disp_2F <- betadisper(
  
  dist_2F,
  
  pca_scores_2F$Group,
  
  type = "median",
  
  bias.adjust = TRUE
)

set.seed(123)

PERMDISP_2F <- permutest(
  
  disp_2F,
  
  permutations = 9999
)

print(PERMDISP_2F)


# =====================================================================
# 58. DEFINE ORIGINAL GROUP COLOURS
# =====================================================================

group_cols <- c(
  
  "A" = "#FE786F",
  
  "B" = "#00A4A9",
  
  "C" = "#619CFF"
)


# =====================================================================
# 59. GENERATE FIGURE 2F
# ORIGINAL PLOTTING AESTHETICS
# =====================================================================

Figure_2F_ABC.src <- ggplot(
  
  pca_scores_2F,
  
  aes(
    
    x = PC1,
    
    y = PC2,
    
    colour = Group,
    
    fill = Group
  )
  
) +
  
  stat_ellipse(
    
    geom = "polygon",
    
    type = "norm",
    
    level = 0.95,
    
    alpha = 0.16,
    
    linewidth = 0.6,
    
    show.legend = FALSE
    
  ) +
  
  geom_point(
    
    size = 2.4,
    
    alpha = 0.9
    
  ) +
  
  scale_colour_manual(
    
    values = group_cols
    
  ) +
  
  scale_fill_manual(
    
    values = group_cols
    
  ) +
  
  labs(
    
    x = sprintf(
      
      "PC1 (%.2f%%)",
      
      var_2F[1]
    ),
    
    y = sprintf(
      
      "PC2 (%.2f%%)",
      
      var_2F[2]
    ),
    
    colour = "Group",
    
    fill = "Group"
    
  ) +
  
  theme_classic(
    
    base_size = 12
    
  ) +
  
  theme(
    
    axis.title = element_text(
      
      face = "bold",
      
      size = 13
    ),
    
    axis.text = element_text(
      
      colour = "black",
      
      size = 11
    ),
    
    legend.position = "right",
    
    legend.title = element_text(
      
      face = "bold"
    ),
    
    panel.grid = element_blank()
  )

print(Figure_2F_ABC.src)


# =====================================================================
# 60. STORE FINAL FIGURE 2F OBJECTS
# =====================================================================

AMR_matrix_2F_ABC.src <-
  
  AMR_matrix_2F

pca_input_2F_ABC.src <-
  
  AMR_matrix_2F_pca

pca_2F_ABC.src <-
  
  pca_2F

PCA_PERMANOVA_2F_ABC.src <-
  
  PERMANOVA_2F

PCA_PERMDISP_2F_ABC.src <-
  
  PERMDISP_2F

Figure_2F_PCA_Coordinates_ABC.src <-
  
  pca_scores_2F

Figure_2F_AMR_Input_Matrix_ABC.src <-
  
  AMR_matrix_2F

Figure_2F_Final_PCA_Matrix_ABC.src <-
  
  AMR_matrix_2F_pca

Figure_2F_Standardized_Matrix_ABC.src <-
  
  Standardized_Matrix_2F.src

Figure_2F_PCA_Variance_ABC.src <- data.frame(
  
  PC = paste0(
    
    "PC",
    
    seq_along(var_2F)
  ),
  
  Explained_Variance_Percent = var_2F,
  
  Cumulative_Variance_Percent = cumsum(var_2F)
)

Figure_2F_PCA_Loadings_ABC.src <- data.frame(
  
  Drug_Class = rownames(pca_2F$rotation),
  
  pca_2F$rotation,
  
  row.names = NULL,
  
  check.names = FALSE
)


# =====================================================================
# 61. PREPARE COMPLETE FIGURE 2F STATISTICS
# =====================================================================

Figure_2F_Statistics_ABC.src <- data.frame(
  
  N_A = sum(meta_2F$Group == "A"),
  
  N_B = sum(meta_2F$Group == "B"),
  
  N_C = sum(meta_2F$Group == "C"),
  
  Total_N = nrow(meta_2F),
  
  Zero_ESKAPE_N = sum(
    
    total_ESKAPE_reads_2G.src == 0
  ),
  
  Original_Drug_Classes =
    
    ncol(AMR_matrix_2F),
  
  Drug_Classes_Used =
    
    ncol(AMR_matrix_2F_pca),
  
  Zero_Variance_Classes_Removed =
    
    length(Zero_Variance_Drug_Classes_2F.src),
  
  PC1_Percent = var_2F[1],
  
  PC2_Percent = var_2F[2],
  
  Combined_PC1_PC2_Percent =
    
    sum(var_2F[1:2]),
  
  PERMANOVA_Df =
    
    PERMANOVA_2F[1, "Df"],
  
  PERMANOVA_Residual_Df =
    
    PERMANOVA_2F["Residual", "Df"],
  
  PERMANOVA_Sum_of_Squares =
    
    PERMANOVA_2F[1, "SumOfSqs"],
  
  PERMANOVA_Residual_Sum_of_Squares =
    
    PERMANOVA_2F["Residual", "SumOfSqs"],
  
  PERMANOVA_Total_SS =
    
    PERMANOVA_2F["Total", "SumOfSqs"],
  
  PERMANOVA_F =
    
    PERMANOVA_2F[1, "F"],
  
  PERMANOVA_R2 =
    
    PERMANOVA_2F[1, "R2"],
  
  PERMANOVA_p =
    
    PERMANOVA_2F[1, "Pr(>F)"],
  
  PERMDISP_F =
    
    PERMDISP_2F$tab[1, "F"],
  
  PERMDISP_p =
    
    PERMDISP_2F$tab[1, "Pr(>F)"],
  
  Permutations = 9999L,
  
  Seed = 123L
)

print(
  
  Figure_2F_Statistics_ABC.src,
  
  row.names = FALSE,
  
  digits = 17
)


# =====================================================================
# 62. FINAL FIGURE 2F VALIDATION
# =====================================================================

Figure_2F_Build_ABC.src <- ggplot_build(
  
  Figure_2F_ABC.src
)

stopifnot(
  
  nrow(
    Figure_2F_Build_ABC.src$data[[2]]
  ) == 82L,
  
  all(
    
    is.finite(
      Figure_2F_Build_ABC.src$data[[2]]$x
    )
  ),
  
  all(
    
    is.finite(
      Figure_2F_Build_ABC.src$data[[2]]$y
    )
  ),
  
  identical(
    
    as.integer(
      table(pca_scores_2F$Group)
    ),
    
    c(15L, 23L, 44L)
  ),
  
  ncol(AMR_matrix_2F) == 34L,
  
  max(
    abs(Concordance_2F.src$Difference)
  ) < 1e-10
)

cat(
  
  "\nFigure 2F numerical validation checks passed.\n"
)


# =====================================================================
# 63. FINAL PARTICIPANT RETENTION TABLE
# =====================================================================

Participant_Retention_2EFG.src <- data.frame(
  
  Sample = meta_2F$Sample,
  
  Group = meta_2F$Group,
  
  Total_ESKAPE_Reads = unname(
    
    total_ESKAPE_reads_2G.src[
      meta_2F$Sample
    ]
  ),
  
  Weighted_AMR_Score =
    
    meta_2F$Weighted_AMR_Score
  
) %>%
  
  group_by(Group) %>%
  
  summarise(
    
    N = n(),
    
    ESKAPE_Positive = sum(
      
      Total_ESKAPE_Reads > 0
    ),
    
    Zero_ESKAPE = sum(
      
      Total_ESKAPE_Reads == 0
    ),
    
    AMR_Positive = sum(
      
      Weighted_AMR_Score > 0
    ),
    
    Zero_AMR = sum(
      
      Weighted_AMR_Score == 0
    ),
    
    .groups = "drop"
  )

print(Participant_Retention_2EFG.src)

stopifnot(
  
  sum(Participant_Retention_2EFG.src$N) == 82L,
  
  sum(
    Participant_Retention_2EFG.src$Zero_ESKAPE
  ) == 5L
)


# =====================================================================
# 64. FINAL CONCORDANCE SUMMARY
# =====================================================================

Final_Concordance_2EFG.src <- data.frame(
  
  Figure = c(
    
    "Figure 2E",
    
    "Figure 2F",
    
    "Figure 2G"
  ),
  
  Participants = c(
    
    nrow(data_2E),
    
    nrow(pca_scores_2F),
    
    length(
      unique(
        sample_genus_drug_score_2G.src$Sample
      )
    )
  ),
  
  Resistance_Annotations = c(
    
    "34 CARD drug classes",
    
    "34 CARD drug classes",
    
    "34 individual antibiotics"
  ),
  
  Group_A = c(15L, 15L, 15L),
  
  Group_B = c(23L, 23L, 23L),
  
  Group_C = c(44L, 44L, 44L),
  
  Zero_ESKAPE_Participants = c(5L, 5L, 5L)
)

print(
  
  Final_Concordance_2EFG.src,
  
  row.names = FALSE
)


# =====================================================================
# 65. DISPLAY ALL THREE FINAL FIGURES
# =====================================================================

print(Figure_2E_ABC.src)

print(Figure_2F_ABC.src)

print(Figure_2G.src)


# =====================================================================
# 66. PRINT FINAL STATISTICS
# =====================================================================

cat(
  "\n==============================================\n"
)

cat(
  "FIGURE 2E: KRUSKAL-WALLIS TEST\n"
)

cat(
  "==============================================\n"
)

print(KW_2E)

cat(
  "\nFIGURE 2E: DUNN'S BH-ADJUSTED COMPARISONS\n"
)

print(Dunn_2E, width = Inf)

cat(
  "\n==============================================\n"
)

cat(
  "FIGURE 2F: PCA EXPLAINED VARIANCE\n"
)

cat(
  "==============================================\n"
)

print(var_2F[1:2])

cat(
  "\nFIGURE 2F: PERMANOVA\n"
)

print(PERMANOVA_2F)

cat(
  "\nFIGURE 2F: PERMDISP\n"
)

print(PERMDISP_2F)

cat(
  "\n==============================================\n"
)

cat(
  "FIGURE 2G: BUBBLE PLOT SUMMARY\n"
)

cat(
  "==============================================\n"
)

cat(
  
  "Total genus-antibiotic-group combinations:",
  
  nrow(bubble_data_2G.src),
  
  "\n"
)

cat(
  
  "Positive bubbles:",
  
  nrow(bubble_plot_data_2G.src),
  
  "\n"
)

cat(
  
  "Zero-score combinations:",
  
  sum(
    bubble_data_2G.src$Weighted_Predicted_Score == 0
  ),
  
  "\n"
)

cat(
  
  "Maximum weighted predicted score:",
  
  max_score_2G.src,
  
  "\n"
)

cat(
  "\nAll three figure sections completed.\n"
)


# =====================================================================
# END OF COMPLETE SCRIPT
# =====================================================================