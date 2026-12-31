# =====================================================================
# FIGURES 1D AND 1E: ESKAPE-ASSOCIATED RGI ANNOTATION PROFILES
# =====================================================================
#
# Starting object: ps_new.src
#
# RGI inputs:
# Control_RGI_results.txt
# Diseased_RGI_results.txt
#
# Figure 1D:
# Cumulative weighted scores across 34 CARD drug classes.
#
# Figure 1E:
# Genus-specific weighted scores across 34 individual antibiotics.
#
# Control  = 44
# Diseased = 39
# Total    = 83
#
# All seven ESKAPE genera retained.
# All five zero-ESKAPE participants retained.
# D42 included.
#
# Within-ESKAPE relative abundance weighting.
# No additional normalization of plotted scores.
# No automatic saving or exporting.
#
# Historical ASV mapping requires independent sequence verification.
# 16S-derived RGI annotations are exploratory and do not establish
# functional antimicrobial resistance.
# =====================================================================


# =====================================================================
# 1. LOAD REQUIRED PACKAGES
# =====================================================================

library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)

set.seed(123)


# =====================================================================
# 2. DEFINE STARTING PHYLOSEQ OBJECT
# =====================================================================

if (exists("ps_new.src", inherits = TRUE)) {
  
  ps_1DE.src <- ps_new.src
  
  message("Using ps_new.src")
  
} else if (exists("ps_new.rc", inherits = TRUE)) {
  
  ps_1DE.src <- ps_new.rc
  
  message("Using ps_new.rc")
  
} else {
  
  stop(
    "Load the original Control vs Diseased phyloseq object first."
  )
  
}

stopifnot(
  inherits(ps_1DE.src, "phyloseq"),
  nsamples(ps_1DE.src) == 83,
  ntaxa(ps_1DE.src) == 27417,
  "D42" %in% sample_names(ps_1DE.src)
)


# =====================================================================
# 3. OPTIONAL INPUT FILE PATHS
#
# Supply both original RGI FASTA files to independently verify
# the historical ASV mapping.
#
# Otherwise leave these paths as NULL.
# =====================================================================

control_fasta_path <- NULL

diseased_fasta_path <- NULL


# Optional previously exported reference tables

reference_1D_path <- NULL

# Figure_1D_Weighted_Predicted_AMR_Scores_Revised.csv

reference_1E_path <- NULL

# 1E_BubblePlot_Revised.csv


# Original CARD-RGI output paths
# If NULL, file.choose() will be used.

control_rgi_path <- NULL

diseased_rgi_path <- NULL


# =====================================================================
# 4. DEFINE SEVEN ESKAPE-ASSOCIATED GENERA
# =====================================================================

eskape_genera <- c(
  "Acinetobacter",
  "Enterobacter",
  "Enterococcus",
  "Escherichia-Shigella",
  "Klebsiella",
  "Pseudomonas",
  "Staphylococcus"
)

group_levels <- c(
  "Control",
  "Diseased"
)

group_colors <- c(
  Control = "#619CFF",
  Diseased = "#FE786F"
)


# =====================================================================
# 5. DEFINE 34 INDIVIDUAL ANTIBIOTICS
#
# Fixed antibiotic display order from reference Figure 1E.
# =====================================================================

antibiotic_order_1E <- c(
  "erythromycin",
  "tetracycline",
  "chloramphenicol",
  "vancomycin",
  "gentamicin",
  "trimethoprim",
  "tobramycin",
  "thiamphenicol",
  "rifampicin",
  "kanamycin",
  "amikacin",
  "dibekacin",
  "netilmicin",
  "clindamycin",
  "colistin",
  "rifaximin",
  "ampicillin",
  "tigecycline",
  "aztreonam",
  "polymyxin B",
  "meropenem",
  "neomycin",
  "lincomycin",
  "fosfomycin",
  "cefepime",
  "cefalotin",
  "ceftriaxone",
  "imipenem",
  "ceftazidime",
  "cefazolin",
  "cefaloridine",
  "cefadroxil",
  "cefalexin",
  "cefatrizine"
)

panel <- sort(
  antibiotic_order_1E
)


# =====================================================================
# 6. DEFINE 34 CARD DRUG-CLASS LABELS
#
# Figure 1D uses these original CARD annotation categories.
#
# These are distinct from the 34 individual antibiotics
# included in Figure 1E.
# =====================================================================

drug_classes_1D <- c(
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
  length(panel) == 34,
  !anyDuplicated(panel),
  
  length(drug_classes_1D) == 34,
  !anyDuplicated(drug_classes_1D)
)


# =====================================================================
# 7. CLASSIFICATION OF THE 34 SELECTED ANTIBIOTICS
#
# Documentation only.
#
# These classifications are NOT used to infer individual
# antibiotic annotations from RGI drug-class annotations.
# =====================================================================

Antibiotic_Panel_1E.src <- bind_rows(
  
  data.frame(
    Drug_Class = "Penicillin beta-lactam",
    Antibiotic = "ampicillin"
  ),
  
  data.frame(
    Drug_Class = "Monobactam",
    Antibiotic = "aztreonam"
  ),
  
  data.frame(
    Drug_Class = "Cephalosporin",
    Antibiotic = c(
      "cefalexin",
      "cefadroxil",
      "cefalotin",
      "cefaloridine",
      "cefatrizine",
      "cefazolin",
      "ceftazidime",
      "ceftriaxone",
      "cefepime"
    )
  ),
  
  data.frame(
    Drug_Class = "Carbapenem",
    Antibiotic = c(
      "imipenem",
      "meropenem"
    )
  ),
  
  data.frame(
    Drug_Class = "Aminoglycoside",
    Antibiotic = c(
      "amikacin",
      "gentamicin",
      "tobramycin",
      "kanamycin",
      "netilmicin",
      "dibekacin",
      "neomycin"
    )
  ),
  
  data.frame(
    Drug_Class = "Glycopeptide",
    Antibiotic = "vancomycin"
  ),
  
  data.frame(
    Drug_Class = "Polymyxin",
    Antibiotic = c(
      "colistin",
      "polymyxin B"
    )
  ),
  
  data.frame(
    Drug_Class = "Tetracycline",
    Antibiotic = "tetracycline"
  ),
  
  data.frame(
    Drug_Class = "Glycylcycline",
    Antibiotic = "tigecycline"
  ),
  
  data.frame(
    Drug_Class = "Macrolide",
    Antibiotic = "erythromycin"
  ),
  
  data.frame(
    Drug_Class = "Lincosamide",
    Antibiotic = c(
      "clindamycin",
      "lincomycin"
    )
  ),
  
  data.frame(
    Drug_Class = "Phenicol",
    Antibiotic = c(
      "chloramphenicol",
      "thiamphenicol"
    )
  ),
  
  data.frame(
    Drug_Class = "Rifamycin",
    Antibiotic = c(
      "rifampicin",
      "rifaximin"
    )
  ),
  
  data.frame(
    Drug_Class = "Phosphonic acid",
    Antibiotic = "fosfomycin"
  ),
  
  data.frame(
    Drug_Class = "Diaminopyrimidine",
    Antibiotic = "trimethoprim"
  )
  
)

stopifnot(
  nrow(Antibiotic_Panel_1E.src) == 34,
  
  setequal(
    Antibiotic_Panel_1E.src$Antibiotic,
    panel
  )
)

CARD_Drug_Classes_1D.src <- data.frame(
  Drug_Class = drug_classes_1D
)

print(Antibiotic_Panel_1E.src)

print(CARD_Drug_Classes_1D.src)


# =====================================================================
# 8. EXTRACT ORIGINAL ASV ABUNDANCE MATRIX
# =====================================================================

otu <- as(
  otu_table(ps_1DE.src),
  "matrix"
)

# Convert to participants x ASVs

if (taxa_are_rows(ps_1DE.src)) {
  
  otu <- t(otu)
  
}

otu <- otu[
  sample_names(ps_1DE.src),
  taxa_names(ps_1DE.src),
  drop = FALSE
]

stopifnot(
  all(is.finite(otu)),
  all(otu >= 0),
  all(otu == round(otu)),
  !anyDuplicated(rownames(otu)),
  !anyDuplicated(colnames(otu))
)


# =====================================================================
# 9. EXTRACT AND ALIGN PARTICIPANT METADATA
# =====================================================================

meta <- as.data.frame(
  as(
    sample_data(ps_1DE.src),
    "data.frame"
  )
)

stopifnot(
  "Group" %in% names(meta),
  
  setequal(
    rownames(meta),
    rownames(otu)
  )
)

meta <- meta[
  rownames(otu),
  ,
  drop = FALSE
]

meta$Sample <- rownames(meta)

meta$Group <- trimws(
  as.character(meta$Group)
)

meta$Group[
  !is.na(meta$Group) &
    meta$Group == "Controls"
] <- "Control"

meta$Group <- factor(
  meta$Group,
  levels = group_levels
)

stopifnot(
  !anyNA(meta$Group),
  
  identical(
    as.integer(table(meta$Group)),
    c(44L, 39L)
  )
)


# =====================================================================
# 10. PRESERVE ORIGINAL PARTICIPANT ORDER
#
# IMPORTANT:
#
# The original master_1D table was arranged by Group and
# lexicographic sample ID order.
#
# This is necessary for reproducing the original jitter
# positions with seed = 123.
#
# Do not rearrange participants numerically.
# =====================================================================

idx <- order(
  meta$Group,
  meta$Sample,
  method = "radix"
)

meta <- meta[
  idx,
  ,
  drop = FALSE
]

otu <- otu[
  meta$Sample,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(otu),
    meta$Sample
  )
)


# =====================================================================
# 11. EXTRACT AND ALIGN TAXONOMY
# =====================================================================

tax <- as(
  tax_table(ps_1DE.src),
  "matrix"
)

stopifnot(
  "Genus" %in% colnames(tax),
  
  setequal(
    rownames(tax),
    colnames(otu)
  )
)

tax <- tax[
  colnames(otu),
  ,
  drop = FALSE
]

gen <- as.character(
  tax[, "Genus"]
)

# Retain original historical genus nomenclature.


# =====================================================================
# 12. RECONSTRUCT HISTORICAL ASV IDENTIFIERS
#
# Identifiers assigned BEFORE restricting to ESKAPE genera.
#
# This retains the historical numerical mapping but does not
# independently establish nucleotide sequence identity.
# =====================================================================

keys <- paste0(
  "ASV",
  seq_len(ncol(otu))
)

ASV_Mapping_Audit_1DE.src <- data.frame(
  Contig = keys,
  Phyloseq_Taxon = colnames(otu),
  Genus = gen,
  stringsAsFactors = FALSE
)


# =====================================================================
# 13. EXTRACT ESKAPE-ASSOCIATED ASVs
# =====================================================================

keep <- !is.na(gen) &
  gen %in% eskape_genera

stopifnot(
  setequal(
    unique(gen[keep]),
    eskape_genera
  )
)

counts <- otu[
  ,
  keep,
  drop = FALSE
]

gen <- gen[keep]

colnames(counts) <- keys[keep]


# =====================================================================
# 14. CALCULATE TOTAL ESKAPE READS
#
# Denominator:
# Total reads across all seven ESKAPE genera per participant.
#
# NOT total whole-microbiome reads.
#
# All zero-ESKAPE participants retained.
# =====================================================================

totals <- rowSums(counts)

den <- ifelse(
  totals > 0,
  totals,
  1
)

stopifnot(
  sum(totals) == 63762,
  sum(totals == 0) == 5
)


# =====================================================================
# 15. CALCULATE WITHIN-ESKAPE RELATIVE ABUNDANCE
# =====================================================================

ESKAPE_RA_1DE.src <- sweep(
  counts,
  MARGIN = 1,
  STATS = den,
  FUN = "/"
)

stopifnot(
  
  all(
    abs(
      rowSums(ESKAPE_RA_1DE.src) -
        (totals > 0)
    ) < 1e-10
  )
  
)


# =====================================================================
# 16. FUNCTION TO IMPORT ORIGINAL CARD-RGI OUTPUTS
# =====================================================================

read_rgi <- function(path) {
  
  x <- read.delim(
    path,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )
  
  nm <- tolower(
    gsub(
      "[^A-Za-z0-9]",
      "",
      names(x)
    )
  )
  
  need <- c(
    "contig",
    "drugclass",
    "antibiotic"
  )
  
  stopifnot(
    
    all(
      vapply(
        need,
        function(k) sum(nm == k) == 1,
        logical(1)
      )
    )
    
  )
  
  y <- x[
    ,
    match(need, nm),
    drop = FALSE
  ]
  
  names(y) <- c(
    "Contig",
    "Drug Class",
    "Antibiotic"
  )
  
  y$Contig <- trimws(
    as.character(y$Contig)
  )
  
  y
  
}


# =====================================================================
# 17. IMPORT ORIGINAL CONTROL AND DISEASED CARD-RGI OUTPUTS
# =====================================================================

message(
  "Select original Control_RGI_results.txt"
)

rgi_control_1DE.src <- read_rgi(
  
  if (is.null(control_rgi_path)) {
    
    file.choose()
    
  } else {
    
    control_rgi_path
    
  }
  
)

message(
  "Select original Diseased_RGI_results.txt"
)

rgi_diseased_1DE.src <- read_rgi(
  
  if (is.null(diseased_rgi_path)) {
    
    file.choose()
    
  } else {
    
    diseased_rgi_path
    
  }
  
)


# =====================================================================
# 18. OPTIONAL ORIGINAL FASTA SEQUENCE AUDIT
#
# Both original RGI input FASTA files are required.
#
# Newly renumbered FASTA files must not be substituted.
# =====================================================================

if (
  xor(
    is.null(control_fasta_path),
    is.null(diseased_fasta_path)
  )
) {
  
  stop(
    "Supply both original FASTA paths, or leave both NULL."
  )
  
}

if (!is.null(control_fasta_path)) {
  
  if (
    !requireNamespace(
      "Biostrings",
      quietly = TRUE
    )
  ) {
    
    stop("Install Biostrings for the FASTA audit.")
    
  }
  
  current_seq <- colnames(otu)
  
  if (
    !all(
      grepl(
        "^[ACGTRYSWKMBDHVN]+$",
        toupper(current_seq)
      )
    )
  ) {
    
    ref <- phyloseq::refseq(
      ps_1DE.src,
      errorIfNULL = FALSE
    )
    
    if (is.null(ref)) {
      
      stop("No nucleotide sequences available for audit.")
      
    }
    
    current_seq <- as.character(
      ref[colnames(otu)]
    )
    
  }
  
  stopifnot(
    length(current_seq) == length(keys),
    !anyNA(current_seq)
  )
  
  current_seq <- setNames(
    toupper(current_seq),
    keys
  )
  
  verify_source <- function(path, rgi, source) {
    
    fa <- Biostrings::readDNAStringSet(path)
    
    nm <- sub(
      "[[:space:]].*$",
      "",
      names(fa)
    )
    
    stopifnot(
      !anyDuplicated(nm)
    )
    
    seqs <- setNames(
      toupper(as.character(fa)),
      nm
    )
    
    matched <- intersect(
      unique(rgi$Contig),
      colnames(counts)
    )
    
    stopifnot(
      all(matched %in% names(seqs))
    )
    
    out <- data.frame(
      Source = source,
      Contig = matched,
      
      Sequence_Match = unname(
        seqs[matched] == current_seq[matched]
      )
    )
    
    if (
      anyNA(out$Sequence_Match) ||
      !all(out$Sequence_Match)
    ) {
      
      print(
        out[
          is.na(out$Sequence_Match) |
            !out$Sequence_Match,
          ,
          drop = FALSE
        ]
      )
      
      stop(
        paste(
          "Historical mapping fails sequence audit.",
          "Correct the mapping before analysis."
        )
      )
      
    }
    
    out
    
  }
  
  Sequence_Audit_1DE.src <- bind_rows(
    
    verify_source(
      control_fasta_path,
      rgi_control_1DE.src,
      "Control"
    ),
    
    verify_source(
      diseased_fasta_path,
      rgi_diseased_1DE.src,
      "Diseased"
    )
    
  )
  
  message(
    "Original sequence identities verified for all used RGI contigs."
  )
  
} else {
  
  warning(
    "Historical ASV-to-RGI mapping is NOT independently sequence-verified.",
    call. = FALSE
  )
  
}


# =====================================================================
# 19. COMBINE ORIGINAL RGI ANNOTATIONS
# =====================================================================

raw <- bind_rows(
  rgi_control_1DE.src,
  rgi_diseased_1DE.src
)


# =====================================================================
# 20. EXTRACT UNIQUE ASV-ANNOTATION ASSOCIATIONS
#
# Split multiple annotations.
# Remove missing annotations.
# Restrict to ESKAPE-associated ASVs.
# Remove duplicate ASV-annotation associations.
# =====================================================================

get_links <- function(column) {
  
  data.frame(
    Contig = raw$Contig,
    Label = as.character(raw[[column]]),
    stringsAsFactors = FALSE
  ) %>%
    
    tidyr::separate_rows(
      Label,
      sep = "\\s*[;|]\\s*"
    ) %>%
    
    mutate(
      Label = trimws(Label)
    ) %>%
    
    filter(
      Contig %in% colnames(counts),
      !is.na(Label),
      
      !tolower(Label) %in%
        c("", "na", "n/a", "none", "nan")
    ) %>%
    
    distinct(
      Contig,
      Label
    )
  
}


# =====================================================================
# 21. FUNCTION TO CONSTRUCT BINARY ANNOTATION MATRIX
#
# 1 = RGI annotation recorded.
# 0 = RGI annotation not recorded.
#
# Duplicate annotations cannot inflate weighted scores.
# =====================================================================

make_binary <- function(d, labels) {
  
  stopifnot(
    all(d$Contig %in% colnames(counts)),
    all(d$Label %in% labels)
  )
  
  m <- matrix(
    0,
    nrow = ncol(counts),
    ncol = length(labels),
    
    dimnames = list(
      colnames(counts),
      labels
    )
  )
  
  if (nrow(d) > 0) {
    
    m[
      cbind(
        match(
          d$Contig,
          rownames(m)
        ),
        
        match(
          d$Label,
          colnames(m)
        )
      )
    ] <- 1
    
  }
  
  m
  
}


# =====================================================================
# =====================================================================
#
# FIGURE 1D
# COMMUNITY-LEVEL WEIGHTED PREDICTED AMR SCORE
#
# =====================================================================
# =====================================================================


# =====================================================================
# 22. EXTRACT UNIQUE ASV-DRUG-CLASS ASSOCIATIONS
# =====================================================================

class_links <- get_links(
  "Drug Class"
)

stopifnot(
  setequal(
    unique(class_links$Label),
    drug_classes_1D
  )
)

class_binary <- make_binary(
  class_links,
  drug_classes_1D
)


# =====================================================================
# 23. CONSTRUCT PARTICIPANT x DRUG-CLASS MATRIX
#
# Participant x ESKAPE ASV count matrix
#
# MULTIPLIED BY
#
# ESKAPE ASV x Drug Class binary matrix
#
# DIVIDED BY
#
# Total ESKAPE reads per participant
# =====================================================================

AMR_class_matrix_1D.src <- sweep(
  counts %*% class_binary,
  MARGIN = 1,
  STATS = den,
  FUN = "/"
)

stopifnot(
  
  identical(
    dim(AMR_class_matrix_1D.src),
    c(83L, 34L)
  ),
  
  all(AMR_class_matrix_1D.src >= 0),
  
  all(
    AMR_class_matrix_1D.src <= 1 + 1e-10
  )
  
)


# =====================================================================
# 24. CALCULATE CUMULATIVE WEIGHTED AMR SCORE
#
# SUM across all 34 CARD drug classes.
#
# No mean calculation across drug classes.
# No additional normalization.
# =====================================================================

community_amr_score <- data.frame(
  
  Sample = meta$Sample,
  
  Group = meta$Group,
  
  Weighted_AMR_Score = unname(
    rowSums(
      AMR_class_matrix_1D.src
    )
  )
  
)

stopifnot(
  nrow(community_amr_score) == 83,
  
  all(
    community_amr_score$Weighted_AMR_Score[
      totals == 0
    ] == 0
  )
)

AMR_sample_scores_1D.src <- community_amr_score


# =====================================================================
# 25. FIGURE 1D DESCRIPTIVE STATISTICS
# =====================================================================

amr_summary <- community_amr_score %>%
  
  group_by(Group) %>%
  
  summarise(
    N = n(),
    
    Mean = mean(
      Weighted_AMR_Score
    ),
    
    SD = sd(
      Weighted_AMR_Score
    ),
    
    Median = median(
      Weighted_AMR_Score
    ),
    
    IQR = IQR(
      Weighted_AMR_Score
    ),
    
    Minimum = min(
      Weighted_AMR_Score
    ),
    
    Maximum = max(
      Weighted_AMR_Score
    ),
    
    .groups = "drop"
  )


# =====================================================================
# 26. WILCOXON RANK-SUM TEST
#
# All 83 participants retained.
# =====================================================================

control_scores <- community_amr_score$Weighted_AMR_Score[
  meta$Group == "Control"
]

diseased_scores <- community_amr_score$Weighted_AMR_Score[
  meta$Group == "Diseased"
]

wilcox_result <- wilcox.test(
  
  control_scores,
  
  diseased_scores,
  
  exact = FALSE,
  
  correct = TRUE,
  
  alternative = "two.sided"
  
)

wilcox_p <- wilcox_result$p.value


# =====================================================================
# 27. CALCULATE CLIFF'S DELTA
#
# Direction: Control minus Diseased.
# =====================================================================

cliff_delta <- mean(
  sign(
    outer(
      control_scores,
      diseased_scores,
      "-"
    )
  )
)

Figure_1D_Statistics.src <- data.frame(
  
  W = unname(
    wilcox_result$statistic
  ),
  
  P_value = wilcox_p,
  
  Cliff_delta_Control_minus_Diseased = cliff_delta
  
)

print(amr_summary)

print(Figure_1D_Statistics.src)


# =====================================================================
# 28. OPTIONAL PARTICIPANT-LEVEL CONCORDANCE CHECK
#
# Compare with archived reference table.
# No substitution of historical scores.
# =====================================================================

if (!is.null(reference_1D_path)) {
  
  ref <- read.csv(
    reference_1D_path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  stopifnot(
    
    all(
      c(
        "Sample",
        "Group",
        "Weighted_AMR_Score"
      ) %in% names(ref)
    ),
    
    !anyDuplicated(ref$Sample),
    
    setequal(
      ref$Sample,
      meta$Sample
    )
    
  )
  
  ref <- ref[
    match(meta$Sample, ref$Sample),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    all(
      as.character(ref$Group) ==
        as.character(meta$Group)
    )
  )
  
  Figure_1D_Concordance.src <- data.frame(
    
    Sample = meta$Sample,
    
    Group = meta$Group,
    
    Reference = ref$Weighted_AMR_Score,
    
    Calculated =
      community_amr_score$Weighted_AMR_Score,
    
    Difference =
      community_amr_score$Weighted_AMR_Score -
      ref$Weighted_AMR_Score
    
  )
  
  print(
    max(
      abs(
        Figure_1D_Concordance.src$Difference
      )
    )
  )
  
  stopifnot(
    
    max(
      abs(
        Figure_1D_Concordance.src$Difference
      )
    ) < 1e-10
    
  )
  
}


# =====================================================================
# 29. PREPARE FIGURE 1D STATISTICAL ANNOTATIONS
#
# CURRENT REFERENCE FIGURE:
#
# p = 0.000107
# Cliff's delta = 0.495
#
# Values are independently calculated, not hard-coded
# into the plotting annotation.
# =====================================================================

stopifnot(
  max(
    community_amr_score$Weighted_AMR_Score
  ) <= 9.5
)

label_1D <- sprintf(
  
  "p = %.6f\nCliff's \u03b4 = %.3f",
  
  wilcox_p,
  
  cliff_delta
  
)

Reference_Check_1D.src <- data.frame(
  
  Calculated_p = wilcox_p,
  
  TIFF_p = 0.000107,
  
  Calculated_delta = cliff_delta,
  
  TIFF_delta = 0.495,
  
  P_label_Matches =
    sprintf("%.6f", wilcox_p) == "0.000107",
  
  Delta_label_Matches =
    sprintf("%.3f", cliff_delta) == "0.495"
  
)

print(Reference_Check_1D.src)

if (
  !all(
    Reference_Check_1D.src$P_label_Matches,
    Reference_Check_1D.src$Delta_label_Matches
  )
) {
  
  warning(
    paste(
      "Current reference TIFF labels differ",
      "from recalculated statistics;",
      "calculated labels are plotted."
    ),
    call. = FALSE
  )
  
}


# =====================================================================
# 30. DEFINE ORIGINAL FIGURE 1D COLOURS
# =====================================================================

Group_Colours_1D.src <- c(
  Control = "#619CFF",
  Diseased = "#F8766D"
)

AMR_data_1D.src <- community_amr_score

master_1D <- community_amr_score


# =====================================================================
# 31. GENERATE FIGURE 1D
#
# Original figure dimensions:
# 2550 x 2390 pixels at 300 dpi.
#
# Original boxplot width = 0.5
# Original jitter width = 0.10
# Original jitter seed = 123
# Original point size = 2.4
# Original Y-axis breaks = 0, 2, 4, 6, 8, 10, 12
# =====================================================================

Figure_1D_Base.src <- ggplot(
  
  AMR_data_1D.src,
  
  aes(
    Group,
    Weighted_AMR_Score,
    fill = Group
  )
  
) +
  
  geom_boxplot(
    
    width = 0.5,
    
    outlier.shape = NA,
    
    alpha = 0.65,
    
    colour = "black",
    
    linewidth = 0.7
    
  ) +
  
  geom_point(
    
    aes(
      colour = Group
    ),
    
    position = position_jitter(
      width = 0.10,
      height = 0,
      seed = 123
    ),
    
    size = 2.4,
    
    alpha = 0.75
    
  ) +
  
  # Horizontal significance bracket
  
  annotate(
    "segment",
    
    x = 1,
    
    xend = 2,
    
    y = 9.7,
    
    yend = 9.7,
    
    linewidth = 0.6
  ) +
  
  # Left bracket arm
  
  annotate(
    "segment",
    
    x = 1,
    
    xend = 1,
    
    y = 9.5,
    
    yend = 9.7,
    
    linewidth = 0.6
  ) +
  
  # Right bracket arm
  
  annotate(
    "segment",
    
    x = 2,
    
    xend = 2,
    
    y = 9.5,
    
    yend = 9.7,
    
    linewidth = 0.6
  ) +
  
  scale_fill_manual(
    values = Group_Colours_1D.src
  ) +
  
  scale_colour_manual(
    values = Group_Colours_1D.src
  ) +
  
  scale_x_discrete(
    limits = group_levels
  ) +
  
  scale_y_continuous(
    
    breaks = seq(
      0,
      12,
      2
    ),
    
    expand = expansion(
      mult = 0
    )
    
  ) +
  
  coord_cartesian(
    ylim = c(-0.25, 12.05)
  ) +
  
  labs(
    
    x = NULL,
    
    y = "Weighted predicted AMR score"
    
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    
    axis.title.y = element_text(
      face = "bold",
      size = 14,
      colour = "black"
    ),
    
    axis.text.x = element_text(
      face = "bold",
      size = 13,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 12,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.7
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.6
    ),
    
    legend.position = "none",
    
    plot.margin = margin(
      10,
      15,
      10,
      10
    )
    
  )


# =====================================================================
# 32. ADD INDEPENDENTLY CALCULATED STATISTICAL ANNOTATIONS
# =====================================================================

Figure_1D.src <- Figure_1D_Base.src +
  
  annotate(
    
    "text",
    
    x = 1.5,
    
    y = 10.35,
    
    label = label_1D,
    
    size = 4.5,
    
    fontface = "bold",
    
    lineheight = 1.1
    
  )

amr_boxplot <- Figure_1D.src


# =====================================================================
# 33. VERIFY FIGURE 1D PARTICIPANT RETENTION
# =====================================================================

stopifnot(
  
  nrow(
    ggplot_build(
      Figure_1D.src
    )$data[[2]]
  ) == 83L
  
)


# =====================================================================
# 34. EXTRACT FINAL JITTER POSITIONS
# =====================================================================

Figure_1D_Jitter_Positions.src <- data.frame(
  
  Sample = AMR_data_1D.src$Sample,
  
  Group = AMR_data_1D.src$Group,
  
  ggplot_build(
    Figure_1D.src
  )$data[[2]][
    ,
    c("x", "y")
  ]
  
)

print(Figure_1D.src)


# =====================================================================
# =====================================================================
#
# FIGURE 1E
# ANTIBIOTIC-ASSOCIATED PREDICTED RESISTANCE PROFILES
# OF THE SEVEN SELECTED BACTERIAL TAXA
#
# =====================================================================
# =====================================================================


# =====================================================================
# 35. DEFINE ANTIBIOTIC NAME ALIASES
#
# Match explicit antibiotic annotations only.
#
# Do not infer individual antibiotics from drug-class
# annotations.
# =====================================================================

alias <- c(
  
  setNames(
    panel,
    tolower(panel)
  ),
  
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


# =====================================================================
# 36. EXTRACT UNIQUE ASV-ANTIBIOTIC ASSOCIATIONS
# =====================================================================

links <- get_links(
  "Antibiotic"
)

links$Panel_Antibiotic <- unname(
  
  alias[
    tolower(links$Label)
  ]
  
)

panel_links <- links %>%
  
  filter(
    !is.na(Panel_Antibiotic)
  ) %>%
  
  transmute(
    Contig,
    Label = Panel_Antibiotic
  ) %>%
  
  distinct()


# =====================================================================
# 37. CONSTRUCT ASV x 34 ANTIBIOTIC BINARY MATRIX
#
# All 34 antibiotics retained.
# Unannotated antibiotics remain zero columns.
# =====================================================================

binary <- make_binary(
  panel_links,
  panel
)


# =====================================================================
# 38. CALCULATE PARTICIPANT x ANTIBIOTIC WEIGHTED SCORES
#
# EXACT SAME ESKAPE denominator as Figure 1D.
# =====================================================================

AMR_antibiotic_matrix_1E.src <- sweep(
  
  counts %*% binary,
  
  MARGIN = 1,
  
  STATS = den,
  
  FUN = "/"
  
)

stopifnot(
  
  identical(
    dim(AMR_antibiotic_matrix_1E.src),
    c(83L, 34L)
  ),
  
  all(
    AMR_antibiotic_matrix_1E.src >= 0
  ),
  
  all(
    AMR_antibiotic_matrix_1E.src <= 1 + 1e-10
  )
  
)


# =====================================================================
# 39. CALCULATE PARTICIPANT x GENUS x ANTIBIOTIC SCORES
#
# Numerator:
# Abundance of antibiotic-annotated ASVs belonging to
# the relevant genus.
#
# Denominator:
# Total ESKAPE reads across ALL SEVEN ESKAPE genera.
#
# All 83 participants retained.
# =====================================================================

sample_genus_drug_score_1E.src <- bind_rows(
  
  lapply(
    
    eskape_genera,
    
    function(g) {
      
      j <- gen == g
      
      v <- sweep(
        
        counts[
          ,
          j,
          drop = FALSE
        ] %*%
          
          binary[
            j,
            ,
            drop = FALSE
          ],
        
        MARGIN = 1,
        
        STATS = den,
        
        FUN = "/"
        
      )
      
      data.frame(
        
        Sample = rep(
          meta$Sample,
          times = length(panel)
        ),
        
        Group = rep(
          meta$Group,
          times = length(panel)
        ),
        
        Genus = g,
        
        Antibiotic = rep(
          panel,
          each = nrow(meta)
        ),
        
        Weighted_Predicted_Score =
          as.vector(v),
        
        Total_ESKAPE_Reads = rep(
          unname(totals),
          times = length(panel)
        )
        
      )
      
    }
    
  )
  
)


# =====================================================================
# 40. VALIDATE PARTICIPANT-GENUS-ANTIBIOTIC SCORES
# =====================================================================

stopifnot(
  
  nrow(
    sample_genus_drug_score_1E.src
  ) == 83 * 7 * 34,
  
  !anyDuplicated(
    
    sample_genus_drug_score_1E.src[
      c(
        "Sample",
        "Genus",
        "Antibiotic"
      )
    ]
    
  ),
  
  all(
    is.finite(
      sample_genus_drug_score_1E.src$
        Weighted_Predicted_Score
    )
  ),
  
  all(
    sample_genus_drug_score_1E.src$
      Weighted_Predicted_Score >= 0
  ),
  
  all(
    
    sample_genus_drug_score_1E.src$
      Weighted_Predicted_Score[
        
        sample_genus_drug_score_1E.src$
          Total_ESKAPE_Reads == 0
        
      ] == 0
    
  )
  
)


# =====================================================================
# 41. CALCULATE GROUP-LEVEL BUBBLE MEANS
#
# Control denominator = 44 participants.
# Diseased denominator = 39 participants.
#
# ALL zero scores included in mean calculations.
#
# SD, Median and IQR calculated before replacing
# participant scores with group means.
# =====================================================================

bubble_data_1E.src <-
  
  sample_genus_drug_score_1E.src %>%
  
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


# =====================================================================
# 42. VERIFY ALL GROUP-GENUS-ANTIBIOTIC COMBINATIONS
# =====================================================================

stopifnot(
  
  nrow(bubble_data_1E.src) == 476,
  
  all(
    
    bubble_data_1E.src$N ==
      
      c(
        Control = 44,
        Diseased = 39
      )[
        as.character(
          bubble_data_1E.src$Group
        )
      ]
    
  ),
  
  all(
    
    bubble_data_1E.src$Positive_N +
      
      bubble_data_1E.src$Zero_N ==
      
      bubble_data_1E.src$N
    
  )
  
)


# =====================================================================
# 43. PREPARE BUBBLE PLOT FACTOR LEVELS
#
# RAW weighted scores are used for size and colour.
#
# Normalized_Score is retained only for documentation.
# =====================================================================

mx <- max(
  bubble_data_1E.src$Weighted_Predicted_Score
)

stopifnot(
  mx > 0,
  mx <= 0.125
)

bubble_data_1E.src <- bubble_data_1E.src %>%
  
  mutate(
    
    Normalized_Score =
      Weighted_Predicted_Score / mx,
    
    Genus = factor(
      Genus,
      levels = rev(eskape_genera)
    ),
    
    Antibiotic = factor(
      Antibiotic,
      levels = antibiotic_order_1E
    )
    
  )


# =====================================================================
# 44. RETAIN POSITIVE BUBBLES FOR DISPLAY ONLY
#
# Zero-score combinations remain in numerical calculations.
#
# All seven genera and all 34 antibiotics remain on axes.
# =====================================================================

positive <- filter(
  bubble_data_1E.src,
  Weighted_Predicted_Score > 0
)


# =====================================================================
# 45. VERIFY PARTICIPANT-LEVEL ANTIBIOTIC SCORES
# =====================================================================

restricted <- sample_genus_drug_score_1E.src %>%
  
  group_by(
    Sample,
    Group
  ) %>%
  
  summarise(
    
    Restricted_Panel_Sum = sum(
      Weighted_Predicted_Score
    ),
    
    .groups = "drop"
    
  )

stopifnot(
  
  nrow(restricted) == 83,
  
  max(
    
    abs(
      
      restricted$Restricted_Panel_Sum -
        
        rowSums(
          AMR_antibiotic_matrix_1E.src
        )[
          restricted$Sample
        ]
      
    )
    
  ) < 1e-10
  
)

concordance_1E <- left_join(
  
  community_amr_score,
  
  restricted,
  
  by = c(
    "Sample",
    "Group"
  )
  
)


# =====================================================================
# 46. VERIFY GROUP-LEVEL CONCORDANCE
#
# Sum of Figure 1E bubble means must equal the restricted
# antibiotic panel group mean.
#
# Figure 1D drug-class totals need not equal Figure 1E
# individual-antibiotic totals.
# =====================================================================

group_concordance_1E <- concordance_1E %>%
  
  group_by(Group) %>%
  
  summarise(
    
    Figure_1D_Mean = mean(
      Weighted_AMR_Score
    ),
    
    Restricted_Panel_Mean = mean(
      Restricted_Panel_Sum
    ),
    
    .groups = "drop"
    
  ) %>%
  
  left_join(
    
    bubble_data_1E.src %>%
      
      group_by(Group) %>%
      
      summarise(
        
        Sum_of_Bubble_Means = sum(
          Weighted_Predicted_Score
        ),
        
        .groups = "drop"
        
      ),
    
    by = "Group"
    
  )

stopifnot(
  
  max(
    
    abs(
      
      group_concordance_1E$Restricted_Panel_Mean -
        
        group_concordance_1E$Sum_of_Bubble_Means
      
    )
    
  ) < 1e-10
  
)

print(group_concordance_1E)


# =====================================================================
# 47. OPTIONAL CONCORDANCE WITH ORIGINAL FIGURE 1E TABLE
#
# No substitution of archived values.
# =====================================================================

if (!is.null(reference_1E_path)) {
  
  ref <- read.csv(
    reference_1E_path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  k <- c(
    "Group",
    "Genus",
    "Antibiotic"
  )
  
  stopifnot(
    
    all(
      c(
        k,
        "Weighted_Predicted_Score"
      ) %in% names(ref)
    ),
    
    nrow(ref) == 476,
    
    !anyDuplicated(ref[k])
    
  )
  
  current <- bubble_data_1E.src %>%
    
    transmute(
      
      Group = as.character(Group),
      
      Genus = as.character(Genus),
      
      Antibiotic = as.character(Antibiotic),
      
      Calculated = Weighted_Predicted_Score
      
    )
  
  Figure_1E_Concordance.src <- full_join(
    
    current,
    
    ref %>%
      
      transmute(
        
        Group,
        
        Genus,
        
        Antibiotic,
        
        Reference = Weighted_Predicted_Score
        
      ),
    
    by = k
    
  ) %>%
    
    mutate(
      Difference = Calculated - Reference
    )
  
  stopifnot(
    
    nrow(Figure_1E_Concordance.src) == 476,
    
    all(
      is.finite(
        Figure_1E_Concordance.src$Difference
      )
    ),
    
    max(
      abs(
        Figure_1E_Concordance.src$Difference
      )
    ) < 1e-10
    
  )
  
  print(
    
    max(
      abs(
        Figure_1E_Concordance.src$Difference
      )
    )
    
  )
  
}


# =====================================================================
# 48. GENERATE PARTICIPANT RETENTION TABLE
# =====================================================================

Participant_Retention_1DE.src <- data.frame(
  
  Group = meta$Group,
  
  Total_ESKAPE_Reads = unname(totals),
  
  Full_Class_Score =
    community_amr_score$Weighted_AMR_Score,
  
  Restricted_Score = unname(
    rowSums(
      AMR_antibiotic_matrix_1E.src
    )
  )
  
) %>%
  
  group_by(Group) %>%
  
  summarise(
    
    N = n(),
    
    Zero_ESKAPE = sum(
      Total_ESKAPE_Reads == 0
    ),
    
    Zero_Class_AMR = sum(
      Full_Class_Score == 0
    ),
    
    Zero_Panel_AMR = sum(
      Restricted_Score == 0
    ),
    
    .groups = "drop"
    
  )

print(Participant_Retention_1DE.src)


# =====================================================================
# 49. GENERATE ANTIBIOTIC ANNOTATION AUDIT
# =====================================================================

Antibiotic_Annotation_Audit_1E.src <- data.frame(
  
  Antibiotic = panel,
  
  Annotated_ASVs = unname(
    colSums(binary)
  ),
  
  Positive_Participants = unname(
    colSums(
      AMR_antibiotic_matrix_1E.src > 0
    )
  )
  
)

print(Antibiotic_Annotation_Audit_1E.src)

cat(
  "Positive bubbles:",
  nrow(positive),
  "of 476; maximum:",
  mx,
  "\n"
)


# =====================================================================
# 50. VERIFY FIGURE 1E NUMERICAL SUMMARY
# =====================================================================

Reference_Check_1E.src <- data.frame(
  
  Positive_Bubbles = nrow(positive),
  
  Reference_Bubbles = 267L,
  
  Maximum = mx,
  
  Reference_Maximum = 0.08751366863874994,
  
  Matches =
    
    nrow(positive) == 267L &&
    
    abs(
      mx - 0.08751366863874994
    ) < 1e-10
  
)

print(Reference_Check_1E.src)

if (!Reference_Check_1E.src$Matches) {
  
  warning(
    "Figure 1E summary differs from the archived reference.",
    call. = FALSE
  )
  
}


# =====================================================================
# 51. GENERATE FIGURE 1E
#
# Original dimensions:
# 3293 x 2243 pixels at 300 dpi.
#
# Original bubble size = 7
# Shape = 21
# Stroke = 0.2
# Alpha = 0.94
#
# Viridis-D palette
#
# Fixed colour and size scales = 0 to 0.125
#
# Control above Diseased.
#
# Original antibiotic and genus order retained.
# =====================================================================

Figure_1E.src <- ggplot(
  
  bubble_data_1E.src,
  
  aes(
    Antibiotic,
    Genus
  )
  
) +
  
  geom_blank() +
  
  geom_point(
    
    data = positive,
    
    aes(
      
      size = Weighted_Predicted_Score,
      
      fill = Weighted_Predicted_Score
      
    ),
    
    shape = 21,
    
    colour = "grey35",
    
    stroke = 0.2,
    
    alpha = 0.94
    
  ) +
  
  facet_grid(
    
    Group ~ .,
    
    drop = FALSE
    
  ) +
  
  scale_x_discrete(
    drop = FALSE
  ) +
  
  scale_y_discrete(
    drop = FALSE
  ) +
  
  scale_fill_viridis_c(
    
    name = "Predicted\nResistance",
    
    option = "D",
    
    direction = 1,
    
    limits = c(
      0,
      0.125
    ),
    
    breaks = seq(
      0,
      0.125,
      0.025
    ),
    
    labels = function(x) {
      sprintf("%.3f", x)
    }
    
  ) +
  
  scale_size_area(
    
    name = "Predicted\nResistance",
    
    max_size = 7,
    
    limits = c(
      0,
      0.125
    ),
    
    breaks = seq(
      0,
      0.125,
      0.025
    ),
    
    labels = function(x) {
      sprintf("%.3f", x)
    }
    
  ) +
  
  guides(
    
    fill = guide_colourbar(
      
      order = 1,
      
      barheight = grid::unit(
        3.2,
        "cm"
      ),
      
      barwidth = grid::unit(
        0.35,
        "cm"
      )
      
    ),
    
    size = guide_legend(
      
      order = 2,
      
      override.aes = list(
        
        fill = "white",
        
        colour = "grey55",
        
        alpha = 1
        
      )
      
    )
    
  ) +
  
  labs(
    
    title = paste(
      "Antibiotic-associated predicted resistance",
      "profiles of the seven selected bacterial taxa"
    ),
    
    x = "Antibiotic",
    
    y = "Selected bacterial taxa"
    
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
      
      angle = 90,
      
      hjust = 1,
      
      vjust = 0.5,
      
      colour = "black",
      
      size = 8
      
    ),
    
    axis.text.y = element_text(
      
      face = "italic",
      
      colour = "black",
      
      size = 10
      
    ),
    
    strip.background = element_rect(
      
      fill = "grey85",
      
      colour = "grey35"
      
    ),
    
    strip.text.y = element_text(
      
      face = "bold",
      
      size = 12
      
    ),
    
    panel.grid.major = element_line(
      
      colour = "grey88",
      
      linewidth = 0.3
      
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      
      colour = "grey35",
      
      fill = NA
      
    ),
    
    legend.position = "right",
    
    panel.spacing = grid::unit(
      2,
      "mm"
    )
    
  )

bubble_plot <- Figure_1E.src

bubble_data <- bubble_data_1E.src

print(Figure_1E.src)


# =====================================================================
# 52. VERIFY FINAL FIGURE 1E BUBBLE COUNT
# =====================================================================

stopifnot(
  
  nrow(
    ggplot_build(
      Figure_1E.src
    )$data[[2]]
  ) == nrow(positive)
  
)


# =====================================================================
# 53. OPTIONAL TABLE EXPORTS
#
# Uncomment only if required.
# =====================================================================

# write.csv(
#     community_amr_score,
#     "Figure_1D_Weighted_Predicted_AMR_Scores_Revised.csv",
#     row.names = FALSE
# )

# write.csv(
#     AMR_class_matrix_1D.src,
#     "Figure_1D_83x34_Drug_Class_Matrix.csv"
# )

# write.csv(
#     Figure_1D_Statistics.src,
#     "Figure_1D_Statistics.csv",
#     row.names = FALSE
# )

# write.csv(
#     bubble_data_1E.src,
#     "Figure_1E_Bubble_Plot_Data_Final.csv",
#     row.names = FALSE
# )

# write.csv(
#     sample_genus_drug_score_1E.src,
#     "Figure_1E_Participant_Genus_Antibiotic_Scores.csv",
#     row.names = FALSE
# )

# write.csv(
#     AMR_antibiotic_matrix_1E.src,
#     "Figure_1E_83x34_Antibiotic_Matrix.csv"
# )

# write.csv(
#     group_concordance_1E,
#     "Figure_1E_Group_Concordance.csv",
#     row.names = FALSE
# )

# write.csv(
#     Antibiotic_Panel_1E.src,
#     "Figure_1E_Antibiotic_Panel_and_Classes.csv",
#     row.names = FALSE
# )

# write.csv(
#     CARD_Drug_Classes_1D.src,
#     "Figure_1D_CARD_Drug_Classes.csv",
#     row.names = FALSE
# )


# =====================================================================
# 54. OPTIONAL PUBLICATION-QUALITY TIFF EXPORT
#
# Original reference TIFF dimensions.
# Uncomment only when required.
# =====================================================================

# ggsave(
#     "Figure_1D_Recovered.tiff",
#     Figure_1D.src,
#     width = 2550 / 300,
#     height = 2390 / 300,
#     units = "in",
#     dpi = 300,
#     compression = "lzw",
#     bg = "white"
# )

# ggsave(
#     "Figure_1E_Recovered.tiff",
#     Figure_1E.src,
#     width = 3293 / 300,
#     height = 2243 / 300,
#     units = "in",
#     dpi = 300,
#     compression = "lzw",
#     bg = "white"
# )


# =====================================================================
# 55. RECORD SOFTWARE VERSIONS
# =====================================================================

print(sessionInfo())


# =====================================================================
# END OF SCRIPT
# =====================================================================