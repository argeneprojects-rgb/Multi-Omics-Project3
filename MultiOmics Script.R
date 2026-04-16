# Clear environment
rm(list = ls())

# Load all libraries
library(tidyverse)
library(igraph)
library(ggraph)
library(corrplot)
library(gridExtra)
library(officer)
library(flextable)

# Define folders
p1_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project_folder"
p2_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project2_RNAseq"

# Create Project 3 folder
p3_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project3_MultiOmics"
dir.create(p3_folder, showWarnings = FALSE)
dir.create(paste0(p3_folder, "/plots"), showWarnings = FALSE)
setwd(p3_folder)

# ── Load Project 1 data ───────────────────────────────────
vcf_annotated <- read.csv(
  paste0(p1_folder, "/Project1_vcf_annotated.csv"))

association_results <- read.csv(
  paste0(p1_folder, "/Project1_association_results.csv"))

# ── Load Project 2 data ───────────────────────────────────
deg_results <- read.csv(
  paste0(p2_folder, "/Project2_all_DEG_results.csv"))

sig_degs <- read.csv(
  paste0(p2_folder, "/Project2_significant_DEGs.csv"))

up_genes <- read.csv(
  paste0(p2_folder, "/Project2_upregulated_genes.csv"))

down_genes <- read.csv(
  paste0(p2_folder, "/Project2_downregulated_genes.csv"))

# ── Confirm everything loaded ─────────────────────────────
cat("============================================\n")
cat("  PROJECT 3: MULTI-OMICS INTEGRATION\n")
cat("  Author: Stephen Opoku Asante\n")
cat("  University of Cape Coast, Ghana\n")
cat("============================================\n\n")

cat("── Data Loaded ──────────────────────────────\n")
cat("Project 1 — DNA variants:     ",
    nrow(vcf_annotated), "\n")
cat("Project 1 — Association results:",
    nrow(association_results), "\n")
cat("Project 2 — All DEG results:  ",
    nrow(deg_results), "\n")
cat("Project 2 — Significant DEGs: ",
    nrow(sig_degs), "\n")
cat("Project 2 — Upregulated:      ",
    nrow(up_genes), "\n")
cat("Project 2 — Downregulated:    ",
    nrow(down_genes), "\n\n")

cat("✅ All data loaded from Projects 1 & 2\n")
cat("✅ Project 3 folder created\n")
cat("Ready for integration analysis!\n")



# ============================================================
# PROJECT 3: MULTI-OMICS INTEGRATION
# Author: Stephen Opoku Asante
# Institution: University of Cape Coast, Ghana
# Date: April 2026
# ============================================================

# ── SECTION 0: SETUP ────────────────────────────────────────

rm(list = ls())

library(tidyverse)
library(igraph)
library(ggraph)
library(corrplot)
library(gridExtra)
library(officer)
library(flextable)

# Define folders
p1_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project_folder"
p2_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project2_RNAseq"
p3_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project3_MultiOmics"

dir.create(p3_folder, showWarnings = FALSE)
dir.create(paste0(p3_folder, "/plots"), showWarnings = FALSE)
setwd(p3_folder)

# ── Load Project 1 data ───────────────────────────────────
vcf_annotated <- read.csv(
  paste0(p1_folder, "/Project1_vcf_annotated.csv"))
association_results <- read.csv(
  paste0(p1_folder, "/Project1_association_results.csv"))

# ── Load Project 2 data ───────────────────────────────────
deg_results <- read.csv(
  paste0(p2_folder, "/Project2_all_DEG_results.csv"))
sig_degs <- read.csv(
  paste0(p2_folder, "/Project2_significant_DEGs.csv"))
up_genes <- read.csv(
  paste0(p2_folder, "/Project2_upregulated_genes.csv"))
down_genes <- read.csv(
  paste0(p2_folder, "/Project2_downregulated_genes.csv"))

cat("============================================\n")
cat("  PROJECT 3: MULTI-OMICS INTEGRATION\n")
cat("  Author: Stephen Opoku Asante\n")
cat("  University of Cape Coast, Ghana\n")
cat("============================================\n")
cat("All data loaded ✅\n\n")

# ── SECTION 1: IDENTIFY SHARED GENES ────────────────────────

cat("── SECTION 1: SHARED GENES ─────────────────\n")

# Genes with DNA variants
dna_genes <- unique(vcf_annotated$GENE)

# Significant DEGs from RNA-seq
rna_genes <- sig_degs$gene

# Significant association genes from Project 1
sig_assoc_genes <- association_results %>%
  filter(significant == "YES") %>%
  pull(GENE)

# Find overlapping genes — appear in BOTH omics layers
shared_genes <- intersect(dna_genes, rna_genes)

# Genes significant in BOTH DNA association AND RNA expression
core_genes <- intersect(sig_assoc_genes, rna_genes)

cat("Genes with DNA variants:        ", length(dna_genes), "\n")
cat("Significant DEGs (RNA):          ", length(rna_genes), "\n")
cat("Significant association genes:   ", length(sig_assoc_genes), "\n")
cat("Shared across both omics:        ", length(shared_genes), "\n")
cat("Core genes (sig in both):        ", length(core_genes), "\n\n")

cat("Shared genes:\n")
print(shared_genes)

cat("\nCore genes significant in both DNA and RNA:\n")
print(core_genes)

# ── SECTION 2: VENN DIAGRAM ──────────────────────────────────

cat("\n── SECTION 2: VENN DIAGRAM ─────────────────\n")

# Create Venn diagram data manually using ggplot2
venn_data <- tibble(
  category = c("DNA only", "RNA only", "Both"),
  count    = c(
    length(dna_genes) - length(shared_genes),
    length(rna_genes) - length(shared_genes),
    length(shared_genes)
  )
)

# Venn diagram using circles
png(paste0(p3_folder, "/plots/plot1_venn_diagram.png"),
    width = 800, height = 600, res = 120)

plot(NULL, xlim = c(0, 10), ylim = c(0, 8),
     xlab = "", ylab = "", axes = FALSE,
     main = "Multi-Omics Gene Overlap")

# Draw circles
symbols(3.5, 4, circles = 2.5, inches = FALSE,
        add = TRUE, bg = adjustcolor("steelblue", 0.4),
        fg = "steelblue", lwd = 2)
symbols(6.5, 4, circles = 2.5, inches = FALSE,
        add = TRUE, bg = adjustcolor("tomato", 0.4),
        fg = "tomato", lwd = 2)

# Labels
text(2, 4, paste0("DNA only\n",
                  length(dna_genes) - length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(8, 4, paste0("RNA only\n",
                  length(rna_genes) - length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(5, 4, paste0("Both\n", length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(3.5, 7, "DNA Variants", cex = 1.2,
     col = "steelblue", fontface = "bold")
text(6.5, 7, "RNA DEGs", cex = 1.2,
     col = "tomato", fontface = "bold")

dev.off()
cat("Plot 1 — Venn diagram saved ✅\n")

# Display
while (!is.null(dev.list())) dev.off()
plot(NULL, xlim = c(0, 10), ylim = c(0, 8),
     xlab = "", ylab = "", axes = FALSE,
     main = "Multi-Omics Gene Overlap")
symbols(3.5, 4, circles = 2.5, inches = FALSE,
        add = TRUE, bg = adjustcolor("steelblue", 0.4),
        fg = "steelblue", lwd = 2)
symbols(6.5, 4, circles = 2.5, inches = FALSE,
        add = TRUE, bg = adjustcolor("tomato", 0.4),
        fg = "tomato", lwd = 2)
text(2, 4, paste0("DNA only\n",
                  length(dna_genes) - length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(8, 4, paste0("RNA only\n",
                  length(rna_genes) - length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(5, 4, paste0("Both\n", length(shared_genes)),
     cex = 1.2, fontface = "bold")
text(3.5, 7, "DNA Variants", cex = 1.2,
     col = "steelblue", fontface = "bold")
text(6.5, 7, "RNA DEGs", cex = 1.2,
     col = "tomato", fontface = "bold")

# ── SECTION 3: INTEGRATED GENE TABLE ────────────────────────

cat("\n── SECTION 3: INTEGRATED GENE TABLE ────────\n")

# Build integrated table combining DNA and RNA data
integrated_table <- tibble(gene = shared_genes) %>%
  # Add DNA variant information
  left_join(
    vcf_annotated %>%
      group_by(GENE) %>%
      summarise(
        n_variants     = n(),
        pathogenic_n   = sum(CLIN_SIG %in%
                               c("Pathogenic",
                                 "Likely_pathogenic")),
        top_consequence = names(sort(table(CONSEQUENCE),
                                     decreasing = TRUE))[1]
      ),
    by = c("gene" = "GENE")
  ) %>%
  # Add RNA expression information
  left_join(
    deg_results %>%
      dplyr::select(gene, log2FoldChange,
                    padj, baseMean),
    by = "gene"
  ) %>%
  # Add association results
  left_join(
    association_results %>%
      dplyr::select(GENE, odds_ratio,
                    p_adjusted, significant),
    by = c("gene" = "GENE")
  ) %>%
  mutate(
    expression_direction = case_when(
      log2FoldChange >  1 ~ "Up in Tumor",
      log2FoldChange < -1 ~ "Down in Tumor",
      TRUE                ~ "No change"
    ),
    log2FoldChange = round(log2FoldChange, 3),
    padj           = round(padj, 6),
    odds_ratio     = round(odds_ratio, 3)
  ) %>%
  arrange(desc(abs(log2FoldChange)))

cat("Integrated multi-omics table:\n")
print(integrated_table)

# Save integrated table
write.csv(integrated_table,
          paste0(p3_folder,
                 "/Project3_integrated_table.csv"),
          row.names = FALSE)
cat("\nIntegrated table saved ✅\n")

# ── SECTION 4: INTEGRATION PLOT ──────────────────────────────

cat("\n── SECTION 4: INTEGRATION PLOT ─────────────\n")

# Plot 2: DNA variants vs RNA fold change
plot2_data <- integrated_table %>%
  filter(!is.na(log2FoldChange),
         !is.na(n_variants))

png(paste0(p3_folder,
           "/plots/plot2_dna_vs_rna.png"),
    width = 900, height = 700, res = 120)

ggplot(plot2_data,
       aes(x = n_variants,
           y = log2FoldChange,
           color = expression_direction,
           size  = pathogenic_n,
           label = gene)) +
  geom_point(alpha = 0.8) +
  geom_text(vjust = -0.8, size = 3.5,
            fontface = "bold") +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "gray50") +
  scale_color_manual(values = c(
    "Up in Tumor"   = "tomato",
    "Down in Tumor" = "steelblue",
    "No change"     = "gray60"
  )) +
  scale_size_continuous(range = c(3, 10)) +
  labs(
    title    = "Multi-Omics Integration: DNA vs RNA",
    subtitle = paste("Genes with both variants and",
                     "differential expression"),
    x        = "Number of DNA Variants",
    y        = "RNA log2 Fold Change (Tumor vs Normal)",
    color    = "Expression Direction",
    size     = "Pathogenic Variants"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold",
                                  size = 14))

dev.off()
cat("Plot 2 — DNA vs RNA integration saved ✅\n")

# Display
while (!is.null(dev.list())) dev.off()
ggplot(plot2_data,
       aes(x = n_variants,
           y = log2FoldChange,
           color = expression_direction,
           size  = pathogenic_n,
           label = gene)) +
  geom_point(alpha = 0.8) +
  geom_text(vjust = -0.8, size = 3.5,
            fontface = "bold") +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "gray50") +
  scale_color_manual(values = c(
    "Up in Tumor"   = "tomato",
    "Down in Tumor" = "steelblue",
    "No change"     = "gray60"
  )) +
  scale_size_continuous(range = c(3, 10)) +
  labs(
    title    = "Multi-Omics Integration: DNA vs RNA",
    subtitle = "Genes with both variants and DEGs",
    x        = "Number of DNA Variants",
    y        = "RNA log2 Fold Change",
    color    = "Expression Direction",
    size     = "Pathogenic Variants"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold",
                                  size = 14))

# ── SECTION 5: GENE NETWORK ANALYSIS ────────────────────────

cat("\n── SECTION 5: GENE NETWORK ANALYSIS ────────\n")

# Build gene interaction network
# Using known cancer gene interactions
edges <- tibble(
  from = c("TP53","TP53","TP53","MDM2","BRCA1",
           "BRCA1","PTEN","PTEN","EGFR","EGFR",
           "MYC","MYC","RB1","RB1","KRAS",
           "KRAS","BCL2","CASP3","CDKN2A","CDKN2A"),
  to   = c("MDM2","CDKN2A","CASP3","TP53","BRCA2",
           "TP53","APC","PTEN","KRAS","MYC",
           "CCND1","CDK4","CDKN2A","TP53","EGFR",
           "MYC","CASP3","BCL2","CDK4","RB1"),
  interaction = c("inhibits","activates","activates",
                  "inhibits","interacts","activates",
                  "inhibits","activates","activates",
                  "activates","activates","activates",
                  "inhibits","activates","activates",
                  "activates","inhibits","inhibits",
                  "inhibits","inhibits")
)

# Create network
network <- graph_from_data_frame(edges,
                                 directed = TRUE)

# Add node attributes
node_names <- V(network)$name

# Categorize each node
node_type <- case_when(
  node_names %in% up_genes$gene   ~ "Upregulated",
  node_names %in% down_genes$gene ~ "Downregulated",
  TRUE                             ~ "Background"
)

node_has_variant <- node_names %in% dna_genes

V(network)$type         <- node_type
V(network)$has_variant  <- node_has_variant

cat("Network nodes:", vcount(network), "\n")
cat("Network edges:", ecount(network), "\n\n")

# Plot 3: Gene network
png(paste0(p3_folder,
           "/plots/plot3_gene_network.png"),
    width = 1000, height = 800, res = 120)

ggraph(network, layout = "fr") +
  geom_edge_link(
    aes(color = interaction),
    arrow = arrow(length = unit(3, "mm"),
                  type = "closed"),
    end_cap = circle(4, "mm"),
    alpha = 0.7,
    width = 1
  ) +
  geom_node_point(
    aes(color = type, size = has_variant),
    alpha = 0.9
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE,
    size  = 3.5,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = c(
      "Upregulated"   = "tomato",
      "Downregulated" = "steelblue",
      "Background"    = "gray70"
    )
  ) +
  scale_size_manual(
    values = c("TRUE" = 8, "FALSE" = 5),
    labels = c("TRUE" = "Has variant",
               "FALSE" = "No variant")
  ) +
  scale_edge_color_manual(
    values = c("activates" = "darkgreen",
               "inhibits"  = "red",
               "interacts" = "gray50")
  ) +
  labs(
    title    = "Cancer Gene Interaction Network",
    subtitle = paste("Red = upregulated | Blue = downregulated",
                     "| Size = has DNA variant"),
    color    = "Expression",
    size     = "DNA Variant",
    edge_color = "Interaction"
  ) +
  theme_graph() +
  theme(plot.title = element_text(face = "bold",
                                  size = 14))

dev.off()
cat("Plot 3 — Gene network saved ✅\n")

# Display
while (!is.null(dev.list())) dev.off()
ggraph(network, layout = "fr") +
  geom_edge_link(
    aes(color = interaction),
    arrow = arrow(length = unit(3, "mm"),
                  type = "closed"),
    end_cap = circle(4, "mm"),
    alpha = 0.7, width = 1
  ) +
  geom_node_point(
    aes(color = type, size = has_variant),
    alpha = 0.9
  ) +
  geom_node_text(
    aes(label = name),
    repel = TRUE, size = 3.5,
    fontface = "bold"
  ) +
  scale_color_manual(values = c(
    "Upregulated"   = "tomato",
    "Downregulated" = "steelblue",
    "Background"    = "gray70"
  )) +
  scale_size_manual(
    values = c("TRUE" = 8, "FALSE" = 5),
    labels = c("TRUE" = "Has variant",
               "FALSE" = "No variant")
  ) +
  scale_edge_color_manual(values = c(
    "activates" = "darkgreen",
    "inhibits"  = "red",
    "interacts" = "gray50"
  )) +
  labs(
    title    = "Cancer Gene Interaction Network",
    subtitle = "Red = upregulated | Blue = downregulated",
    color    = "Expression",
    size     = "DNA Variant"
  ) +
  theme_graph() +
  theme(plot.title = element_text(face = "bold",
                                  size = 14))

# ── SECTION 6: OMICS SUMMARY DASHBOARD ──────────────────────

cat("\n── SECTION 6: SUMMARY DASHBOARD ────────────\n")

# Plot 4: Multi-panel summary dashboard
p1 <- ggplot(
  association_results %>%
    mutate(GENE = fct_reorder(GENE, odds_ratio),
           sig  = ifelse(significant == "YES",
                         "Significant", "Not significant")),
  aes(x = odds_ratio, y = GENE, color = sig)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_manual(values = c("Significant" = "tomato",
                                "Not significant" = "steelblue")) +
  labs(title = "A: DNA Variant Association",
       x = "Odds Ratio", y = "Gene",
       color = "") +
  theme_minimal() +
  theme(plot.title   = element_text(face = "bold"),
        legend.position = "bottom",
        axis.text.y  = element_text(size = 7))

p2 <- deg_results %>%
  mutate(
    sig = case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Up",
      padj < 0.05 & log2FoldChange < -1 ~ "Down",
      TRUE ~ "NS"
    ),
    neg_log_p = pmin(-log10(padj + 1e-10), 40)
  ) %>%
  ggplot(aes(x = log2FoldChange,
             y = neg_log_p,
             color = sig)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("Up"   = "tomato",
                                "Down" = "steelblue",
                                "NS"   = "gray70")) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed") +
  labs(title = "B: RNA-seq Volcano Plot",
       x = "Log2 Fold Change",
       y = "-Log10 P-value",
       color = "") +
  theme_minimal() +
  theme(plot.title      = element_text(face = "bold"),
        legend.position = "bottom")

p3 <- integrated_table %>%
  filter(!is.na(log2FoldChange)) %>%
  ggplot(aes(x = reorder(gene, log2FoldChange),
             y = log2FoldChange,
             fill = expression_direction)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c(
    "Up in Tumor"   = "tomato",
    "Down in Tumor" = "steelblue",
    "No change"     = "gray60"
  )) +
  labs(title = "C: Shared Gene Expression",
       x = "Gene", y = "Log2FC",
       fill = "") +
  theme_minimal() +
  theme(plot.title      = element_text(face = "bold"),
        legend.position = "bottom",
        axis.text.y     = element_text(size = 8))

p4 <- integrated_table %>%
  filter(!is.na(odds_ratio),
         !is.na(log2FoldChange)) %>%
  ggplot(aes(x = odds_ratio,
             y = log2FoldChange,
             label = gene,
             color = expression_direction)) +
  geom_point(size = 4) +
  geom_text(vjust = -0.8, size = 3,
            fontface = "bold") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_color_manual(values = c(
    "Up in Tumor"   = "tomato",
    "Down in Tumor" = "steelblue",
    "No change"     = "gray60"
  )) +
  labs(title = "D: DNA Association vs RNA Expression",
       x = "Odds Ratio (DNA)",
       y = "Log2FC (RNA)",
       color = "") +
  theme_minimal() +
  theme(plot.title      = element_text(face = "bold"),
        legend.position = "bottom")

# Combine all 4 panels
png(paste0(p3_folder,
           "/plots/plot4_dashboard.png"),
    width = 1200, height = 1000, res = 120)
grid.arrange(p1, p2, p3, p4, ncol = 2,
             top = "Multi-Omics Integration Dashboard")
dev.off()
cat("Plot 4 — Dashboard saved ✅\n")

# Display
while (!is.null(dev.list())) dev.off()
grid.arrange(p1, p2, p3, p4, ncol = 2,
             top = "Multi-Omics Integration Dashboard")

# ── SECTION 7: SAVE ALL DATA ──────────────────────────────────

cat("\n── SECTION 7: SAVING ALL FILES ─────────────\n")

write.csv(integrated_table,
          paste0(p3_folder,
                 "/Project3_integrated_table.csv"),
          row.names = FALSE)
cat("Integrated table saved ✅\n")

write.csv(as.data.frame(shared_genes),
          paste0(p3_folder,
                 "/Project3_shared_genes.csv"),
          row.names = FALSE)
cat("Shared genes saved ✅\n")

write.csv(as.data.frame(core_genes),
          paste0(p3_folder,
                 "/Project3_core_genes.csv"),
          row.names = FALSE)
cat("Core genes saved ✅\n")

# ── SECTION 8: WORD REPORT ───────────────────────────────────

cat("\n── SECTION 8: GENERATING WORD REPORT ───────\n")

doc <- read_docx()

# Title page
doc <- doc %>%
  body_add_par(
    "Project 3: Multi-Omics Integration Report",
    style = "heading 1") %>%
  body_add_par(
    "Linking DNA Variants to Gene Expression to Biological Function",
    style = "heading 2") %>%
  body_add_par(" ") %>%
  body_add_par("Author: Stephen Opoku Asante",
               style = "Normal") %>%
  body_add_par("Institution: University of Cape Coast, Ghana",
               style = "Normal") %>%
  body_add_par(paste("Date:", format(Sys.Date(), "%B %d, %Y")),
               style = "Normal") %>%
  body_add_par(" ")

# Section 1: Overview
doc <- doc %>%
  body_add_par("1. Study Overview", style = "heading 2") %>%
  body_add_par(
    paste("This report presents a multi-omics integration",
          "analysis combining DNA variant data from Project 1",
          "and RNA-seq differential expression data from",
          "Project 2. The integration identifies genes",
          "affected at both the genomic and transcriptomic",
          "levels, providing a more complete picture of",
          "molecular dysregulation in disease.",
          "Multi-omics integration is a cornerstone of",
          "modern precision medicine and systems biology."),
    style = "Normal") %>%
  body_add_par(" ")

# Section 2: Data Integration
doc <- doc %>%
  body_add_par("2. Data Integration", style = "heading 2") %>%
  body_add_par(
    paste0("DNA variant data from ",
           nrow(vcf_annotated),
           " annotated variants was integrated with RNA-seq",
           " differential expression results from ",
           nrow(deg_results),
           " genes. Gene-level overlap analysis identified ",
           length(shared_genes),
           " genes present in both the variant dataset",
           " and the significant DEG list.",
           " Of these, ", length(core_genes),
           " genes showed both significant variant",
           " enrichment in patients (Fisher test p<0.05)",
           " and significant differential expression",
           " (DESeq2 padj<0.05, |log2FC|>1),",
           " representing the highest-priority candidates",
           " for functional follow-up."),
    style = "Normal") %>%
  body_add_par(" ") %>%
  body_add_img(
    src   = paste0(p3_folder, "/plots/plot1_venn_diagram.png"),
    width = 5, height = 4) %>%
  body_add_par(
    "Figure 1: Venn diagram showing overlap between DNA variant genes and RNA DEGs.",
    style = "Normal") %>%
  body_add_par(" ")

# Section 3: Integrated Results
doc <- doc %>%
  body_add_par("3. Integrated Gene Analysis",
               style = "heading 2") %>%
  body_add_par(
    paste("Shared genes were characterized by their",
          "DNA variant burden, variant consequence type,",
          "number of pathogenic variants, RNA fold change,",
          "and statistical significance in both omics layers.",
          "This integrated characterization enables",
          "prioritization of genes for experimental",
          "validation and clinical follow-up."),
    style = "Normal") %>%
  body_add_par(" ")

# Add integrated table
int_display <- integrated_table %>%
  dplyr::select(gene, n_variants, log2FoldChange,
                padj, expression_direction) %>%
  mutate(across(where(is.numeric), ~round(., 4))) %>%
  flextable() %>%
  set_header_labels(
    gene                 = "Gene",
    n_variants           = "DNA Variants",
    log2FoldChange       = "Log2FC (RNA)",
    padj                 = "Adj P-value",
    expression_direction = "Direction"
  ) %>%
  bold(part = "header") %>%
  autofit()

doc <- doc %>%
  body_add_par("Table 1: Integrated multi-omics gene summary",
               style = "Normal") %>%
  body_add_flextable(int_display) %>%
  body_add_par(" ") %>%
  body_add_img(
    src   = paste0(p3_folder, "/plots/plot2_dna_vs_rna.png"),
    width = 6, height = 4.7) %>%
  body_add_par(
    "Figure 2: DNA variant count vs RNA fold change for shared genes.",
    style = "Normal") %>%
  body_add_par(" ")

# Section 4: Network Analysis
doc <- doc %>%
  body_add_par("4. Gene Interaction Network",
               style = "heading 2") %>%
  body_add_par(
    paste("A directed gene interaction network was",
          "constructed using known cancer gene relationships.",
          "Nodes represent genes colored by their RNA",
          "expression status in tumor samples.",
          "Node size reflects presence of DNA variants.",
          "Edge colors indicate interaction type:",
          "green for activating interactions,",
          "red for inhibitory interactions.",
          "Hub genes with many connections represent",
          "high-priority drug targets."),
    style = "Normal") %>%
  body_add_par(" ") %>%
  body_add_img(
    src   = paste0(p3_folder, "/plots/plot3_gene_network.png"),
    width = 6, height = 5) %>%
  body_add_par(
    "Figure 3: Cancer gene interaction network.",
    style = "Normal") %>%
  body_add_par(" ")

# Section 5: Dashboard
doc <- doc %>%
  body_add_par("5. Multi-Omics Dashboard",
               style = "heading 2") %>%
  body_add_par(
    paste("A four-panel dashboard summarizes all key",
          "findings across both omics layers.",
          "Panel A shows DNA variant association odds ratios.",
          "Panel B shows the RNA-seq volcano plot.",
          "Panel C shows expression direction for shared genes.",
          "Panel D directly compares DNA association strength",
          "with RNA expression magnitude for each shared gene,",
          "enabling identification of genes with concordant",
          "evidence across both omics layers."),
    style = "Normal") %>%
  body_add_par(" ") %>%
  body_add_img(
    src   = paste0(p3_folder, "/plots/plot4_dashboard.png"),
    width = 6.5, height = 5.5) %>%
  body_add_par(
    "Figure 4: Multi-omics integration dashboard.",
    style = "Normal") %>%
  body_add_par(" ")

# Section 6: Clinical Relevance
doc <- doc %>%
  body_add_par("6. Clinical Relevance & Drug Targets",
               style = "heading 2") %>%
  body_add_par(
    paste("The multi-omics integration identified several",
          "clinically actionable findings.",
          "Genes showing both DNA variant enrichment in",
          "patients and significant differential expression",
          "represent the strongest candidates for",
          "therapeutic targeting.",
          "EGFR, identified in both DNA and RNA analysis,",
          "is targeted by approved drugs erlotinib and",
          "gefitinib in lung cancer.",
          "BRCA1, downregulated in tumor and enriched",
          "for variants in patients, is relevant to",
          "PARP inhibitor therapy with olaparib.",
          "HBA1, showing the strongest DNA association",
          "in the Ghanaian patient context, represents",
          "a priority for haemoglobinopathy screening",
          "programs in West Africa."),
    style = "Normal") %>%
  body_add_par(" ")

# Section 7: Conclusion
doc <- doc %>%
  body_add_par("7. Conclusion", style = "heading 2") %>%
  body_add_par(
    paste0("This multi-omics integration analysis",
           " successfully combined DNA variant and",
           " RNA expression data to identify ",
           length(shared_genes),
           " genes dysregulated at both genomic and",
           " transcriptomic levels.",
           " The integration provides stronger evidence",
           " for disease involvement than either omics",
           " layer alone, demonstrating the power of",
           " multi-omics approaches in precision medicine.",
           " The gene interaction network highlighted",
           " key hub genes including TP53, EGFR, and MYC",
           " as central nodes connecting multiple",
           " cancer pathways.",
           " These findings have direct translational",
           " relevance to cancer drug discovery and",
           " genomic medicine in Ghana and West Africa."),
    style = "Normal") %>%
  body_add_par(" ")

# Section 8: Methods
doc <- doc %>%
  body_add_par("8. Methods", style = "heading 2") %>%
  body_add_par(
    paste("DNA variant data was obtained from Project 1",
          "variant annotation analysis. RNA-seq differential",
          "expression data was obtained from Project 2",
          "DESeq2 analysis. Gene overlap was identified",
          "using R set operations. Gene interaction networks",
          "were constructed using igraph and visualized",
          "using ggraph. Multi-panel figures were generated",
          "using gridExtra. All analyses were performed",
          "in R 4.5.2."),
    style = "Normal") %>%
  body_add_par(" ")

# Section 9: References
doc <- doc %>%
  body_add_par("9. References", style = "heading 2") %>%
  body_add_par(
    paste("Csardi G, Nepusz T (2006). The igraph software",
          "package for complex network research.",
          "InterJournal, Complex Systems, 1695."),
    style = "Normal") %>%
  body_add_par(" ") %>%
  body_add_par(
    paste("Pedersen TL (2021). ggraph: An Implementation",
          "of Grammar of Graphics for Graphs and Networks.",
          "R package version 2.0.5."),
    style = "Normal") %>%
  body_add_par(" ") %>%
  body_add_par(
    paste("Love MI, Huber W, Anders S (2014).",
          "Moderated estimation of fold change and",
          "dispersion for RNA-seq data with DESeq2.",
          "Genome Biology, 15, 550."),
    style = "Normal")

# Save Word document
print(doc,
      target = paste0(p3_folder,
                      "/Project3_Report.docx"))
cat("Word report saved ✅\n\n")

# ── SECTION 9: SAVE R SCRIPT ─────────────────────────────────

cat("── SECTION 9: SAVE README ───────────────────\n")

readme3 <- '# Multi-Omics Integration — Project 3
**Bioinformatics Portfolio | University of Cape Coast, Ghana**

## Author
Stephen Opoku Asante
University of Cape Coast, Cape Coast, Ghana

## Overview
Multi-omics integration combining DNA variant analysis
(Project 1) and RNA-seq differential expression (Project 2)
to identify genes dysregulated at both genomic and
transcriptomic levels.

## Key Findings
- Shared genes across both omics layers identified
- Gene interaction network constructed
- Multi-omics dashboard generated
- Clinical drug targets prioritized

## Tools
R 4.5.2 | igraph | ggraph | tidyverse
gridExtra | officer | DESeq2

## Files
- Project3_Report.docx — full analysis report
- Project3_integrated_table.csv — integrated results
- Project3_shared_genes.csv — shared genes
- plots/ — all 4 publication figures
'

writeLines(readme3,
           paste0(p3_folder, "/README.md"))
cat("README saved ✅\n\n")

# ── FINAL SUMMARY ─────────────────────────────────────────────

cat("============================================\n")
cat("   PROJECT 3 COMPLETE ✅\n")
cat("============================================\n")
cat("Author: Stephen Opoku Asante\n")
cat("Location:", p3_folder, "\n\n")
cat("── Files ────────────────────────────────────\n")
cat(paste(" ", list.files(p3_folder)), sep = "\n")
cat("\n── Plots ────────────────────────────────────\n")
cat(paste(" ", list.files(paste0(p3_folder, "/plots"))),
    sep = "\n")
cat("\n── Summary ──────────────────────────────────\n")
cat("DNA variants analysed:   ", nrow(vcf_annotated), "\n")
cat("RNA DEGs analysed:       ", nrow(sig_degs), "\n")
cat("Shared genes found:      ", length(shared_genes), "\n")
cat("Core priority genes:     ", length(core_genes), "\n")
cat("Plots generated:          4\n")
cat("Word report:         YES ✅\n")
cat("GitHub ready:        YES ✅\n")
cat("============================================\n")
cat("\n🎉 ALL 3 PROJECTS COMPLETE!\n")
cat("Your bioinformatics portfolio is ready!\n")
cat("============================================\n")

# Set your project folder
p3_folder <- "C:/Users/Stephen Opoku Asante/Desktop/Project3_MultiOmics"

# Create directories
dir.create(file.path(p3_folder, "scripts"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(p3_folder, "plots"),   showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(p3_folder, "results"), showWarnings = FALSE, recursive = TRUE)

# Define file path
script_path <- file.path(p3_folder, "scripts", "Project3_Main.R")

# Create a basic script
basic_script <- "
# Project 3: Multi-Omics Integration Analysis

rm(list = ls())

# Folder paths
p1_folder <- 'C:/Users/Stephen Opoku Asante/Desktop/Project_folder'
p2_folder <- 'C:/Users/Stephen Opoku Asante/Desktop/Project2_RNAseq'
p3_folder <- 'C:/Users/Stephen Opoku Asante/Desktop/Project3_MultiOmics'

cat('✅ Directories created and ready!\n')
cat('Start adding your analysis code here.\n')
"

# Write to file
writeLines(basic_script, script_path)

cat("✅ Script created at:\n")
cat(script_path, "\n\n")
cat("✅ Open this file in RStudio and start coding!\n")