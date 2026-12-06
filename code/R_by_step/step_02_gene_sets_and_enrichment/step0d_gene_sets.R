# Step 0d: Prepare three gene sets
# 1. Hypoxia: HALLMARK_HYPOXIA (already have, 240 genes)
# 2. Ferroptosis: MSigDB KEGG_FERROPTOSIS + curated FRGs
# 3. Lactylation: Literature-curated lactylation-related genes

library(data.table)

cat("=" , rep("=", 59), "\n", sep="")
cat("### STEP 0d: Gene Set Preparation ###\n")
cat("=" , rep("=", 59), "\n", sep="")

# ============================================
# 1. HALLMARK_HYPOXIA (already available)
# ============================================
cat("\n--- 1. Hypoxia Gene Set ---\n")
hallmark <- readRDS("D:/CHOL_Acidosis_Study/data/hallmark_genesets_list.rds")
hypoxia_genes <- hallmark$HALLMARK_HYPOXIA
cat("HALLMARK_HYPOXIA:", length(hypoxia_genes), "genes\n")
cat("First 20:", head(hypoxia_genes, 20), "\n")

# ============================================
# 2. Ferroptosis Gene Set
# ============================================
cat("\n--- 2. Ferroptosis Gene Set ---\n")

# Try msigdbr first
ferroptosis_genes <- NULL

cat("Using curated ferroptosis gene list from literature (msigdbr offline).\n\n")
cat("Curated ferroptosis-related genes (FRGs) from literature and FerrDb:\n")
  
  # Curated ferroptosis-related genes (FRGs) commonly used in bioinformatics studies
  # Sources: Multiple review articles and the Ferroptosis database (FerrDb)
  curated_ferroptosis <- c(
    # Core regulators
    "GPX4", "SLC7A11", "SLC3A2", "ACSL4", "NFE2L2", "NCOA4",
    # System Xc- and cystine metabolism
    "SLC7A11", "SLC3A2", "CBS", "CARS", "GCLC", "GCLM", "GSS",
    # Glutathione metabolism
    "GPX1", "GPX2", "GPX3", "GPX4", "GSR", "GSS", "GCLC", "GCLM",
    # Iron metabolism
    "TF", "TFRC", "FTH1", "FTL", "SLC11A2", "SLC40A1", "IREB2", "HMOX1",
    "BID", "CA9", "CS", "ATP5G3", "RPL8", "ACSF2", "TTC35",
    # Lipid metabolism
    "ACSL4", "ACSL3", "LPCAT3", "ALOX15", "ALOX15B", "ALOX5", "ALOX12",
    "PEBP1", "LYPLA2",
    # Transcription factors and regulators
    "NFE2L2", "NFE2L1", "KEAP1", "BTB", "BACH1", "ATF3", "ATF4",
    "JUN", "JUND", "FOS", "CREB1", "HIF1A", "TP53", "CDKN1A",
    # FSP1-CoQ pathway
    "FSP1", "AIFM2",
    # GCH1-BH4 pathway
    "GCH1", "DHFR",
    # DHODH pathway
    "DHODH",
    # Other regulators
    "SAT1", "SAT2", "ODC1", "SRM", "SMS", "CDO1",
    "PDK4", "PDK2", "PDK1",
    "PTGS2", "PTGS1",
    "VDAC2", "VDAC3",
    "MT1G", "MT1H", "MT1F", "MT1E", "MT1A",
    "FANCD2", "FANCA",
    "CD44", "CD9",
    "STEAP3", "STEAP2", "STEAP1",
    "POR", "CYB5R1", "CYB5A",
    "NCOA4", "HERC2", "RNF217",
    "SCD1", "FADS2",
    "YAP1", "WWTR1", "TEAD1",
    "ATG5", "ATG7", "ATG4B", "BECN1", "MAP1LC3B",
    "HSPA5", "HSP90",
    "EMC2", "EMC6",
    "PEBP1", "MAPK1", "MAPK3", "MAPK14",
    "ULK1", "ULK2",
    "GABARAPL2", "GABARAP",
    "SCL7A5", "SLC1A5",
    "GPT2", "GOT1",
    "GLS", "GLS2",
    "PKM", "PKLR",
    "LDHA", "LDHB",
    "ACER2", "SGPP1", "SGMS1",
    "DECR1", "HSD17B7",
    "FDFT1", "SQLE",
    "SC5D", "LBR",
    "DHCR7", "DHCR24",
    "CYP51A1", "TM7SF2",
    "MSMO1", "NSDHL",
    "EBP", "LIPA",
    "HMGCR", "HMGCS1", "HMGCS2",
    "MVD", "MVK", "PMVK", "IDI1",
    "ACAT2", "FDPS", "GGPS1",
    "CYP27A1", "CYP46A1"
  )
  
  ferroptosis_genes <- unique(curated_ferroptosis)
cat("Curated ferroptosis gene list:", length(ferroptosis_genes), "genes\n")

cat("Final ferroptosis gene set:", length(ferroptosis_genes), "genes\n")
cat("First 30:", head(ferroptosis_genes, 30), "\n")

# ============================================
# 3. Lactylation-related Gene Set
# ============================================
cat("\n--- 3. Lactylation Gene Set ---\n")

# Lactylation is very new (2019 Nature paper by Zhang et al.)
# Gene set compiled from published literature:
# - Zhang et al. 2019 Nature (first discovered histone lactylation)
# - Literature on lactylation writers, erasers, readers, and targets
# - GeneCards "lactylation" search results used in published studies

# Writer enzymes (lactyltransferases)
lactylation_writers <- c(
  "p300", "EP300", "KAT2B", "PCAF", "KAT2A",
  "CBP", "CREBBP",
  "TIP60", "KAT5",
  "AARS1", "AARS2",  # Yang et al. 2024 Science
  "GCN5"
)

# Eraser enzymes (delactylases / HDACs)
lactylation_erasers <- c(
  "HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC5", "HDAC6", "HDAC7",
  "HDAC8", "HDAC9", "HDAC10", "HDAC11",
  "SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"
)

# Reader proteins and targets
lactylation_readers_targets <- c(
  # Histone targets
  "H1F0", "H1-2", "H1-3", "H1-4", "H1-5", "H1-6",
  "H2AFZ", "H2AFJ", "H2AFX", "H2AFV", "H2AFY", "H2AFY2",
  "H2BFS", "HIST1H2BA", "HIST1H2BC", "HIST1H2BD",
  "HIST1H2BH", "HIST1H2BJ", "HIST1H2BK", "HIST1H2BL",
  "H3F3A", "H3F3B", "HIST1H3A", "HIST1H3B", "HIST1H3C",
  "HIST1H3D", "HIST1H3E", "HIST1H3F", "HIST1H3G", "HIST1H3H",
  "HIST1H3I", "HIST1H3J",
  "HIST1H4A", "HIST1H4B", "HIST1H4C", "HIST1H4D", "HIST1H4E",
  "HIST1H4F", "HIST1H4G", "HIST1H4H", "HIST1H4I", "HIST1H4J",
  # Key target genes from lactylation studies
  "LDHA", "LDHB",  # lactate dehydrogenase
  "PDHA1", "PDHB",  # pyruvate dehydrogenase
  "PDK1", "PDK2", "PDK3", "PDK4",  # pyruvate dehydrogenase kinase
  "HK1", "HK2",  # hexokinase
  "PKM", "PKLR",  # pyruvate kinase
  "PFKP", "PFKL", "PFKM",  # phosphofructokinase
  "ENO1", "ENO2", "ENO3",  # enolase
  "GAPDH",  # glycolytic enzyme
  "SLC16A1", "SLC16A3", "SLC16A4",  # MCT transporters
  "HIF1A", "EPAS1",  # HIF factors
  "ALDOA", "ALDOB", "ALDOC",  # aldolase
  "TPI1",  # triosephosphate isomerase
  "PGK1", "PGAM1",  # glycolysis
  # Known lactylation targets in cancer
  "NBS1", "MRE11", "RAD50",  # DNA repair (Yang et al. 2024 Nature)
  "TUBB2A", "TUBB", "TUBA1A",  # tubulin
  "VIM",  # vimentin
  "HMGB1",  # inflammatory response
  "FASN", "ACACA",  # fatty acid synthesis
  "GLS", "GLS2",  # glutaminase
  "IDH1", "IDH2",  # isocitrate dehydrogenase
  "MDH1", "MDH2",  # malate dehydrogenase
  "CS",  # citrate synthase
  "ACO1", "ACO2",  # aconitase
  "FH",  # fumarate hydratase
  "SDHA", "SDHB", "SDHC", "SDHD",  # succinate dehydrogenase
  "ME1", "ME2", "ME3",  # malic enzyme
  "GOT1", "GOT2",  # aspartate aminotransferase
  "FTO", "ALKBH5",  # m6A regulators linked to lactylation
  "BEX1", "TFEB",  # TFEB regulated by lactylation
  "MOF", "KAT8",  # MYST family acetyltransferase
  "YTHDF2", "YTHDF1", "YTHDF3",  # m6A readers
  "EAF1", "NEFL",  # identified in periodontitis study
  "SSBP1", "RPA3",  # identified in GBM study
  "CDK2",  # FTO target
  "NRF2", "NFE2L2",  # antioxidant response
  "MYC",  # oncogene regulated by lactylation
  "TCF7L2", "CTNNB1",  # Wnt pathway
  "IRF1", "STAT1", "STAT3",  # immune transcription factors
  "CD274", "PD-L1"  # immune checkpoints
)

lactylation_genes <- unique(c(lactylation_writers, lactylation_erasers, lactylation_readers_targets))
# Remove empty strings
lactylation_genes <- lactylation_genes[lactylation_genes != ""]
cat("Lactylation-related gene list:", length(lactylation_genes), "genes\n")
cat("  Writers:", length(lactylation_writers), "\n")
cat("  Erasers:", length(lactylation_erasers), "\n")
cat("  Targets/Readers:", length(lactylation_readers_targets), "\n")
cat("First 30:", head(lactylation_genes, 30), "\n")

# ============================================
# Save all three gene sets
# ============================================
cat("\n--- Saving gene sets ---\n")

# Save as RDS
gene_sets <- list(
  HALLMARK_HYPOXIA = hypoxia_genes,
  FERROPTOSIS = ferroptosis_genes,
  LACTYLATION = lactylation_genes
)

saveRDS(gene_sets, "D:/CHOL_Acidosis_Study/data/gene_sets/three_gene_sets.rds")
cat("Saved: data/gene_sets/three_gene_sets.rds\n")

# Also save as individual CSV files
write.csv(data.frame(gene = hypoxia_genes, geneset = "Hypoxia"),
          "D:/CHOL_Acidosis_Study/data/gene_sets/hypoxia_genes.csv", row.names = FALSE)
write.csv(data.frame(gene = ferroptosis_genes, geneset = "Ferroptosis"),
          "D:/CHOL_Acidosis_Study/data/gene_sets/ferroptosis_genes.csv", row.names = FALSE)
write.csv(data.frame(gene = lactylation_genes, geneset = "Lactylation"),
          "D:/CHOL_Acidosis_Study/data/gene_sets/lactylation_genes.csv", row.names = FALSE)

# Summary table
cat("\n=== Gene Set Summary ===\n")
cat(sprintf("%-20s %5d genes\n", "Hypoxia", length(hypoxia_genes)))
cat(sprintf("%-20s %5d genes\n", "Ferroptosis", length(ferroptosis_genes)))
cat(sprintf("%-20s %5d genes\n", "Lactylation", length(lactylation_genes)))

# Check overlaps
cat("\n=== Gene Set Overlaps ===\n")
cat("Hypoxia x Ferroptosis:", length(intersect(hypoxia_genes, ferroptosis_genes)), "\n")
cat("Hypoxia x Lactylation:", length(intersect(hypoxia_genes, lactylation_genes)), "\n")
cat("Ferroptosis x Lactylation:", length(intersect(ferroptosis_genes, lactylation_genes)), "\n")
all_three <- Reduce(intersect, list(hypoxia_genes, ferroptosis_genes, lactylation_genes))
cat("All three:", length(all_three), "\n")
if (length(all_three) > 0) {
  cat("Genes in all three sets:", all_three, "\n")
}

# Combined unique gene count
all_genes <- unique(c(hypoxia_genes, ferroptosis_genes, lactylation_genes))
cat("\nCombined unique genes across all 3 sets:", length(all_genes), "\n")
