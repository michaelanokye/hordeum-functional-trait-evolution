

# Title: PCA using phylogeny corrected values of 2021 to 2023 data (annual vs. perennial comparative analysis)

# Author: Michael Anokye
# Date: 13 March 2026


# -------------------------------
# Load libraries
# -------------------------------
library(ape)
library(caper)
library(phylobase)
library(phylosignal)
library(nlme)
library(dplyr)
library(phytools)
library(tidyr)
library(ggplot2)


# set working directory ####
setwd("Z:/home/anokye/Doctoral Studies_HHU/Analysis/hordeum_project/2023/ionome/output/lifespan_comparison")


# -------------------------------
# Load phylogenetic tree
# -------------------------------
#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")
genTree_raw <- read.tree("06_res---accession_based_ML_tree.newick")


# Root the tree (adjust node if necessary)
genTree_rooted <- root(genTree_raw, node = 92)  
plot.phylo(genTree_rooted, cex = 0.5)

# -------------------------------
# Load and clean phenotypic data
# -------------------------------
dtaPheno_raw <- read.csv("02_blup_estimates_all_25_traits_processed.csv") %>%
  dplyr::select(accession, life_form, guide, ecotype, 
                "Flag_leaf_area" = fla,
                "Flag_leaf_length" = ll,
                "Flag_leaf_width" = lw,
                "Plant_height" = hgt,
                "Dry_shoot_biomass" = sb.dw,
                "Culm_diameter_at_base" = cd.base,
                "Shoot_biomass_at_harvest" = sb.har,
                "Specific_leaf_area" = sla,
                "Flag_leaf_nitrogen" = fl.n,
                "Flag_leaf_carbon" = fl.c,
                "Flag_leaf_CN_ratio" = fl.cnr,
                "Days_to_flowering" = dth.ar,
                "Floret_number" = fn,
                "Spike_length" = spl,
                "Reproductive_biomass_at_harvest" = rb.har,
                "Grain_nitrogen" = grn.n,
                "Grain_carbon" = grn.c,
                "Grain_CN_ratio" = grn.cnr,
                "Grain_length" = seed.length,
                "Grain_width" = seed.width,
                "Grain_LW_ratio" = seed.lwr,
                "Grain_area" = seed.area,
                "Thousand_grain_weight" = tgw,
                "Grain_circularity" = seed.circ,
                "Harvest_index" = hi
  )


# Remove accessions missing on tree and those having NAs for leaf size traits

# absent in accession-based phylogenetic tree <- c("Hvul_382", "Heuc_90342", "Hbog_90046", "Hchi_972", "Hchi_90118")
# lacking leaf size and grain traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544")
# also removed c("Hcom_1204")) because Hcom_1204 (a lot of missing individual traits) 

# sanity check to confirm if all accessions are removed 
missing.traits <- c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                    "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544")
dtaPheno_clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits, ]


# -------------------------------
# Match genetic and phenotypic data
# -------------------------------
#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")# pheno-gene_dictionary_new.csv is saved under dataset in assay
accDict <- read.csv("03_pheno-gene_dictionary_new.csv")

accDict <- accDict[!is.na(accDict$gene.acc),] # remove NAs

# Filter phenotypic data
dtaPheno <- dtaPheno_clean[dtaPheno_clean$accession %in% accDict$pheno.acc,]


# Rename phenotypic accession to match genetic accession
dtaPheno$accession <- sapply(dtaPheno$accession, function(x) accDict$gene.acc[accDict$pheno.acc==x])

# Prune tree to match phenotypic data
accs_to_keep <- genTree_rooted$tip.label[genTree_rooted$tip.label %in% dtaPheno$accession]
genTree <- drop.tip(genTree_rooted, setdiff(genTree_rooted$tip.label, accs_to_keep))
plot.phylo(genTree, cex=0.5)

# -------------------------------
# Phylogenetic signal for traits (continuous) using phylosignal
# -------------------------------
# Select traits for pgls (25 traits)
phenos_25 <- dtaPheno %>% dplyr::select(Flag_leaf_area, Flag_leaf_length, Flag_leaf_width, Plant_height, Dry_shoot_biomass,
                                        Culm_diameter_at_base, Shoot_biomass_at_harvest, Specific_leaf_area, Flag_leaf_nitrogen,
                                        Flag_leaf_carbon, Flag_leaf_CN_ratio, Days_to_flowering, Floret_number, Spike_length,
                                        Reproductive_biomass_at_harvest, Grain_nitrogen, Grain_carbon, Grain_CN_ratio, Grain_length,
                                        Grain_width, Grain_LW_ratio, Grain_area, Thousand_grain_weight, Grain_circularity, Harvest_index)
row.names(phenos_25) <- dtaPheno$accession

# Ensure tree matches data
genTree_pruned <- drop.tip(genTree, setdiff(genTree$tip.label, rownames(phenos_25)))


# Prepare comparative.data object. 
comp_data <- comparative.data(genTree_pruned, dtaPheno, names.col="accession", vcv=TRUE, warn.dropped=TRUE)


# PCA USING PGLS CORRECTED DATA

# -------------------------------
# Extract phylogenetically corrected traits (PGLS residuals) - adjust for similarity caused by evolutionary relatedness
# -------------------------------

pgls_residuals_list <- lapply(names(phenos_25), function(trait){
  
  model <- pgls(as.formula(paste(trait, "~ 1")), data = comp_data)
  
  # Ensure residuals are named by accession
  res <- residuals(model)
  
  return(res)
})

# Combine into dataframe
pgls_residuals_df <- as.data.frame(pgls_residuals_list)
colnames(pgls_residuals_df) <- names(phenos_25)

# Add accession column
pgls_residuals_df$accession <- rownames(pgls_residuals_df)

# Merge life_form AND guide
pgls_residuals_df <- pgls_residuals_df %>%
  left_join(dtaPheno %>% dplyr::select(accession, life_form, guide),
            by = "accession")


#save this data for PCA (USE ORIGINAL PCA SCRIPT FOR 1ST PAPER)
#write.csv(pgls_residuals_df, "pgls_residuals_phylogeny_corrected_25_phenos_41_accs.csv", row.names = FALSE)

write.csv(
  pgls_residuals_df,
  "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pgls_residuals_phylogeny_corrected_25_phenos_41_accs.csv",
  row.names = FALSE
)

