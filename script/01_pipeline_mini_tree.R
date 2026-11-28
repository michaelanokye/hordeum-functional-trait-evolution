
# Title: Prunning accession-based phylogenetic tree (from Hellwig et al., 2025) to retain accessions included in my study

# Author: Michael Anokye
# Date: 13 December 2023

# -------------------------------
# Load libraries
# -------------------------------
library(ape)
library(dplyr)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()
# -------------------------------
# Load phylogenetic tree
# -------------------------------
#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")
#file.exists("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")

genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")

# Root the tree (adjust node if necessary)
genTree_rooted <- root(genTree_raw, node = 92)  

#dev.list() # to check if pdf open
#while (!is.null(dev.list())) dev.off()# force close

pdf("../dataset/big-tree.pdf",width = 12, height = 12)

plot.phylo(genTree_rooted, cex = 0.5) # the big tree

dev.off()

# -------------------------------
# Load and clean phenotypic data
# -------------------------------

dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/00_all_traits_data_2021_to_2023.csv") %>%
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
                "Days_to_flowering" = dth_after_repotting,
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
# lacking leaf size and grain traits <- c("Hmut_6547", "Hcor_90056", "Hcom_1204", "Hmur_6544")
# note: accessions ("Hcor_90056", "Hmut_6547", "Hmur_6544") were removed from the "blup_estimates_all_25_traits.csv" dataset but will double check here again (sanity check)
# also removed c("Hvul_382", "Hcom_1204")) because Hcom_1204 (a lot of missing data) and Hvul_382 (never used because of absence from tree) 
# accessions with one season data ("Hros_6891","Hros_6892","Hros_90391","Hpat_6565","Hmut_6546","Hmur_6849", "Hfle_7290", "Hpat_90365")

missing.traits <- c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                    "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544",
                    "Hros_6891","Hros_6892","Hros_90391","Hpat_6565","Hmut_6546","Hmur_6849", "Hfle_7290", "Hpat_90365")
dtaPheno_clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits, ]


# -------------------------------
# Match genetic and phenotypic data
# -------------------------------
#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")# pheno-gene_dictionary_new.csv is saved under dataset in assay
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")

accDict <- accDict[!is.na(accDict$gene.acc),] # remove NAs

# Filter phenotypic data
dtaPheno <- dtaPheno_clean[dtaPheno_clean$accession %in% accDict$pheno.acc,]


# Rename phenotypic accession to match genetic accession
dtaPheno$accession <- sapply(dtaPheno$accession, function(x) accDict$gene.acc[accDict$pheno.acc==x])

# Prune tree to match phenotypic data
accs_to_keep <- genTree_rooted$tip.label[genTree_rooted$tip.label %in% dtaPheno$accession]
genTree <- drop.tip(genTree_rooted, setdiff(genTree_rooted$tip.label, accs_to_keep))


pdf("../dataset/FigS1a.pdf",width = 12, height = 12)

plot.phylo(genTree, cex=0.5) # mini tree

dev.off()





