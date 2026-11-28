# Title: Estimaating effect sizes of life history after accounting for phylogeny 

# Author: Michael Anokye
# Date: 12 December, 2023

# get PCoA scores to correct for phylogenetic relatedness 

# Using blup-adjusted means of 2021-2023 dataset 

# Libraries

# Colors 
library(adegenet)
library(scales)
library(RColorBrewer)
#library(readxl)
library(plyr) # have to load plyr before dplyr (subsequent packages require dplyr), since if plyr loads after dplyr it messes up some dplyr functions
library(tidyverse)
library(car)
#library(xlsx)
#library(Hmisc)
#library(corrplot)
library(ggpubr)
#library(XLConnect)
library(lme4)
library(lmerTest)
library(emmeans)
library(nlme)
library(afex)
library(viridis)
library(igraph)
library(factoextra)
#library(missMDA)
library(RColorBrewer)
library(devtools)
#library(ggbiplot) # have to have devtools loaded and install via install_github("vqv/ggbiplot")
library(psych)
#install.packages("ape")
#install.packages("phytools")
library(ape)
library(dplyr)
#library(tidyr)
library(phytools)
#install.packages("fpc")
#install.packages("scatterplot3d")
#install.packages("FactoClass")
library(fpc)                # cluster.stats
# only for 3D PCA plots
library(scatterplot3d)      # scatterplot3d
library(FactoClass)         # addgrids3d
#library(vegan)
#library(dplyr)
library(rstatix)
library(ggplot2)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

############################################################
# GETTING PHYLOGENETIC PCoA SCORES
############################################################

# read the genetic tree and mutate it into the correct format
# match genetic and phenotypic datasets before calculating cophenetic/ptristic distances


#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")#new tree
genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")


# plot the tree with node labels to check the node number where the tree will be rooted
par(mar=c(0,0,0,0))
plot.phylo(genTree_raw); nodelabels(cex=.5)
# I will root the tree at node 92, which is the split between Psathyrostachys and Dasypyrum
genTree_rooted <- root.phylo(genTree_raw, node = 92)
# have a quick look at the rooted tree
plot.phylo(genTree_rooted)
# looks good

plot(genTree_raw)


# Load the 'raw' phenotypic data (not completely raw; these are fitted values across accessions). The accessions not in the tree would be excluded (see below). Shoot_drybiomass is used as an example trait for starting. The pyhlogenetic tree includes only the accessions which are present in the phenotypic data.# own

library(ggplot2)
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv")#

# filtering
# Remove accessions missing on tree and those having NAs for leaf size traits
# absent in accession-based phylogenetic tree <- c("Hvul_382", "Heuc_90342", "Hbog_90046", "Hchi_972", "Hchi_90118")
# lacking leaf size and grain traits <- c("Hmut_6547", "Hcor_90056", "Hcom_1204", "Hmur_6544")
# also removed c("Hcom_1204")) because Hcom_1204 (a lot of missing data)  
# accessions with NAs were removed from "blup_estimates_all_25_traits.csv" dataset but I will double check here again (sanity check)

exclude.accs <- c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                  "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544")  


dtaPheno_raw.clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% exclude.accs,]

dtaPheno_raw=dtaPheno_raw.clean

# check the accession names in the phenotypic data
unique(dtaPheno_raw$accession)
# ... and in the genetic tree
genTree_rooted$tip.label
# the names have to have the same format, which requires some manual work.
# I created a data frame with phenotypic data in one column and the corresponding
#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")


# remove NAs
accDict <- accDict[which(!is.na(accDict$gene.acc)),]

# remove accessions in phenotype data that are not in genetic data
dtaPheno <- dtaPheno_raw[which(dtaPheno_raw$accession %in% accDict$pheno.acc),]
# rename phenotype accession to have the same names as genetic accession
for(n in 1:nrow(dtaPheno)){
  dtaPheno[n,1] <- accDict[which(dtaPheno[n,1] == accDict$pheno.acc),2]
}
# remove accessions in genetic data that are not in phenotype data
accs_to_keep <- genTree_rooted$tip.label[!genTree_rooted$tip.label %in% unique(dtaPheno$accession)]
genTree <- drop.tip(genTree_rooted ,accs_to_keep)
# check the new tree
plot.phylo(genTree)
# looks good

#####################################################################
# CALCULATING DISTANCES USING PATRISTIC 
#####################################################################

# Calculate patristic distances (pairwise branch length distances) and transpose them into ordination space via PCoA: 
# Note: Patristic distance or cophenetic distance serves similar purpose

pat_dist <- adephylo::distTips(genTree, tips = "all", method = c("patristic"), useC = TRUE)
# make PCoA from the pairwise patristic distances 
res_pcoa <- ape::pcoa(pat_dist)

# Check out the biplot

biplot(res_pcoa, dir.axis1=-1, dir.axis2=-1)


#Check the explained variation (Relative_eig) of each PCo:

res_pcoa$values

# save patristic distances in a matrix and write

pat_dist=as.matrix(pat_dist)
#write.csv(pat_dist, file = "patristic.dist.41accs.csv")# I manually added columns including life_form, and accession names just as in my phenoypic data

#read in processed patristic distance matrix dataset
patristic_dist_acc <- read.csv("../dataset/11b_patristic.dist.41accs.csv")

# perform PCoA (as this uses euclidean distances, this is a PCA;
# I just prefer the cmdscale command over prcomp)
patristic_dist_acc.2 = patristic_dist_acc[,4:44]
res.pcoa <- cmdscale(dist(scale(patristic_dist_acc.2)), eig=TRUE, k=3)#phylo


# create a vector defining cluster membership, i.e. the different ecotypes/life-history
#dtaPheno$ecotype <- as.factor(dtaPheno$ecotype)
#clusters <- as.character(patristic_dist_acc$ecotype)
clusters <- as.character(patristic_dist_acc$life_form)


clusters[clusters=="A"] <- 1
clusters[clusters=="P"] <- 2
clusters <- as.numeric(clusters)

phylo.pca = "PCA using phylogeny edge length"

# create a data frame for plotting

plot.PCA <- data.frame(accession=patristic_dist_acc[,2], # 2 = accession column in patristic_dist_acc data set
                       group=clusters,
                       PCox=res.pcoa$points[,1],
                       PCoy=res.pcoa$points[,2],
                       PCoz=res.pcoa$points[,3])

plot.PCA$col <- 'NA'
plot.PCA$col[which(clusters==1)] <- "#d8b365" # A
plot.PCA$col[which(clusters==2)] <- "#5ab4ac" # P

#write.csv(plot.PCA, file = "pca.phylogeny_new2.csv", row.names = FALSE) # use the three proxy PCoA axis to represent phylogeny 

# 2D plot
#pdf(file = "2021_2023_pca.geno.separated.by.edge.length.2d.pdf", height = 4, width = 5)
plot(plot.PCA[,3],plot.PCA[,4],col=plot.PCA$col,pch=19,
     xlab = paste0("PC1: ",
                   round((100* (res.pcoa$eig [1]/sum(res.pcoa$eig ))),digits = 4),
                   "%"),
     ylab = paste0("PC2: ",
                   round((100* (res.pcoa$eig [2]/sum(res.pcoa$eig ))),digits = 4),
                   "%"),
     main = phylo.pca)
#dev.off()

# 3D plot
#pdf(file = "2021_2023_pca.geno.separated.by.edge.length.3d.pdf")
s3d <- scatterplot3d(plot.PCA[,3:5],color=plot.PCA$col,
                     pch=19, grid=T, box=F, type='h', main = phylo.pca,
                     xlab = paste0("PC1: ",
                                   round((100* (res.pcoa$eig[1]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     ylab = paste0("PC2: ",
                                   round((100* (res.pcoa$eig[2]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     zlab = paste0("PC3: ",
                                   round((100* (res.pcoa$eig[3]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     angle =60)
addgrids3d(plot.PCA[,3:5], grid = c("xy", "xz", "yz"),angle = 60)
#dev.off()

# merge with pcoas (three axes) with phenotypic data

dtaPheno_clean <- dtaPheno_raw %>%
  select(-species.short, -genus, -ecotype, -substrate, -guide)


trait.pred <- merge(
  dtaPheno_clean,
  plot.PCA,
  by = c("accession")
)


# delete unwanted columns
trait.pred <- trait.pred[ , -c(28, 32)]

# rename columns
names(trait.pred)[28:30] <- c("PC1", "PC2", "PC3")

# write annuals and perennials in full
trait.pred$life_form <- ifelse(
  trait.pred$life_form == "A", "Annual",
  ifelse(trait.pred$life_form == "P", "Perennial", trait.pred$life_form)
)

dta_clean <- trait.pred

#write.csv(dta_clean, file = "blup_estimates_all_25_traits_with_pcoa.csv", row.names = FALSE) # use the three proxy PCoA axis to represent phylogeny 


# --- Response matrix: traits ---
Y <- dta_clean[, c("fla","ll","lw","hgt","sb.dw","cd.base","sb.har","sla",
                   "fl.n","fl.c","fl.cnr","dth.ar","fn","spl","rb.har",
                   "grn.n","grn.c","grn.cnr",
                   "seed.length","seed.width","seed.lwr","seed.area",
                   "tgw","seed.circ","hi")]

# --- Covariates: phylogeny ---
phylo <- dta_clean[, c("PC1", "PC2", "PC3")]

# --- Partial RDA residuals (traits corrected for phylogeny) ---

#library(missMDA)
#Y_imp <- imputePCA(Y, ncp = 2)$completeObs
#resid_rda <- resid(lm(Y_imp ~ as.matrix(phylo)))
resid_rda <- resid(lm(as.matrix(Y) ~ as.matrix(phylo)))
Y_corrected <- as.data.frame(resid_rda)
#Y_corrected$life <- dta_clean$ls
Y_corrected$life <- dta_clean$life_form

# --- Custom trait order and labels ---
custom_trait_order <- c(
  "fla","ll","lw","hgt","sb.dw","cd.base","sb.har","sla",
  "fl.n","fl.c","fl.cnr","dth.ar","fn","spl","rb.har",
  "grn.n","grn.c","grn.cnr",
  "seed.length","seed.width","seed.lwr","seed.area","tgw","seed.circ","hi"
)

trait_labels <- c(
  "fla"          = "Flag leaf area",
  "ll"           = "Flag leaf length",
  "lw"           = "Flag leaf width",
  "hgt"          = "Plant height",
  "sb.dw"        = "Dry shoot biomass",
  "cd.base"      = "Culm diameter at base",
  "sb.har"       = "Shoot biomass at harvest",
  "sla"          = "Specific leaf area",
  "fl.n"         = "Flag leaf nitrogen",
  "fl.c"         = "Flag leaf carbon",
  "fl.cnr"       = "Flag leaf C:N ratio",
  "dth.ar"       = "Days to flowering",
  "fn"           = "Floret number",
  "spl"          = "Spike length",
  "rb.har"       = "Reproductive biomass at harvest",
  "grn.n"        = "Grain nitrogen",
  "grn.c"        = "Grain carbon",
  "grn.cnr"      = "Grain C:N ratio",
  "seed.length"  = "Grain length",
  "seed.width"   = "Grain width",
  "seed.lwr"     = "Grain L:W ratio",
  "seed.area"    = "Grain area",
  "tgw"          = "Thousand grain weight",
  "seed.circ"    = "Grain circularity",
  "hi"           = "Harvest index"
)

# --- Compute Cohen's d, R², and descriptive statistics ---
results_list <- lapply(custom_trait_order, function(trait) {
  df <- data.frame(
    lifeform = Y_corrected$life,
    value = Y_corrected[[trait]]
  )
  
  # Descriptive stats
  summary_stats <- df %>%
    group_by(lifeform) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      n = n(),
      se = sd / sqrt(n)
    ) %>%
    mutate(trait = trait)
  
  # Cohen's d
  cd <- cohens_d(
    df,
    formula = value ~ lifeform,
    var.equal = FALSE,
    hedges.correction = TRUE,
    ci = TRUE,
    conf.level = 0.95,
    ci.type = "perc",
    nboot = 1000
  )
  
  # Partial R²
  lm_fit <- lm(value ~ lifeform, data = df)
  r2 <- summary(lm_fit)$r.squared
  
  # Merge descriptive and effect size info
  combined <- data.frame(
    Trait = trait_labels[trait],
    Trait_code = trait,
    Mean_Annual = summary_stats$mean[summary_stats$lifeform == "Annual"],
    SD_Annual = summary_stats$sd[summary_stats$lifeform == "Annual"],
    N_Annual = summary_stats$n[summary_stats$lifeform == "Annual"],
    Mean_Perennial = summary_stats$mean[summary_stats$lifeform == "Perennial"],
    SD_Perennial = summary_stats$sd[summary_stats$lifeform == "Perennial"],
    N_Perennial = summary_stats$n[summary_stats$lifeform == "Perennial"],
    Effect_size_d = cd$effsize,
    CI_low = cd$conf.low,
    CI_high = cd$conf.high,
    R2 = r2,
    R2_percent = r2 * 100
  )
  
  # Significance annotation
  combined$Significance <- case_when(
    cd$conf.low > 0 & cd$conf.low > 0.5 ~ "***",
    cd$conf.low > 0 & cd$conf.low > 0.2 ~ "**",
    cd$conf.low > 0 ~ "*",
    cd$conf.high < 0 & cd$conf.high < -0.5 ~ "***",
    cd$conf.high < 0 & cd$conf.high < -0.2 ~ "**",
    cd$conf.high < 0 ~ "*",
    TRUE ~ ""
  )
  
  # Direction of effect
  combined$Direction <- ifelse(cd$effsize > 0, "Annual > Perennial", "Perennial > Annual")
  
  return(combined)
})

# --- Combine and order ---
results_df <- bind_rows(results_list) %>%
  arrange(match(Trait_code, custom_trait_order))

# --- Save detailed results table ---
#write.csv(results_df, "Trait_effect_sizes_detailed.csv", row.names = FALSE)

# --- Forest plot: Cohen's d (with significance) ---
p <- ggplot(results_df, aes(x = Effect_size_d, y = reorder(Trait, Effect_size_d))) +
  geom_point(aes(size = R2_percent), color = "#e41a1c") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.25, color = "#e41a1c") +
  geom_text(aes(label = Significance, x = CI_high + 0.15), size = 5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(
    x = "Cohen's d (Annual vs Perennial, corrected for phylogeny)",
    y = "Trait",
    size = "Partial R² (%)",
    title = "Effect sizes of life history after correcting for phylogeny"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(size = 10))

print(p)

# --- Save plots ---
#ggsave("Effect_sizes_phylo_corrected.pdf", p, width = 10, height = 10, units = "in")
#ggsave("Effect_sizes_phylo_corrected.jpeg", p, width = 10, height = 10, units = "in", dpi = 300)


# --- Forest plot: Cohen's d (with significance and color coding) ---

# Assign color by direction (Annual > Perennial vs Perennial > Annual)
results_df <- results_df %>%
  mutate(
    color_group = ifelse(Effect_size_d > 0, "Annual", "Perennial"),
    color_group = factor(color_group, levels = c("Annual", "Perennial"))
  )

# Define your custom colors
trait_colors <- c("Annual" = "#d8b365", "Perennial" = "#5ab4ac")

# Plot
p <- ggplot(results_df, aes(x = Effect_size_d, y = reorder(Trait, Effect_size_d))) +
  geom_point(aes(size = R2_percent, color = color_group)) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high, color = color_group), height = 0.25) +
  geom_text(aes(label = Significance, x = CI_high + 0.15), size = 5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = trait_colors, name = "Higher in") +
  labs(
    x = "Cohen's d (Annual vs Perennial, corrected for phylogeny)",
    y = "Trait",
    size = "Partial R² (%)",
    title = "Effect sizes of life history after correcting for phylogeny"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

print(p)

# --- Save plots ---
ggsave("../dataset/Fig4.pdf", p, width = 10, height = 10, units = "in")
#ggsave("Effect_sizes_phylo_corrected_colored2.jpeg", p, width = 10, height = 10, units = "in", dpi = 300)

# --- Create a Word table (ranked by R², landscape) ---

# Load libraries
library(flextable)
library(officer)
library(dplyr)

# Sort by descending R²
results_df <- results_df %>%
  arrange(desc(R2_percent))

# Define units (add or edit as needed)
trait_units <- c(
  "Flag leaf area" = "cm²",
  "Flag leaf length" = "cm",
  "Flag leaf width" = "cm",
  "Plant height" = "cm",
  "Dry shoot biomass" = "g",
  "Culm diameter at base" = "mm",
  "Shoot biomass at harvest" = "g",
  "Specific leaf area" = "cm² g⁻¹",
  "Flag leaf nitrogen" = "%",
  "Flag leaf carbon" = "%",
  "Flag leaf C:N ratio" = "",
  "Days to flowering" = "days",
  "Floret number" = "count",
  "Spike length" = "cm",
  "Reproductive biomass at harvest" = "g",
  "Grain nitrogen" = "%",
  "Grain carbon" = "%",
  "Grain C:N ratio" = "",
  "Grain length" = "mm",
  "Grain width" = "mm",
  "Grain L:W ratio" = "",
  "Grain area" = "mm²",
  "Thousand grain weight" = "g",
  "Grain circularity" = "",
  "Harvest index" = ""
)

# --- Merge units and format fields (use SD instead of SE) ---
results_df <- results_df %>%
  mutate(
    Units = trait_units[Trait],
    Mean_Annual_SD = paste0(
      sprintf("%.2f", Mean_Annual), " ± ", sprintf("%.2f", SD_Annual)
    ),
    Mean_Perennial_SD = paste0(
      sprintf("%.2f", Mean_Perennial), " ± ", sprintf("%.2f", SD_Perennial)
    ),
    Effect_CI = paste0(
      sprintf("%.2f", Effect_size_d), " [",
      sprintf("%.2f", CI_low), ", ", sprintf("%.2f", CI_high), "]"
    ),
    R2_fmt = sprintf("%.1f", R2_percent)
  ) %>%
  select(
    Trait,
    Units,
    Mean_Annual_SD,
    Mean_Perennial_SD,
    Effect_CI,
    Significance,
    R2_fmt,
    Direction
  ) %>%
  rename(
    "Trait" = Trait,
    "Units" = Units,
    "Mean (Annual ± SD)" = Mean_Annual_SD,
    "Mean (Perennial ± SD)" = Mean_Perennial_SD,
    "Effect size (Cohen’s d [95% CI])" = Effect_CI,
    "Significance" = Significance,
    "Partial R² (%)" = R2_fmt,
    "Direction" = Direction
  )

# --- Create flextable ---
ft <- flextable(results_df) %>%
  autofit() %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = "Trait", align = "left", part = "all") %>%
  set_table_properties(width = 1, layout = "autofit") %>%
  bold(part = "header") %>%
  fontsize(size = 10, part = "body") %>%
  fontsize(size = 11, part = "header") %>%
  color(i = ~ Direction == "Annual > Perennial", color = "#d8b365") %>%
  color(i = ~ Direction == "Perennial > Annual", color = "#5ab4ac")

# --- Export to Word in landscape orientation ---
doc <- read_docx() %>%
  body_add_par("Table X. Comparison of traits between annual and perennial accessions after correcting for phylogeny.", style = "heading 1") %>%
  body_add_par("Traits are ranked by descending partial R². Means are presented as mean ± standard deviation (SD). Effect sizes are given as Cohen’s d with 95% confidence intervals; positive values indicate higher mean values in annuals.", style = "Normal") %>%
  body_add_flextable(ft) %>%
  body_end_section_landscape()

#print(doc, target = "Trait_effect_sizes_main_table_landscape3_final.docx")
print(doc, target = "../dataset/TableS6.docx")


#message("Word table saved as 'Trait_effect_sizes_main_table_landscape.docx' (landscape, sorted by R², showing mean ± SD)")
#message("Word table saved as 'TableS6.docx' (landscape, sorted by R², showing mean ± SD)")



# 