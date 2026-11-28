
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

setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()


# -------------------------------
# Load phylogenetic tree
# -------------------------------
#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")
genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")


# Root the tree (adjust node if necessary)
genTree_rooted <- root(genTree_raw, node = 92)  
plot.phylo(genTree_rooted, cex = 0.5)

# -------------------------------
# Load and clean phenotypic data
# -------------------------------
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv") %>%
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
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")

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

#Run PCA on Corrected Traits
pca_input <- pgls_residuals_df %>%
  dplyr::select(Flag_leaf_area, Flag_leaf_length, Flag_leaf_width, Plant_height, Dry_shoot_biomass,
                Culm_diameter_at_base, Shoot_biomass_at_harvest, Specific_leaf_area, Flag_leaf_nitrogen,
                Flag_leaf_carbon, Flag_leaf_CN_ratio, Days_to_flowering, Floret_number, Spike_length,
                Reproductive_biomass_at_harvest, Grain_nitrogen, Grain_carbon, Grain_CN_ratio, Grain_length,
                Grain_width, Grain_LW_ratio, Grain_area, Thousand_grain_weight, Grain_circularity, Harvest_index)

pca_phylo <- prcomp(pca_input, scale. = TRUE)

summary(pca_phylo)


library(factoextra)

get_eigenvalue(pca_phylo) # Eigenvalues for PCs
fviz_eig(pca_phylo, addlabels = TRUE) # Scree plot
fviz_pca_var(pca_phylo, col.var = "black") # correlation circle
fviz_pca_var(pca_phylo, #this allows to specify dimensions to plot
             col.var = "black", 
             axes = c(1, 3))  # Plots PC1 vs PC3

fviz_cos2(pca_phylo, choice = "var", axes = 1:2) # Cos2, quality of representation
fviz_cos2(pca_phylo, choice = "var", axes = 1) # Cos2, quality of representation
fviz_cos2(pca_phylo, choice = "var", axes = 2) # Cos2, quality of representation
fviz_cos2(pca_phylo, choice = "var", axes = 3) # Cos2, quality of representation
fviz_contrib(pca_phylo, choice = "var", axes = 1, top = 10) # Contributions of variables to PC1
fviz_contrib(pca_phylo, choice = "var", axes = 2, top = 10) # Contributions of variables to PC2
fviz_contrib(pca_phylo, choice = "var", axes = 3, top = 10) # Contributions of variables to PC3

fviz_contrib(pca_phylo, choice = "ind", axes = 1, top = 10) # Contributions of individuals to PC1
fviz_contrib(pca_phylo, choice = "ind", axes = 2, top = 10) # Contributions of individuals to PC2
fviz_contrib(pca_phylo, choice = "ind", axes = 3, top = 10) # Contributions of individuals to PC3

pca_phylo.loadings <- pca_phylo$rotation # PC loadings from each variable
sqrt(1/nrow(pca_phylo$rotation)) # to determine the threshold above which is considered a "strong" loading
pca_phylo$rotation[,1] <- -pca_phylo$rotation[,1] # change the direction of PC1 
pca_phylo$x[,1] <- -pca_phylo$x[,1]

#flip for PC2/PC3 if needed
pca_phylo$rotation[,2] <- -pca_phylo$rotation[,2] # change the direction of PC2 
pca_phylo$x[,2] <- -pca_phylo$x[,2]

# PC3
#pca_phylo$rotation[,3] <- -pca_phylo$rotation[,3] # change the direction of PC3
#pca_phylo$x[,3] <- -pca_phylo$x[,3]



#Create PCA Scores + Life Form
pca_scores <- as.data.frame(pca_phylo$x)

pca_scores$accession <- pgls_residuals_df$accession
pca_scores$life_form <- pgls_residuals_df$life_form
pca_scores$guide <- pgls_residuals_df$guide


# -------------------------------
# Recode guide categories
# -------------------------------
pca_scores$guide_group <- dplyr::case_when(
  pca_scores$guide == "Cultivated" ~ "Cultivated barley",
  pca_scores$guide == "Wild" ~ "Wild barley",
  pca_scores$guide == "AnnHord" ~ "Annual Hordeum",
  pca_scores$guide == "PerHord" ~ "Perennial Hordeum",
  TRUE ~ NA_character_
)

# Define color palette

guide_colors <- c(
  "Cultivated barley" = "#d8b365", 
  "Wild barley" = "#d8b365", 
  "Annual Hordeum" = "#d8b365", 
  "Perennial Hordeum" = "#5ab4ac"
)



#rename guide categories
pca_scores$Guide <- factor(pca_scores$guide, 
                           levels = c("Cultivated", "Wild", "AnnHord", "PerHord"),
                           labels = c("Cultivated barley", "Wild barley", "Annual Hordeum", "Perennial Hordeum"))

#Prepare PCA % Variance Labels
pc1_var <- round(summary(pca_phylo)$importance[2,1] * 100, 1)
pc2_var <- round(summary(pca_phylo)$importance[2,2] * 100, 1)


#PCA Plot with Manual Shapes & Colors

library(ggplot2)
library(ggpubr) # for theme_classic2

pca.guide <- ggplot(pca_scores, aes(x = PC1, y = PC2, shape = Guide, fill = Guide, color = Guide)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray", size = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray", size = 0.5) +
  geom_point(size = 3, color = "black") +  # Black border for contrast
  scale_shape_manual(name = "Guide", values = c(21, 22, 23, 24)) + # Unique shapes
  scale_fill_manual(name = "Guide", values = guide_colors) +       # Fill color
  scale_color_manual(name = "Guide", values = guide_colors) +      # Border color
  labs(x = paste0("PC1 (", pc1_var, "%)"), 
       y = paste0("PC2 (", pc2_var, "%)"),
       title = "") +
  scale_x_continuous(limits = c(-6, 10), breaks = seq(-6, 10, 2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-6, 6), breaks = seq(-6, 6, 2), expand = c(0, 0)) +
  #theme_classic2(base_size = 18) +
  theme_classic2() 
  #theme(legend.position = "top")  # Optional: move legend to top

print(pca.guide)

# Save High-Resolution Guide Plot
#ggsave("pca_guide.png", pca.guide, dpi = 600, width = 8, height = 6, units = "in")
#ggsave("pca_guide.pdf", pca.guide, dpi = 600, width = 8, height = 6, units = "in")


# Extract PCA loadings for traits
loadings <- as.data.frame(pca_phylo$rotation[, 1:2])  # PC1 and PC2
loadings$all_phenos <- rownames(loadings)                # Add all_phenos names


# Optionally Scale Arrows
arrow_multiplier <- 3  # adjust for visibility
loadings$PC1_scaled <- loadings$PC1 * arrow_multiplier
loadings$PC2_scaled <- loadings$PC2 * arrow_multiplier

#Plot all_phenoss as Arrows
library(ggplot2)
library(grid)  # for unit()

# Variable plot
pca.varplot=ggplot(loadings, aes(x = 0, y = 0)) +
  geom_segment(aes(xend = PC1_scaled, yend = PC2_scaled),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "darkred", size = 1) +
  geom_text(aes(x = PC1_scaled * 1.1, y = PC2_scaled * 1.1, label = all_phenos),
            color = "black", size = 5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
  xlab(paste0("PC1 (", round(summary(pca_phylo)$importance[2,1]*100,1), "%)")) +
  ylab(paste0("PC2 (", round(summary(pca_phylo)$importance[2,2]*100,1), "%)")) +
  scale_x_continuous(limits = c(-3, 2), breaks = seq(-3, 2, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-3, 2), breaks = seq(-3, 2, 1), expand = c(0, 0)) +
  #theme_classic(base_size = 16) +
  theme_classic() +
  coord_fixed()  # keep aspect ratio 1:1

print(pca.varplot)


# alternative (preferred)
library(plyr) 
library(tidyverse)
library(Hmisc)
library(ggpubr)
library(factoextra)
library(RColorBrewer)
library(devtools)
library(ggbiplot) # need devtools loaded. Install via install_github("vqv/ggbiplot")
library(psych)
#library(missMDA)

pca.varplot2 <- ggbiplot(pca_phylo, circle=F, alpha=0, varname.adjust=1.2, #1.2
                          varname.color="darkblue", arrow.color="black", circle.color="gray20")+
  geom_hline(yintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  geom_vline(xintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  scale_x_continuous(limits=c(-3, 5), breaks=seq(-3, 5, 1), expand=c(0, 0))+
  scale_y_continuous(limits=c(-3, 3), breaks=seq(-3, 3, 1), expand=c(0, 0))+ 
  labs(x="PC1 (40.5)", y="PC2 (20.4%)")+ #title="Variables"
  #theme_classic2(base_size = 18)
  theme_classic2()

pca.varplot2


# saving plot

# Load ggpubr for arranging plots
library(ggpubr)

# Arrange the variable and guide plots side by side with a shared legend below
pca_combined_plot <- ggarrange(pca.varplot2, pca.guide, #pca.varplot
                               labels = c("(a)", "(b)"), # Label plots for clarity
                               ncol = 2, nrow = 1,  # Arrange in 1 row, 2 columns
                               align = "hv", # Align both horizontally and vertically
                               common.legend = TRUE, legend = "bottom") # Shared legend below


# Display the combined plot

print(pca_combined_plot)

# Save the combined plot as a high-resolution png
# ggsave("pca_combined_phylo_corrected_25_phenos_41_accs.png", pca_combined_plot, dpi = 600, width = 12, height = 6, units = "in")

# Save the combined plot as a high-resolution PDF
# ggsave("pca_combined_phylo_corrected_25_phenos_41_accs.pdf", pca_combined_plot, width = 12, height = 6, units = "in")


# Means of life history performance across PCs

# Load Required Libraries
library(ggplot2)
library(tidyverse)
library(agricolae)
library(ggpubr)
library(dplyr)

# Read data
data <- pca_scores

# Rename columns
colnames(data)[30] <- "group"  # Replace 'guide' with 'group'
colnames(data)[27] <- "color"  # Replace 'life history' with 'color'

# Define guide order
guide_order <- c("Cultivated barley", "Wild barley", "Annual Hordeum", "Perennial Hordeum")
data$group <- factor(data$group, levels = guide_order)

# Ensure factors are correctly set
data$group <- factor(data$group)
data$color <- factor(data$color)

# Function to Perform ANOVA and Generate Plots
generate_pc_plot <- function(data, pc_column, y_label) {
  # ANOVA Model
  model <- aov(reformulate("group", response = pc_column), data = data)
  
  # LSD Test for significance
  out <- LSD.test(model, "group", p.adj = "none")
  
  # Extract significance groups
  sig <- out$groups
  sig$group <- row.names(sig)
  sig <- sig[, c("group", "groups")]  # Keep only group and significance letter
  
  # Calculate maximum PC value for each group
  max_values <- data %>%
    group_by(group) %>%
    summarise(max_PC = max(.data[[pc_column]], na.rm = TRUE))
  
  # Merge max values with significance letters
  sig <- merge(sig, max_values, by = "group")
  
  # Adjust y position to place letters above the violin plot
  sig$label_position <- sig$max_PC + 1.5  # Adjust as needed
  
  # Generate plot
  plot <- ggplot(data, aes(x = group, y = .data[[pc_column]], color = group, fill = group)) +
    theme_classic() +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.1, fill = "white") +
    scale_color_manual(values = c("gray5", "gray5", "gray5", "gray5")) +
    scale_fill_manual(values = c("#d8b365", "#d8b365", "#d8b365", "#5ab4ac")) +
    xlab("") +  # Remove x-axis title
    ylab(y_label) +
    theme(axis.text.x = element_text(size = 13, angle = 90, hjust = 1, vjust = 0.5),  # Rotate labels 90 degrees
          axis.text.y = element_text(size = 13),
          axis.title.x = element_text(size = 13),
          axis.title.y = element_text(size = 13)) +
    theme(legend.position = "none") +  # Remove legend
    geom_text(data = sig, aes(x = group, y = label_position, label = groups),
              size = 6, color = "black", fontface = "bold")
  
  return(plot)
}

# Generate Plots for PC1, PC2, and PC3
fig1a <- generate_pc_plot(data, "PC1", "PC1")
fig1b <- generate_pc_plot(data, "PC2", "PC2")
fig1c <- generate_pc_plot(data, "PC3", "PC3")

# Arrange all three plots in one row (1x3)
final_plot <- ggarrange(fig1a, fig1b, fig1c, ncol = 3, nrow = 1)

# Display final plot
print(final_plot)

# Save final plot as high-resolution png
#ggsave("PC1_PC2_PC3_significance_plot_25_phenos_41_accs.png", final_plot, dpi = 600, width = 16, height = 6, units = "in")

# Save final plot as a PDF
#pdf("PC1_PC2_PC3_significance_plot_25_phenos_41_accs.pdf", width = 16, height = 6)
print(final_plot)
#dev.off()

# Save final plot as a PDF

library(ggpubr)

fig1a <- fig1a +
  scale_x_discrete(labels = c(
    Cultivated = "Cultivated barley",
    Wild = "Wild barley",
    AnnHord = expression("Annual " * italic("Hordeum")),
    PerHord = expression("Perennial " * italic("Hordeum"))
  ))

fig1b <- fig1b +
  scale_x_discrete(labels = c(
    Cultivated = "Cultivated barley",
    Wild = "Wild barley",
    AnnHord = expression("Annual " * italic("Hordeum")),
    PerHord = expression("Perennial " * italic("Hordeum"))
  ))

fig1c <- fig1c +
  scale_x_discrete(labels = c(
    Cultivated = "Cultivated barley",
    Wild = "Wild barley",
    AnnHord = expression("Annual " * italic("Hordeum")),
    PerHord = expression("Perennial " * italic("Hordeum"))
  ))


# Top row (2 plots)
top_row <- ggarrange(
  pca.varplot2, pca.guide,
  ncol = 2,
  labels = c("(a)", "(b)"),
  widths = c(12, 12),
  align = "hv"
)

# Bottom row (3 plots)
bottom_row <- ggarrange(
  fig1a, fig1b, fig1c,
  ncol = 3,
  labels = c("(c)", "(d)", "(e)"),
  align = "hv"
)

# Combine into final layout
combined_plot <- ggarrange(
  top_row, bottom_row,
  nrow = 2,
  align = "hv"
)

print(combined_plot)

ggsave(
  filename = "../dataset/FigS3a-e.pdf",
  plot = combined_plot,
  width = 30, height = 25,   
  units = "cm",
  device = cairo_pdf
)


#heatmap

library(ggplot2)
library(dplyr)
library(factoextra)
library(corrplot)
library(pheatmap)


# Extract PCA loadings (rotation values)
loadings <- pca_phylo$rotation[, 1:3]  # Keep PC1 to PC3

# Define a refined color scale for better visibility
custom_col <- colorRampPalette(c("darkblue", "white", "darkred"))(200)  # High contrast

# ---- Save Heatmap as PDF ----

#if pdf is not showing, go to session, restart and plot again. However, remember to load libraries again
#pdf("PCA_loadings_heatmap_25_phenos_41_accs.pdf", width = 5, height = 5)  # High-res PDF
pdf("../dataset/FigS3f.pdf", width = 5, height = 6)  
pheatmap(loadings, 
         cluster_rows = FALSE, cluster_cols = FALSE, 
         color = custom_col,  
         display_numbers = TRUE,
         fontsize = 12,  
         main = "")
dev.off()  # Close PDF output

dev.list() # to check if pdf open
while (!is.null(dev.list())) dev.off()# force close
