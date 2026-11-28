
# Title: PCA using blup-adjusted means of 2021 to 2023 data (annual vs. perennial comparative analysis)

# Author: Michael Anokye
# Date: 13 July 2023


rm(list=ls(all=TRUE)) #Removes all variables in the global environment

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

#Sys.time() # prints out the time and date you ran the code
#Version info & packages ####
#version$version.string # R version
#RStudio.Version()$version # R studio version

# load libraries

# install.packages("missMDA")
# install.packages("here")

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


# File upload ####

# DATA FILTERING 
 
merge.acc.all <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv") %>% 
  dplyr::select(accession, species.short, guide, life_form, ecotype,
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,  
                dth.ar,fn,spl,rb.har,
                grn.n, grn.c, grn.cnr,seed.length, 
                seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)


# Remove accessions having NAs for individual traits

# note: accessions ("Hcor_90056", "Hmut_6547", "Hmur_6544") were removed from the "blup_estimates_all_25_traits.csv" dataset 
# also removed c("Hvul_382", "Hcom_1204")) because Hcom_1204 (a lot of missing data) and Hvul_382 (never used because of absence from tree) 

# double check if these accessions are removed from "blup_estimates_all_25_traits.csv" dataset (sanity check)
merge.acc.all <- merge.acc.all %>%
  dplyr::filter(!accession %in% c("Hcor_90056", "Hmut_6547", "Hmur_6544", "Hvul_382", "Hcom_1204"))  



a <- merge.acc.all %>% dplyr::select(fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,  
                                     dth.ar,fn,spl,rb.har,
                                       grn.n, grn.c, grn.cnr, seed.length, 
                                       seed.width, seed.lwr, seed.area, tgw, seed.circ, hi)


colnames(a) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                 "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                 "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                 "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                 "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                 "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")

#estim_ncpPCA(a, scale=T) # estimates # of dimensions needed in the next imputation step (ncp)#invalid without NAs in dataset, thus error message shows. move to next line of code
#a1 <- imputePCA(as.data.frame(a), ncp=3, scale=T) # new df with imputed values in place of NAs
#a.pca <- prcomp(a1$completeObs, scale=T)#use this if NAs were estimated. if not move to next line of code because error message will show
#a.pca <- prcomp(a1, scale=T)#use there was no NAs
a.pca <- prcomp(a, scale=T)#use there was no NAs
get_eigenvalue(a.pca) # Eigenvalues for PCs
fviz_eig(a.pca, addlabels = TRUE) # Scree plot
fviz_pca_var(a.pca, col.var = "black") # correlation circle
fviz_pca_var(a.pca, #this allows to specify demensions to plot
             col.var = "black", 
             axes = c(1, 3))  # Plots PC1 vs PC3

# checking variation explained by traits and individual accessions

fviz_cos2(a.pca, choice = "var", axes = 1:2) # Cos2, quality of representation
fviz_cos2(a.pca, choice = "var", axes = 1) # Cos2, quality of representation
fviz_cos2(a.pca, choice = "var", axes = 2) # Cos2, quality of representation
fviz_cos2(a.pca, choice = "var", axes = 3) # Cos2, quality of representation
fviz_contrib(a.pca, choice = "var", axes = 1, top = 10) # Contributions of variables to PC1
fviz_contrib(a.pca, choice = "var", axes = 2, top = 10) # Contributions of variables to PC2
fviz_contrib(a.pca, choice = "var", axes = 3, top = 10) # Contributions of variables to PC3

fviz_contrib(a.pca, choice = "ind", axes = 1, top = 10) # Contributions of individuals to PC1
fviz_contrib(a.pca, choice = "ind", axes = 2, top = 10) # Contributions of individuals to PC2
fviz_contrib(a.pca, choice = "ind", axes = 3, top = 10) # Contributions of individuals to PC3

a.pca.loadings <- a.pca$rotation # PC loadings from each variable
sqrt(1/nrow(a.pca$rotation)) # to determine the threshold above which is considered a "strong" loading

a.pca$rotation[,1] <- -a.pca$rotation[,1] # change the direction of PC1 
a.pca$x[,1] <- -a.pca$x[,1]# flip accessions (if necessary to match trait rotations)

a.pca$rotation[,2] <- -a.pca$rotation[,2] # change the direction of PC2 
a.pca$x[,2] <- -a.pca$x[,2]#flip accessions (if necessary to match trait rotations)


a.pca$rotation[,3] <- -a.pca$rotation[,3] # change the direction of PC3
a.pca$x[,3] <- -a.pca$x[,3]#flip accessions (if necessary to match trait rotations)


#write.csv(a.pca.loadings, file = "pca.variable.loadings.vegetative.reproductive.blups.csv")

# Vairables plot from ggbiplot
# ggbiplot2 is the code modified to allow changes in variable and arrow attributes
# there is a separate R script for the new ggbiplot2 function, since its' very lengthy
# use ggbiplot() for original code

a.pca.varplot <- ggbiplot(a.pca, circle=F, alpha=0, varname.adjust=1.2, #1.2
                          varname.color="darkblue", arrow.color="black", circle.color="gray20")+
  geom_hline(yintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  geom_vline(xintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  #scale_x_continuous(limits=c(-2, 3), breaks=seq(-2, 3, 1), expand=c(0, 0))+
  #scale_y_continuous(limits=c(-2, 3), breaks=seq(-2, 3, 1), expand=c(0, 0))+ 
  scale_x_continuous(limits=c(-6, 10), breaks=seq(-6, 10, 2), expand=c(0, 0))+
  scale_y_continuous(limits=c(-6, 6), breaks=seq(-6, 6, 2), expand=c(0, 0))+
  labs(x="PC1 (38.5%)", y="PC2 (20.5%)")+ 
  theme_classic2() # base_size = 18

a.pca.varplot


# Make figures with ggplot
a.pca.df <- as.data.frame(a.pca$x)
# add categories to df
a.pca.df$life_form <- merge.acc.all$life_form
a.pca.df$guide <- merge.acc.all$guide
a.pca.df$genus <- merge.acc.all$genus
a.pca.df$species.short <- merge.acc.all$species.short
#a.pca.df$accession <- merge.acc.all$accession
#a.pca.df$ecotype <- merge.acc.all$ecotype

#write.csv(a.pca.df, file = "25_traits_pc1__pc2.csv")


# Colored by lifespan
a.pca.lifespan <- ggplot(data=a.pca.df, aes(x=PC1, y=PC2, shape=guide, fill=life_form, color=life_form))+  
  geom_hline(yintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  geom_vline(xintercept=0, linetype="dashed",
             color = "gray", size=0.5)+
  geom_point(size=2.5, color="black")+
  scale_shape_manual(name = "guide", #here was Genus
                     labels = c("AnnHord","Cultivated", "PerHord", "Wild"),
                     values = c(21, 22, 23, 24))+ #shape numbers (21,22,24)
  scale_fill_manual(name = "Life span",
                    labels = c("Annual", "Perennial"),
                    values = c("#d8b365", "#5ab4ac"))+# previous color "brown3", "cornflowerblue"
  scale_colour_manual(name = "Life span",
                      labels = c("Annual", "Perennial"),
                      values = c("#d8b365", "#5ab4ac"))+
  #stat_ellipse(data=a.pca.df, aes(x=PC1, y=PC2, group=lifespan, color=lifespan), level=0.95)+
  labs(x="PC1 (38.5%)", y="PC2 (20.5%)")+ #title="Life span"
  #scale_x_continuous(limits=c(-6, 10), breaks=seq(-8, 10, 2), expand=c(0, 0))+
  #scale_y_continuous(limits=c(-6, 8), breaks=seq(-8, 8, 2), expand=c(0, 0))+
  scale_x_continuous(limits=c(-6, 10), breaks=seq(-6, 10, 2), expand=c(0, 0))+
  scale_y_continuous(limits=c(-6, 6), breaks=seq(-6, 6, 2), expand=c(0, 0))+
  theme_classic2()+
  guides(shape = F)
a.pca.lifespan


# Colored by guide

guide_order <- c("Cultivated","Wild","AnnHord","PerHord")
a.pca.df$guide <- factor(a.pca.df$guide, levels = guide_order)

a.pca.guide <- ggplot(
  data = a.pca.df,
  aes(x = PC1, y = PC2, shape = guide, fill = guide, color = guide)
) +
  
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "gray", size = 0.5) +
  
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "gray", size = 0.5) +
  
  geom_point(size = 4) +
  
  scale_shape_manual(
    name = "guide",
    labels = c(
      Cultivated = "Cultivated barley",
      Wild = "Wild barley",
      AnnHord = expression("Annual " * italic("Hordeum")),
      PerHord = expression("Perennial " * italic("Hordeum"))
    ),
    values = c(21, 22, 23, 24)
  ) +
  
  scale_fill_manual(
    name = "guide",
    labels = c(
      Cultivated = "Cultivated barley",
      Wild = "Wild barley",
      AnnHord = expression("Annual " * italic("Hordeum")),
      PerHord = expression("Perennial " * italic("Hordeum"))
    ),
    values = c("#d8b365", "#d8b365", "#d8b365", "#5ab4ac")
  ) +
  
  scale_color_manual(
    name = "guide",
    labels = c(
      Cultivated = "Cultivated barley",
      Wild = "Wild barley",
      AnnHord = expression("Annual " * italic("Hordeum")),
      PerHord = expression("Perennial " * italic("Hordeum"))
    ),
    values = c("#d8b365", "#d8b365", "#d8b365", "#5ab4ac")
  ) +
  
  labs(x = "PC1 (38.5%)", y = "PC2 (20.5)") +
  
  scale_x_continuous(
    limits = c(-6, 10),
    breaks = seq(-6, 10, 2),
    expand = c(0, 0)
  ) +
  
  scale_y_continuous(
    limits = c(-6, 6),
    breaks = seq(-6, 10, 2),
    expand = c(0, 0)
  ) +
  
  theme_classic2() # base_size = 18


a.pca.guide

# PCA PANELS ####

# Panel for Figure 1
#pdf(file = paste("pca.seed.growth.comb.pdf"))
ggpubr::ggarrange(a.pca.varplot, a.pca.guide, nrow=1, ncol=2, widths=c(5,5), heights=2,
                  legend="bottom", labels=c("A","B"), common.legend=T)#, align = "hv"
#labels=c("A  Variables","B  Guide")
#dev.off()

#alternative 
pca_plot <-
  ggpubr::ggarrange(
    a.pca.varplot,a.pca.guide,
    align = "hv", 
    legend = "bottom",labels=c("A","B"),#"A Variables","B Guide"
    common.legend = TRUE,
    nrow = 1, ncol=2)

print(pca_plot)


# Means of life history performance across PCs

# Load Required Libraries
library(ggplot2)
library(tidyverse)
library(agricolae)
library(ggpubr)
library(dplyr)


data <- a.pca.df

# Rename columns
colnames(data)[27] <- "group"  # Replace 'guide' with 'group'
colnames(data)[26] <- "color"  # Replace 'life history' with 'color'

# Define guide order
guide_order <- c("Cultivated", "Wild", "AnnHord", "PerHord")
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
  a.pca.varplot, a.pca.guide,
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
  filename = "../dataset/Fig2a-e.pdf",
  plot = combined_plot,
  width = 30, height = 25,   
  units = "cm",
  device = cairo_pdf
)

#############################################################################################################


# visualizing loading's in a heatmap

library(ggplot2)
library(dplyr)
library(factoextra)
library(corrplot)
library(pheatmap)

# Extract PCA loadings (rotation values)
loadings <- a.pca$rotation[, 1:3]
# Define a refined color scale for better visibility
custom_col <- colorRampPalette(c("darkblue", "white", "darkred"))(200)

pdf("../dataset/FigS2.PCA.pdf", width = 5, height = 6)

pheatmap(
  loadings,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = custom_col,
  display_numbers = TRUE,
  fontsize = 10,
  main = ""
)

dev.off()

#dev.list() # to check if pdf open
#while (!is.null(dev.list())) dev.off()# force close
