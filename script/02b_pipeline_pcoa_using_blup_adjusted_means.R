
# ===============================

# PCoA SCRIPT (Euclidean distance)

# ===============================

# Version info
#version$version.string
#RStudio.Version()$version

# Load libraries

library(plyr)
library(tidyverse)
library(ggpubr)
library(RColorBrewer)
library(psych)
library(missMDA)
library(cluster)   # optional
library(ggplot2)
library(dplyr)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

# ===============================

# DATA IMPORT & FILTERING

# ===============================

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
 dplyr::filter(!accession %in% c("Hvul_382", "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544"))  


# Select numeric traits

a <- merge.acc.all %>% dplyr::select(
  fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,
  dth.ar,fn,spl,rb.har,
  grn.n, grn.c, grn.cnr, seed.length,
  seed.width, seed.lwr, seed.area, tgw, seed.circ, hi
)

# Rename columns

colnames(a) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                 "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest",
                 "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                 "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                 "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                 "Grain length", "Grain width", "Grain L:W ratio", "Grain area",
                 "Thousand grain weight","Grain circularity","Harvest index")

# ===============================

# PCoA ANALYSIS

# ===============================

# Scale data (important for Euclidean distance)

a_scaled <- scale(a)

# Compute distance matrix

dist_mat <- stats::dist(a_scaled, method = "euclidean")

# Run PCoA

pcoa_res <- cmdscale(dist_mat, k = 3, eig = TRUE)

# Extract coordinates

a.pcoa.df <- as.data.frame(pcoa_res$points)
colnames(a.pcoa.df) <- c("PCoA1", "PCoA2", "PCoA3")


# Flip axes
a.pcoa.df$PCoA1 <- -a.pcoa.df$PCoA1
#a.pcoa.df$PCoA2 <- -a.pcoa.df$PCoA2

# Variance explained

eig_vals <- pcoa_res$eig
var_exp <- eig_vals / sum(eig_vals)

# ===============================

# ADD METADATA

# ===============================

a.pcoa.df$life_form <- merge.acc.all$life_form
a.pcoa.df$guide <- merge.acc.all$guide
a.pcoa.df$genus <- merge.acc.all$genus
a.pcoa.df$species.short <- merge.acc.all$species.short

# ===============================

# PLOT: LIFE FORM

# ===============================

a.pcoa.lifespan <- ggplot(data=a.pcoa.df,
                          aes(x=PCoA1, y=PCoA2, shape=guide, fill=life_form, color=life_form))+
  geom_hline(yintercept=0, linetype="dashed", color="gray")+
  geom_vline(xintercept=0, linetype="dashed", color="gray")+
  geom_point(size=6, color="black")+
  scale_shape_manual(values = c(21, 22, 23, 24))+
  scale_fill_manual(values = c("#d8b365", "#5ab4ac"))+
  scale_colour_manual(values = c("#d8b365", "#5ab4ac"))+
  labs(x=paste0("PCoA1 (", round(var_exp[1]*100,1), "%)"),
       y=paste0("PCoA2 (", round(var_exp[2]*100,1), "%)"))+
  theme_classic()

print(a.pcoa.lifespan)

# ===============================

# PLOT: GUIDE

# ===============================

guide_order <- c("Cultivated","Wild","AnnHord","PerHord")
a.pcoa.df$guide <- factor(a.pcoa.df$guide, levels = guide_order)

a.pcoa.guide <- ggplot(data=a.pcoa.df,
                       aes(x=PCoA1, y=PCoA2, shape=guide, fill=guide))+
  geom_hline(yintercept=0, linetype="dashed", color="gray")+
  geom_vline(xintercept=0, linetype="dashed", color="gray")+
  geom_point(size=4, color="black")+
  scale_shape_manual(values = c(21, 22, 23, 24))+
  scale_fill_manual(values = c("#d8b365", "#d8b365", "#d8b365", "#5ab4ac"))+
  labs(x=paste0("PCoA1 (", round(var_exp[1]*100,1), "%)"),
       y=paste0("PCoA2 (", round(var_exp[2]*100,1), "%)"))+
  scale_x_continuous(limits=c(-6, 10), breaks=seq(-6, 10, 2), expand=c(0, 0))+
  scale_y_continuous(limits=c(-6, 6), breaks=seq(-6, 6, 2), expand=c(0, 0))+
  theme_classic()+
  theme(legend.position = "bottom")

print(a.pcoa.guide)


# Compute correlations (traits vs PCoA axes)

cor_mat <- cor(a_scaled, a.pcoa.df[,1:2])

# Convert to dataframe for ggplot
cor_df <- as.data.frame(cor_mat)
cor_df$trait <- rownames(cor_df)

# Plot PCoA + arrows
a.pcoa.varplot <- ggplot(a.pcoa.df, aes(x=PCoA1, y=PCoA2)) +
  geom_point(color="black", size=2) +
  geom_segment(data=cor_df,
               aes(x=0, y=0, xend=PCoA1*3, yend=PCoA2*3),
               arrow=arrow(length=unit(0.2,"cm")),
               color="black") +
  geom_text(data=cor_df,
            aes(x=PCoA1*3, y=PCoA2*3, label=trait),
            color="darkblue", size=3) +
  geom_hline(yintercept=0, linetype="dashed", color="gray") +
  geom_vline(xintercept=0, linetype="dashed", color="gray") +
  labs(x=paste0("PCoA1 (", round(var_exp[1]*100,1), "%)"),
       y=paste0("PCoA2 (", round(var_exp[2]*100,1), "%)")) +
  scale_x_continuous(limits=c(-6, 10), breaks=seq(-6, 10, 2), expand=c(0, 0))+
  scale_y_continuous(limits=c(-6, 6), breaks=seq(-6, 6, 2), expand=c(0, 0))+
  #theme_classic(base_size = 18)
  theme_classic()

a.pcoa.varplot


# ===============================

# ANOVA ON PCoA AXES

# ===============================

library(agricolae)
library(ggplot2)

generate_pc_plot <- function(data, pc_column, y_label) {
  
  # Ensure guide is factor
  data$guide <- as.factor(data$guide)
  
  # Extract response variable safely
  y <- data[[pc_column]]
  
  # ANOVA
  model <- aov(y ~ guide, data = data)
  out <- agricolae::LSD.test(model, "guide", p.adj = "none")
  
  sig <- out$groups
  sig$guide <- rownames(sig)
  
  # Compute max per group
  max_vals <- aggregate(y, by = list(guide = data$guide), max, na.rm = TRUE)
  colnames(max_vals)[2] <- "max_y"
  
  sig <- merge(sig, max_vals, by = "guide")
  
  # Label position
  sig$y_pos <- sig$max_y + 0.1 * max(abs(y), na.rm = TRUE)
  
  # Plot
  ggplot(data, aes(x = guide, y = y, fill = guide)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.1, fill = "white") +
    geom_text(data = sig,
              aes(x = guide, y = y_pos, label = groups),
              size = 6, fontface = "bold") +
    
    # YOUR CUSTOM COLORS
    scale_fill_manual(values = c(
      "Cultivated" = "#d8b365",
      "Wild"       = "#d8b365",
      "AnnHord"    = "#d8b365",
      "PerHord"    = "#5ab4ac"
    )) +
    
    theme_classic() +
    labs(x = "", y = y_label) +
    theme(legend.position = "none")
}

fig1 <- generate_pc_plot(a.pcoa.df, "PCoA1", "PCoA1")
fig2 <- generate_pc_plot(a.pcoa.df, "PCoA2", "PCoA2")
fig3 <- generate_pc_plot(a.pcoa.df, "PCoA3", "PCoA3")

ggpubr::ggarrange(fig1, fig2, fig3, ncol = 3)


# Heatmap

library(pheatmap)
library(grid)

loadings <- cor(a_scaled, a.pcoa.df[,1:3])

custom_col <- colorRampPalette(c("darkblue", "white", "darkred"))(200)

heatmap_grob <- grid::grid.grabExpr(
  pheatmap(loadings,
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           color = custom_col,
           display_numbers = TRUE,
           fontsize = 12,
           main = "Trait correlations\nwith PCoA axes")
)

pdf("../dataset/FigS2_PCoA.pdf", width = 5, height = 6)

grid::grid.draw(heatmap_grob)

dev.off()


# panel 

library(gridExtra)
library(ggpubr)
library(grid)

# -------------------------
# Top row (2 columns)
# -------------------------
top_row <- ggpubr::ggarrange(
  a.pcoa.varplot,
  a.pcoa.guide,
  ncol = 2,
  nrow = 1,
  labels = c("(a)", "(b)"),
  align = "hv"
)

print(top_row)

# -------------------------
# Bottom row (3 columns)
# -------------------------
bottom_row <- ggpubr::ggarrange(
  fig1,
  fig2,
  fig3,
  ncol = 3,
  nrow = 1,
  labels = c("(c)", "(d)", "(e)"),
  align = "hv"
  #common.legend = TRUE,
  #legend = "bottom"
)

print(bottom_row)

# -------------------------
# Combine rows
# -------------------------
pca_plot <- ggpubr::ggarrange(
  top_row,
  bottom_row,
  ncol = 1,
  nrow = 2,
  align = "hv",
  heights = c(1.5, 1)   # top slightly larger
)

print(pca_plot)

ggsave("../dataset/Fig2a-e.pdf",
       pca_plot,
       width = 25,
       height = 15,
       units = "cm")




