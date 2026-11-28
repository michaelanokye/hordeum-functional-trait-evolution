
# Title: Pairwise trait correlations between annuals and perennials - merging two correlation plots

# Author: Michael Anokye
# Date: 31 October 2024 

# help: https://stackoverflow.com/questions/77022435/how-to-combine-corrplot-hybrid-matrix-to-ggplot2-graph-in-one-panel

rm(list = ls())

# load libraries
library(tidyverse)
library(corrplot)
library(patchwork)
library(psych)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

#load data
merge.acc.all <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv")%>%  
  #filter(exp_sub=="exp1")%>%
  dplyr::select(genus,guide,accession, species.short, life_form, ecotype,  
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,  
                dth.ar,fn,spl,rb.har,
                grn.n, grn.c, grn.cnr,seed.length, 
                seed.width, seed.lwr,seed.area, tgw,seed.circ, hi) #can add more traits


# Remove accessions having NAs for individual traits

# note: accessions ("Hcor_90056", "Hmut_6547", "Hmur_6544") were removed from the "blup_estimates_all_25_traits.csv" dataset 
# also removed c("Hvul_382", "Hcom_1204")) because Hcom_1204 (a lot of missing data) and Hvul_382 (never used because of absence from tree) 

# double check if these accessions are removed from "blup_estimates_all_25_traits.csv" dataset (sanity check)
merge.acc.all <- merge.acc.all %>%
 dplyr::filter(!accession %in% c("Hvul_382", "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544")) 



# EXTRACT ALL ANNUALS - wild, cultivated, and annual Hordeum

ann.acc <- merge.acc.all[merge.acc.all$life_form=="A",]
ann.acc.traits <- ann.acc %>% dplyr::select(fla, ll,lw, hgt, sb.dw, cd.base, sb.har, sla,fl.n, fl.c, fl.cnr, 
                                            dth.ar,fn,spl,rb.har,
                                            grn.n, grn.c, grn.cnr,
                                            seed.length, seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)


ann.cor<-corr.test(ann.acc.traits, use = "pairwise",method = "pearson", adjust="bonferroni", alpha = .05) 

colnames(ann.cor$r) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                          "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


rownames(ann.cor$r) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest",
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


colnames(ann.cor$p) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


rownames(ann.cor$p) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")



#pdf(file = paste("all.annuals.lower.diag.merged.with.perHord.upper.diag.final.pdf"))
pdf(file = paste("../dataset/Fig3.pdf"))
col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot::corrplot(ann.cor$r, method = "color",col=col(200),
                   type = "lower",
                   order = "original",
                   #hclust.method = "ward.D2", 
                   #outline = T,
                   #col = COL2('PiYG'),
                   tl.pos = "lt", 
                   #is.corr = FALSE,
                   diag = TRUE, 
                   tl.col = "black",
                   tl.cex=0.8,#0.5
                   addrect = 3,#2
                   #rect.lwd = 1,
                   rect.col = "black",
                   addCoef.col = "black",
                   number.digits = 2,
                   mar = c(0.1,0.1,0.1,0.1),
                   cl.cex = 0.8,
                   cl.align.text = 'l',
                   cl.pos = "b", 
                   p.mat = ann.cor$p, sig.level = 0.05, insig = "blank",
                   number.cex = 0.4
)



# EXTRACT PERENNIALS
per.acc <- merge.acc.all[merge.acc.all$guide=="PerHord",]
per.acc.traits <- per.acc %>% dplyr::select(fla, ll,lw, hgt, sb.dw, cd.base, sb.har, sla,fl.n, fl.c, fl.cnr,
                                            dth.ar,fn,spl,rb.har,
                                            grn.n, grn.c, grn.cnr,
                                            seed.length, seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)

per.cor<-corr.test(per.acc.traits, use = "pairwise",method = "pearson", adjust ="none", alpha = .05)# bonferroni


colnames(per.cor$r) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")



rownames(per.cor$r) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


colnames(per.cor$p) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest", 
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


rownames(per.cor$p) <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                         "Dry shoot biomass","Stem diameter at base", "Shoot biomass at harvest",
                         "Specific leaf area","Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                         "Days to flowering","Floret number", "Spike length", "Reproductive biomass at harvest",
                         "Grain nitrogen", "Grain carbon","Grain C:N ratio",
                         "Grain length", "Grain width", "Grain L:W ratio", "Grain area","Thousand grain weight","Grain circularity","Harvest index")


col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot::corrplot(per.cor$r, method = "color",col=col(200),
                   type = "upper",
                   order = "original",
                   add = TRUE, # this argument is important to combine the two halves of the matrix
                   #hclust.method = "ward.D2", 
                   #outline = T,
                   #col = COL2('PiYG'),
                   tl.pos = "n", 
                   #is.corr = FALSE,
                   diag = TRUE, 
                   tl.col = "black",
                   tl.cex=0.8,
                   addrect = 3,
                   #rect.lwd = 1,
                   rect.col = "black",
                   addCoef.col = "black", # Add coefficient of correlation
                   number.digits = 2,
                   #tl.col="black", tl.srt=45, tl.cex=0.5, #Text label color and rotation
                   mar = c(0.1,0.1,0.1,0.1),
                   cl.cex = 0.8,
                   cl.align.text = 'l',
                   cl.pos = "n", 
                   p.mat = per.cor$p, sig.level = 0.05, insig = "blank",
                   number.cex = 0.4
)

dev.off()

# exploring

# Sample sizes

n_ann <- nrow(ann.acc.traits)
n_per <- nrow(per.acc.traits)

# Fisher Z comparison function

compare_cor <- function(r1, r2, n1, n2) {
  r1 <- pmin(pmax(r1, -0.999999), 0.999999)
  r2 <- pmin(pmax(r2, -0.999999), 0.999999)
  
  z1 <- atanh(r1)
  z2 <- atanh(r2)
  
  se <- sqrt(1/(n1 - 3) + 1/(n2 - 3))
  z  <- (z1 - z2) / se
  
  p  <- 2 * (1 - pnorm(abs(z)))
  return(p)
}



# Compare correlations (add after you compute ann.cor and per.cor)

traits <- colnames(ann.cor$r)

diff.results <- data.frame()

for(i in 1:(length(traits)-1)){
  for(j in (i+1):length(traits)){
    
    r_ann <- ann.cor$r[i,j]
    r_per <- per.cor$r[i,j]
    
    p_diff <- compare_cor(r_ann, r_per, n_ann, n_per)
    
    diff.results <- rbind(diff.results, data.frame(
      trait1 = traits[i],
      trait2 = traits[j],
      r_ann = r_ann,
      r_per = r_per,
      diff = r_ann - r_per,
      p_diff = p_diff
    ))
  }
}

# Multiple testing correction
diff.results$padj_diff <- p.adjust(diff.results$p_diff, method = "BH")

# filter for significant differences
sig.diff <- subset(diff.results, padj_diff < 0.05 & abs(diff) > 0.3)

# Trait network rewiring
# Are traits correlated?
# Does the structure of trait coordination change between life strategies?

# red → stronger in annuals
# blue → stronger in perennials

# This is NOT: “height correlates with seed weight”
# It IS:“does height–seed weight correlation differ between life forms?”

plot.df <- diff.results %>%
  mutate(sig = padj_diff < 0.05)


library(ggplot2)

ggplot(plot.df, aes(x = trait1, y = trait2, fill = diff)) +
  geom_tile() +
  
  # significance overlay
  geom_point(data = subset(plot.df, sig),
             shape = 8, size = 2) +
  
  scale_fill_gradient2(low = "#2166AC",
                       mid = "white",
                       high = "#B2182B",
                       midpoint = 0) +
  
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  
  coord_fixed() +
  labs(fill = "Δr (Annual - Perennial)")


###################################################Grouping end#######################################################

rm(list = ls())

# FULL DATASET WITHOUT GROUPING ANNUALS AND PERENNIALS

# Load required libraries
library(dplyr)
library(psych)
library(corrplot)

# ---------------------------
# LOAD AND CLEAN DATA
# ---------------------------

merge.acc.all <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv") %>%
  dplyr::select(genus, guide, accession, species.short, life_form, ecotype,
                fla, ll, lw, hgt, sb.dw, cd.base, sb.har, sla,
                fl.n, fl.c, fl.cnr,
                dth.ar, fn, spl, rb.har,
                grn.n, grn.c, grn.cnr,
                seed.length, seed.width, seed.lwr, seed.area,
                tgw, seed.circ, hi)

# Remove problematic accessions
merge.acc.all <- merge.acc.all %>%
  dplyr::filter(!accession %in% c("Hvul_382", "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544"))


#merge.acc.all <- merge.acc.all %>%
#dplyr::filter(!accession %in% c("Hmur_6544", "Hcom_1204"))

# ---------------------------
# SUBSET: HORDEUM ONLY
# ---------------------------

all.acc <- merge.acc.all %>%
  dplyr::filter(genus == "Hordeum")

# Select only trait columns
all.acc.traits <- all.acc %>%
  dplyr::select(fla, ll, lw, hgt, sb.dw, cd.base, sb.har, sla,
                fl.n, fl.c, fl.cnr,
                dth.ar, fn, spl, rb.har,
                grn.n, grn.c, grn.cnr,
                seed.length, seed.width, seed.lwr, seed.area,
                tgw, seed.circ, hi)

# ---------------------------
# CORRELATION ANALYSIS
# ---------------------------

all.cor <- corr.test(all.acc.traits,
                     use = "pairwise",
                     method = "pearson",
                     #adjust = "bonferroni",
                     alpha = 0.05)

# Rename variables (for both r and p matrices)
trait.names <- c("Flag leaf area", "Flag leaf length", "Flag leaf width", "Plant height",
                 "Dry shoot biomass", "Stem diameter at base", "Shoot biomass at harvest",
                 "Specific leaf area", "Flag leaf nitrogen", "Flag leaf carbon", "Flag leaf C:N ratio",
                 "Days to flowering", "Floret number", "Spike length", "Reproductive biomass at harvest",
                 "Grain nitrogen", "Grain carbon", "Grain C:N ratio",
                 "Grain length", "Grain width", "Grain L:W ratio", "Grain area",
                 "Thousand grain weight", "Grain circularity", "Harvest index")

colnames(all.cor$r) <- trait.names
rownames(all.cor$r) <- trait.names
colnames(all.cor$p) <- trait.names
rownames(all.cor$p) <- trait.names

# ---------------------------
# PLOT: STANDALONE CORRELATION MATRIX
# ---------------------------
#pdf(file = paste("Full_dataset_upper_blups.pdf"))
pdf(file = paste("../dataset/FigS4.pdf"))
col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))

corrplot::corrplot(all.cor$r,
                   method = "color",
                   col = col(200),
                   type = "upper",              # FULL matrix (not half)
                   order = "original",
                   #tl.pos = "d",               # labels on diagonal (cleaner)
                   diag = FALSE,               # remove diagonal shading
                   tl.col = "black",
                   tl.cex = 0.5,
                   tl.srt = 45,                # rotate labels for readability
                   addCoef.col = "black",
                   #number.digits = 2,
                   number.cex = 0.4,
                   #mar = c(1, 1, 2, 1),        # proper margins for standalone plot
                   cl.cex = 0.8,
                   #cl.pos = "b",
                   p.mat = all.cor$p,
                   sig.level = 0.05,
                   insig = "blank")

dev.off()



