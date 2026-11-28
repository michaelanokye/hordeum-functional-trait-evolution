

#help: https://cran.r-project.org/web/packages/dynRB/vignettes/TutorialdynRB.html
#Required packages

#install.packages("dynRB")
library(dynRB)
library(ggplot2)
library(reshape2)
library(vegan)
library("tidyverse")
library(RColorBrewer)


# set working directory ####
setwd("Z:/home/anokye/Doctoral Studies_HHU/Analysis/hordeum_project/2023/ionome/output/lifespan_comparison")


#-------------------------------------------------------------------------------#
# ALL ACCESSIONS INCLUDING CULTIVATED BARLEY
#-------------------------------------------------------------------------------#
# read data: blups-adjusted with 45 accessions

all_25_phenos <- read.csv("02_blup_estimates_all_25_traits_processed.csv")%>% # 
  #filter(life_form=="A")%>% 
  #filter(life_form=="P")%>% 
  dplyr::select(life_form, #either use life_form, species.short
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har, 
                dth.ar,fn,spl,rb.har,
                sla,fl.n, fl.c, fl.cnr, 
                grn.n, grn.c, grn.cnr,
                seed.length, seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)# 


# read data: blups-adjusted and phylogeny corrected trait values with 41 accessions

all_25_phenos <- read.csv(
  "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pgls_residuals_phylogeny_corrected_25_phenos_41_accs.csv")%>%
  dplyr::select(life_form, 
                fla = "Flag_leaf_area",
                ll = "Flag_leaf_length",
                lw = "Flag_leaf_width",
                hgt = "Plant_height",
                sb.dw = "Dry_shoot_biomass",
                cd.base = "Culm_diameter_at_base",
                sb.har = "Shoot_biomass_at_harvest",
                sla = "Specific_leaf_area",
                fl.n = "Flag_leaf_nitrogen",
                fl.c = "Flag_leaf_carbon",
                fl.cnr = "Flag_leaf_CN_ratio",
                dth.ar = "Days_to_flowering",
                fn = "Floret_number",
                spl = "Spike_length",
                rb.har = "Reproductive_biomass_at_harvest",
                grn.n = "Grain_nitrogen",
                grn.c = "Grain_carbon",
                grn.cnr = "Grain_CN_ratio",
                seed.length = "Grain_length",
                seed.width = "Grain_width",
                seed.lwr = "Grain_LW_ratio",
                seed.area = "Grain_area",
                tgw = "Thousand_grain_weight",
                seed.circ = "Grain_circularity",
                hi = "Harvest_index"
  )




#Formatting data for use in dynRB
#data(all_25_phenos)
head(all_25_phenos)[,1:5]

#Quantification of size and overlap of n-dimensional hypervolumes

#51 for reliable results, use steps = 201
r <- dynRB_VPa(all_25_phenos, steps = 201)#51

res <- r$result
#res[1:6, 1:5]#help
res[1:4, 1:5]#own

#res[1:6, c(1:2, 6:11)]#help
res[1:4, c(1:2, 6:11)]#own


#Quantification of overlaps per dimension

r <- dynRB_Pn(all_25_phenos, steps = 201)#51

head(r$result)


#Quantification of sizes per dimension

r <- dynRB_Vn(all_25_phenos, steps = 201)#51
head(r$result)

#Transformation of the output (to matrix format)

r <- dynRB_VPa(all_25_phenos, steps = 201)#51
# aggregation method product  
om1 <- reshape(r$result[,1:3], direction="wide", idvar="V1", timevar="V2") 
#aggregation method mean  
om2 <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
#aggregation method gmean  
om3 <- reshape(r$result[,c(1,2,5)], direction="wide", idvar="V1", timevar="V2") 

om1

#Evaluation of the asymmetry in overlaps

r <- dynRB_VPa(all_25_phenos, steps = 201)#51
#aggregation method mean  
om <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
mantel(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)])), permutations = 1000)
plot(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)]))) 

#Visualization of overlaps using heatmaps

r <- dynRB_VPa(all_25_phenos, steps = 201)#51  #main function of dynRB to calculate size and overlap of hypervolumes
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'
is.numeric(Overlap)
Result2 <- cbind(result, Overlap)
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black")


#In this example the hypervolumes of only one species pair do overlap, the remaining 
#species do not share space in the hypervolume (see also Fig. 4 in Junker et al. 2016).
#The following code will result in a similar heatmap with customized settings

r <- dynRB_VPa(all_25_phenos, steps = 201)#51  
theme_change <- theme(
  plot.background = element_blank(),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  axis.line = element_blank(),
  axis.ticks = element_blank(),
  axis.text.x = element_text(colour="black", size = rel(1.5), angle=35, hjust = 1),
  axis.text.y = element_text(colour="black", size = rel(1.5)),
  axis.title.x = element_blank(),
  axis.title.y = element_blank()
)
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


#########################################
# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'#own break removed 
is.numeric(Overlap)
Result2<-cbind(result, Overlap)
#breaks <- seq(min(Overlap, na.rm=TRUE),max(Overlap, na.rm=TRUE),  
#by=round(max(Overlap, na.rm=TRUE)/10, digits=3))#10
#breaks <- seq(min(Overlap, na.rm = TRUE),
#max(Overlap, na.rm = TRUE),
#length.out = 11)
breaks <- seq(min(Overlap, na.rm = TRUE),
              max(Overlap, na.rm = TRUE),
              by = signif(max(Overlap, na.rm = TRUE)/10, 3))
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black") +
  scale_fill_gradientn(
    colours = colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(8),
    limits = c(min(Overlap, na.rm = TRUE),
               max(Overlap, na.rm = TRUE))
  ) +
  theme_change

# without phylogeny correction

write.csv(
  Result2,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/results_niche_overlap_annual_perennial.csv",
  row.names = FALSE
)


# phylogeny corrected

write.csv(
  Result2,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/results_niche_overlap_annual_perennial_phylogeny_corrected.csv",
  row.names = FALSE
)

#results_processed <- read.csv("results_niche_overlap_annual_perennial_processed.csv")

# library
library(ggplot2)

#pdf("trait_vol_annual_perennial.pdf", width = 12)
varplot <-
  ggplot(Result2, aes(fill=V1, y=vol_V1_mean, x=V1)) + 
  geom_bar(stat="identity")+
  ylab("vol")+
  xlab("")+
  scale_fill_manual(name = "Life history",
                    labels = c("A"="Annual", "P"="Perennial"),
                    values = c("#d8b365", "#5ab4ac"))+
  #scale_fill_manual(values = c("#d8b365","#5ab4ac"))+
  theme_classic (base_size =13) +
  theme(axis.text.x=element_text(size=11,  hjust=0.5, vjust = 0.5))#angle = 90,
varplot
#dev.off()

ggsave(
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/trait_vol_annual_perennial.pdf",
  plot = varplot,
  width = 900,
  height = 1000,
  units = "px",
  dpi = 300,
  bg = "transparent"
)


ggsave(
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/trait_vol_annual_perennial_phylo_corrected.pdf",
  plot = varplot,
  width = 900,
  height = 1000,
  units = "px",
  dpi = 300,
  bg = "transparent"
)

############################################################
# Trait-space overlap, PERMANOVA and dispersion analysis
# Annual vs Perennial groups
############################################################


############################
# 1. Hypervolume overlap test: one direction, annual covering perennial
############################

library(dynRB)
library(dplyr)


# Observed overlap
obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)


obs_overlap <- obs$result %>%
  filter(V1 == "A", V2 == "P") %>%
  pull(port_mean)


cat("Observed overlap =", obs_overlap, "\n")



# Generate null distribution: run takes 3-4 hrs to finish (to get p-values)

set.seed(123)

nperm <- 999

perm_overlap <- numeric(nperm)


for(i in 1:nperm){
  
  if(i %% 50 == 0){
    print(paste("Permutation", i, "of", nperm))
  }
  
  
  perm_dat <- all_25_phenos
  
  # Randomize life-form labels
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  
  perm_overlap[i] <- tmp$result %>%
    filter(V1 == "A", V2 == "P") %>%
    pull(port_mean)
  
}



# Permutation p-value

p_value <- (sum(perm_overlap <= obs_overlap) + 1) /
  (nperm + 1)


cat("Permutation p-value =", p_value, "\n")



# Null distribution plot

hist(
  perm_overlap,
  breaks = 30,
  main = "Null distribution of trait-space overlap",
  xlab = "Overlap"
)

abline(
  v = obs_overlap,
  col = "red",
  lwd = 3
)

333333333333333333333333333333333333333333333


# testing in both directions

############################
# Hypervolume overlap tests
# Geometric mean overlap
############################

library(dynRB)
library(dplyr)

############################
# 1. Observed overlap
############################

obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)

# Annual covering perennial
obs_A_to_P <- obs$result %>%
  filter(V1 == "A", V2 == "P") %>%
  pull(port_gmean)

# Perennial covering annual
obs_P_to_A <- obs$result %>%
  filter(V1 == "P", V2 == "A") %>%
  pull(port_gmean)

cat("Observed overlap (A -> P) =", obs_A_to_P, "\n")
cat("Observed overlap (P -> A) =", obs_P_to_A, "\n")


############################
# 2. Generate null distributions
############################

set.seed(123)

nperm <- 999

perm_A_to_P <- numeric(nperm)
perm_P_to_A <- numeric(nperm)

for(i in 1:nperm){
  
  if(i %% 50 == 0){
    print(paste("Permutation", i, "of", nperm))
  }
  
  # Randomize life-form labels
  perm_dat <- all_25_phenos
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  # Recalculate hypervolume overlap
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  # Annual covering perennial
  perm_A_to_P[i] <- tmp$result %>%
    filter(V1 == "A", V2 == "P") %>%
    pull(port_gmean)
  
  # Perennial covering annual
  perm_P_to_A[i] <- tmp$result %>%
    filter(V1 == "P", V2 == "A") %>%
    pull(port_gmean)
}


############################
# 3. Two-sided permutation
#    p-values
############################

# A -> P
p_A_to_P <- (
  sum(
    abs(perm_A_to_P - mean(perm_A_to_P)) >=
      abs(obs_A_to_P - mean(perm_A_to_P))
  ) + 1
) / (nperm + 1)


# P -> A
p_P_to_A <- (
  sum(
    abs(perm_P_to_A - mean(perm_P_to_A)) >=
      abs(obs_P_to_A - mean(perm_P_to_A))
  ) + 1
) / (nperm + 1)


############################
# 4. Holm correction
############################

p_values <- c(
  A_to_P = p_A_to_P,
  P_to_A = p_P_to_A
)

p_holm <- p.adjust(
  p_values,
  method = "holm"
)


############################
# 5. Print results
############################

cat("\nObserved overlaps:\n")
cat("A -> P =", obs_A_to_P, "\n")
cat("P -> A =", obs_P_to_A, "\n")

cat("\nNull means:\n")
cat("A -> P =", mean(perm_A_to_P), "\n")
cat("P -> A =", mean(perm_P_to_A), "\n")

cat("\nRaw permutation p-values:\n")
cat("A -> P =", p_A_to_P, "\n")
cat("P -> A =", p_P_to_A, "\n")

cat("\nHolm-adjusted p-values:\n")
cat("A -> P =", p_holm["A_to_P"], "\n")
cat("P -> A =", p_holm["P_to_A"], "\n")



############################################################
# 2. PERMANOVA
############################################################


library(vegan)


# Select traits and standardize
traits <- all_25_phenos %>%
  dplyr::select(-life_form) %>%
  scale()



# Euclidean distance matrix

dist.mat <- vegdist(
  traits,
  method = "euclidean"
)



# PERMANOVA

perm_result <- adonis2(
  traits ~ life_form,
  data = all_25_phenos,
  method = "euclidean",
  permutations = 999
)


perm_result



############################################################
# 3. Test multivariate dispersion
############################################################


disp <- betadisper(
  dist.mat,
  all_25_phenos$life_form
)


# ANOVA test

anova(disp)


# Permutation test

disp_perm <- permutest(
  disp,
  permutations = 999
)


disp_perm



############################################################
# 4. PCoA plot showing trait-space separation
############################################################


library(ape)
library(ggplot2)



# PCoA

pcoa <- ape::pcoa(dist.mat)



# Extract coordinates

pcoa_df <- data.frame(
  Axis1 = pcoa$vectors[,1],
  Axis2 = pcoa$vectors[,2],
  life_form = all_25_phenos$life_form
)



# Variance explained

var1 <- round(
  pcoa$values$Relative_eig[1] * 100,
  1
)

var2 <- round(
  pcoa$values$Relative_eig[2] * 100,
  1
)



# PCoA plot

p1 <- ggplot(
  pcoa_df,
  aes(
    x = Axis1,
    y = Axis2,
    colour = life_form
  )
) +
  
  geom_point(
    size = 4,
    alpha = 0.8
  ) +
  
  stat_ellipse(
    aes(fill = life_form),
    geom = "polygon",
    alpha = 0.15,
    colour = NA
  ) +
  
  stat_ellipse(
    linewidth = 0.8
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = paste0("PCoA1 (", var1, "%)"),
    y = paste0("PCoA2 (", var2, "%)"),
    colour = "Life form",
    fill = "Life form"
  ) +
  
  theme(
    legend.position = "right",
    axis.line = element_line(linewidth = 0.5),
    text = element_text(colour = "black")
  )



p1

ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pcoa_phylogeny_corrected.pdf",
  plot = p1,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)

############################################################
# 5. Betadisper plot
############################################################


disp_df <- data.frame(
  Distance = disp$distances,
  life_form = all_25_phenos$life_form
)



p2 <- ggplot(
  disp_df,
  aes(
    x = life_form,
    y = Distance,
    fill = life_form
  )
) +
  
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    colour = "black"
  ) +
  
  geom_jitter(
    width = 0.1,
    size = 2,
    alpha = 0.7
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = "",
    y = "Distance to centroid"
  ) +
  
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black")
  )



p2



############################################################
# 6. Save publication figures
############################################################


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/PCoA_trait_space_annual_vs_perennial_phylogeny_corrected.pdf",
  plot = p1,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/Betadisper_trait_dispersion_annual_vs_perennial_phylogeny_corrected.pdf",
  plot = p2,
  width = 4,
  height = 4,
  units = "in",
  dpi = 600
)


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/PCoA_trait_space_annual_vs_perennial_phylogeny_uncorrected_with_cb.pdf",
  plot = p1,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)
###########################################################################################
###########################################################################################
###########################################################################################


#-------------------------------------------------------------------------------#
# WITHOUT CULTIVATED BARLEY
#-------------------------------------------------------------------------------#

# read data

# without phylogeny correction

all_25_phenos <- read.csv("02_blup_estimates_all_25_traits_processed.csv")%>% # 
  #filter(life_form=="A")%>% 
  #filter(life_form=="P")%>% 
  dplyr::select(life_form, accession, #either use life_form, species.short
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har, 
                dth.ar,fn,spl,rb.har,
                sla,fl.n, fl.c, fl.cnr, 
                grn.n, grn.c, grn.cnr,
                seed.length, seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)# 



# drop cultivated barley and delete accession column

all_25_phenos <- all_25_phenos %>%
  filter(!accession %in% c("Hvul_GP", "Hvul_Igri", "Hvul_Morex"))

all_25_phenos <- all_25_phenos[, -2]



# Phylogeny corrected

all_25_phenos <- read.csv(
  "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pgls_residuals_phylogeny_corrected_25_phenos_41_accs.csv")%>%
  dplyr::select(life_form, accession, 
                fla = "Flag_leaf_area",
                ll = "Flag_leaf_length",
                lw = "Flag_leaf_width",
                hgt = "Plant_height",
                sb.dw = "Dry_shoot_biomass",
                cd.base = "Culm_diameter_at_base",
                sb.har = "Shoot_biomass_at_harvest",
                sla = "Specific_leaf_area",
                fl.n = "Flag_leaf_nitrogen",
                fl.c = "Flag_leaf_carbon",
                fl.cnr = "Flag_leaf_CN_ratio",
                dth.ar = "Days_to_flowering",
                fn = "Floret_number",
                spl = "Spike_length",
                rb.har = "Reproductive_biomass_at_harvest",
                grn.n = "Grain_nitrogen",
                grn.c = "Grain_carbon",
                grn.cnr = "Grain_CN_ratio",
                seed.length = "Grain_length",
                seed.width = "Grain_width",
                seed.lwr = "Grain_LW_ratio",
                seed.area = "Grain_area",
                tgw = "Thousand_grain_weight",
                seed.circ = "Grain_circularity",
                hi = "Harvest_index"
  )


# drop cultivated barley and delete accession column

all_25_phenos <- all_25_phenos %>%
  filter(!accession %in% c("Hvul1_GP", "Hvul2_Igri", "Hvul3_Morex"))

all_25_phenos <- all_25_phenos[, -2]




#Formatting data for use in dynRB
#data(all_25_phenos)
head(all_25_phenos)[,1:5]

#Quantification of size and overlap of n-dimensional hypervolumes

#51 for reliable results, use steps = 201
r <- dynRB_VPa(all_25_phenos, steps = 201)#51

res <- r$result
#res[1:6, 1:5]#help
res[1:4, 1:5]#own

#res[1:6, c(1:2, 6:11)]#help
res[1:4, c(1:2, 6:11)]#own


#Quantification of overlaps per dimension

r <- dynRB_Pn(all_25_phenos, steps = 201)#51

head(r$result)


#Quantification of sizes per dimension

r <- dynRB_Vn(all_25_phenos, steps = 201)#51
head(r$result)

#Transformation of the output (to matrix format)

r <- dynRB_VPa(all_25_phenos, steps = 201)#51
# aggregation method product  
om1 <- reshape(r$result[,1:3], direction="wide", idvar="V1", timevar="V2") 
#aggregation method mean  
om2 <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
#aggregation method gmean  
om3 <- reshape(r$result[,c(1,2,5)], direction="wide", idvar="V1", timevar="V2") 

om1

#Evaluation of the asymmetry in overlaps

r <- dynRB_VPa(all_25_phenos, steps = 201)#51
#aggregation method mean  
om <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
mantel(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)])), permutations = 1000)
plot(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)]))) 

#Visualization of overlaps using heatmaps

r <- dynRB_VPa(all_25_phenos, steps = 201)#51  #main function of dynRB to calculate size and overlap of hypervolumes
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'
is.numeric(Overlap)
Result2 <- cbind(result, Overlap)
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black")


#In this example the hypervolumes of only one species pair do overlap, the remaining 
#species do not share space in the hypervolume (see also Fig. 4 in Junker et al. 2016).
#The following code will result in a similar heatmap with customized settings

r <- dynRB_VPa(all_25_phenos, steps = 201)#51  
theme_change <- theme(
  plot.background = element_blank(),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  axis.line = element_blank(),
  axis.ticks = element_blank(),
  axis.text.x = element_text(colour="black", size = rel(1.5), angle=35, hjust = 1),
  axis.text.y = element_text(colour="black", size = rel(1.5)),
  axis.title.x = element_blank(),
  axis.title.y = element_blank()
)
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


#########################################
# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'#own break removed 
is.numeric(Overlap)
Result2<-cbind(result, Overlap)
#breaks <- seq(min(Overlap, na.rm=TRUE),max(Overlap, na.rm=TRUE),  
#by=round(max(Overlap, na.rm=TRUE)/10, digits=3))#10
#breaks <- seq(min(Overlap, na.rm = TRUE),
#max(Overlap, na.rm = TRUE),
#length.out = 11)
breaks <- seq(min(Overlap, na.rm = TRUE),
              max(Overlap, na.rm = TRUE),
              by = signif(max(Overlap, na.rm = TRUE)/10, 3))
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black") +
  scale_fill_gradientn(
    colours = colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(8),
    limits = c(min(Overlap, na.rm = TRUE),
               max(Overlap, na.rm = TRUE))
  ) +
  theme_change

# no correction
write.csv(
  Result2,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/results_niche_overlap_annual_perennial_no_cultivated_barley.csv",
  row.names = FALSE
)

# with correction
write.csv(
  Result2,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/results_niche_overlap_annual_perennial_no_cultivated_barley_phylogeny_corrected.csv",
  row.names = FALSE
)
# library
library(ggplot2)

#pdf("trait_vol_annual_perennial.pdf", width = 12)
varplot <-
  ggplot(Result2, aes(fill=V1, y=vol_V1_mean, x=V1)) + 
  geom_bar(stat="identity")+
  ylab("vol")+
  xlab("")+
  scale_fill_manual(name = "Life history",
                    labels = c("A"="Annual", "P"="Perennial"),
                    values = c("#d8b365", "#5ab4ac"))+
  #scale_fill_manual(values = c("#d8b365","#5ab4ac"))+
  theme_classic (base_size =13) +
  theme(axis.text.x=element_text(size=11,  hjust=0.5, vjust = 0.5))#angle = 90,
varplot
#dev.off()

ggsave(
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/trait_vol_annual_perennial_no_cultivated_barley.pdf",
  plot = varplot,
  width = 900,
  height = 1000,
  units = "px",
  dpi = 300,
  bg = "transparent"
)


ggsave(
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/trait_vol_annual_perennial_no_cultivated_barley_phylogeny_corrected.pdf",
  plot = varplot,
  width = 900,
  height = 1000,
  units = "px",
  dpi = 300,
  bg = "transparent"
)


############################################################
# Trait-space overlap, PERMANOVA and dispersion analysis
# Annual vs Perennial groups
############################################################


############################
# 1. Hypervolume overlap test: one direction, annual covering perennial
############################

library(dynRB)
library(dplyr)


# Observed overlap
obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)


obs_overlap <- obs$result %>%
  filter(V1 == "A", V2 == "P") %>%
  pull(port_mean)


cat("Observed overlap =", obs_overlap, "\n")



# Generate null distribution

set.seed(123)

nperm <- 999

perm_overlap <- numeric(nperm)


for(i in 1:nperm){
  
  if(i %% 50 == 0){
    print(paste("Permutation", i, "of", nperm))
  }
  
  
  perm_dat <- all_25_phenos
  
  # Randomize life-form labels
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  
  perm_overlap[i] <- tmp$result %>%
    filter(V1 == "A", V2 == "P") %>%
    pull(port_mean)
  
}



# Permutation p-value

p_value <- (sum(perm_overlap <= obs_overlap) + 1) /
  (nperm + 1)


cat("Permutation p-value =", p_value, "\n")



# Null distribution plot

hist(
  perm_overlap,
  breaks = 30,
  main = "Null distribution of trait-space overlap",
  xlab = "Overlap"
)

abline(
  v = obs_overlap,
  col = "red",
  lwd = 3
)

3333333333333333333333333333333333333333333333333333333333333

# testing both directions
############################
# 1. Hypervolume overlap tests
# Geometric mean overlap
############################

library(dynRB)
library(dplyr)

############################
# 1. Observed overlap
############################

obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)

# Annual covering perennial
obs_A_to_P <- obs$result %>%
  filter(V1 == "A", V2 == "P") %>%
  pull(port_gmean)

# Perennial covering annual
obs_P_to_A <- obs$result %>%
  filter(V1 == "P", V2 == "A") %>%
  pull(port_gmean)

cat("Observed overlap (A -> P) =", obs_A_to_P, "\n")
cat("Observed overlap (P -> A) =", obs_P_to_A, "\n")


############################
# 2. Generate null distributions
############################

set.seed(123)

nperm <- 999 #199

perm_A_to_P <- numeric(nperm)
perm_P_to_A <- numeric(nperm)

for(i in 1:nperm){
  
  if(i %% 50 == 0){#20
    print(paste("Permutation", i, "of", nperm))
  }
  
  # Randomize life-form labels
  perm_dat <- all_25_phenos
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  # Recalculate hypervolume overlap
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  # Annual covering perennial
  perm_A_to_P[i] <- tmp$result %>%
    filter(V1 == "A", V2 == "P") %>%
    pull(port_gmean)
  
  # Perennial covering annual
  perm_P_to_A[i] <- tmp$result %>%
    filter(V1 == "P", V2 == "A") %>%
    pull(port_gmean)
}


############################
# 3. Two-sided permutation
#    p-values
############################

# A -> P
p_A_to_P <- (
  sum(
    abs(perm_A_to_P - mean(perm_A_to_P)) >=
      abs(obs_A_to_P - mean(perm_A_to_P))
  ) + 1
) / (nperm + 1)


# P -> A
p_P_to_A <- (
  sum(
    abs(perm_P_to_A - mean(perm_P_to_A)) >=
      abs(obs_P_to_A - mean(perm_P_to_A))
  ) + 1
) / (nperm + 1)


############################
# 4. Holm correction
############################

p_values <- c(
  A_to_P = p_A_to_P,
  P_to_A = p_P_to_A
)

p_holm <- p.adjust(
  p_values,
  method = "holm"
)


############################
# 5. Print results
############################

cat("\nObserved overlaps:\n")
cat("A -> P =", obs_A_to_P, "\n")
cat("P -> A =", obs_P_to_A, "\n")

cat("\nNull means:\n")
cat("A -> P =", mean(perm_A_to_P), "\n")
cat("P -> A =", mean(perm_P_to_A), "\n")

cat("\nRaw permutation p-values:\n")
cat("A -> P =", p_A_to_P, "\n")
cat("P -> A =", p_P_to_A, "\n")

cat("\nHolm-adjusted p-values:\n")
cat("A -> P =", p_holm["A_to_P"], "\n")
cat("P -> A =", p_holm["P_to_A"], "\n")



222222222222222222222

############################
# Hypervolume size difference test
# Annual vs. perennial
# Geometric mean hypervolume size
############################

library(dynRB)
library(dplyr)


############################
# 1. Observed hypervolume sizes
############################

obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)

# Annual hypervolume size
obs_A_size <- obs$result %>%
  filter(V1 == "A", V2 == "A") %>%
  pull(vol_V1_gmean)

# Perennial hypervolume size
obs_P_size <- obs$result %>%
  filter(V1 == "P", V2 == "P") %>%
  pull(vol_V1_gmean)

# Difference: annual - perennial
obs_size_diff <- obs_A_size - obs_P_size

cat("Observed annual hypervolume size =", obs_A_size, "\n")
cat("Observed perennial hypervolume size =", obs_P_size, "\n")
cat("Observed size difference =", obs_size_diff, "\n")


############################
# 2. Generate null distribution
############################

set.seed(123)

nperm <- 999

perm_size_diff <- numeric(nperm)

for(i in 1:nperm){
  
  if(i %% 50 == 0){
    print(paste("Permutation", i, "of", nperm))
  }
  
  # Randomize life-form labels
  perm_dat <- all_25_phenos
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  # Recalculate hypervolumes
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  # Annual hypervolume size
  perm_A_size <- tmp$result %>%
    filter(V1 == "A", V2 == "A") %>%
    pull(vol_V1_gmean)
  
  # Perennial hypervolume size
  perm_P_size <- tmp$result %>%
    filter(V1 == "P", V2 == "P") %>%
    pull(vol_V1_gmean)
  
  # Difference: annual - perennial
  perm_size_diff[i] <- perm_A_size - perm_P_size
}


############################
# 3. One-sided permutation test
#    Annual hypervolume > perennial
############################

p_size <- (
  sum(perm_size_diff >= obs_size_diff) + 1
) / (nperm + 1)


############################
# 4. Print results
############################

cat("\n============================\n")
cat("Hypervolume size test\n")
cat("============================\n")

cat("\nObserved hypervolume sizes:\n")
cat("Annual =", obs_A_size, "\n")
cat("Perennial =", obs_P_size, "\n")

cat("\nObserved size difference:\n")
cat("Annual - Perennial =", obs_size_diff, "\n")

cat("\nNull distribution:\n")
cat("Mean difference =", mean(perm_size_diff), "\n")
cat("SD difference =", sd(perm_size_diff), "\n")

cat("\nOne-sided permutation p-value:\n")
cat("p =", p_size, "\n")


############################
# 5. Optional: visualize null distribution
############################

hist(
  perm_size_diff,
  breaks = 30,
  main = "Null distribution of hypervolume size difference",
  xlab = "Annual - perennial hypervolume size"
)

abline(
  v = obs_size_diff,
  lwd = 2
)


############################################################
# 2. PERMANOVA
############################################################


library(vegan)


# Select traits and standardize
traits <- all_25_phenos %>%
  dplyr::select(-life_form) %>%
  scale()



# Euclidean distance matrix

dist.mat <- vegdist(
  traits,
  method = "euclidean"
)



# PERMANOVA

perm_result <- adonis2(
  traits ~ life_form,
  data = all_25_phenos,
  method = "euclidean",
  permutations = 999
)


perm_result



############################################################
# 3. Test multivariate dispersion
############################################################


disp <- betadisper(
  dist.mat,
  all_25_phenos$life_form
)


# ANOVA test

anova(disp)


# Permutation test

disp_perm <- permutest(
  disp,
  permutations = 999
)


disp_perm



############################################################
# 4. PCoA plot showing trait-space separation
############################################################


library(ape)
library(ggplot2)



# PCoA

pcoa <- ape::pcoa(dist.mat)



# Extract coordinates

pcoa_df <- data.frame(
  Axis1 = pcoa$vectors[,1],
  Axis2 = pcoa$vectors[,2],
  life_form = all_25_phenos$life_form
)



# Variance explained

var1 <- round(
  pcoa$values$Relative_eig[1] * 100,
  1
)

var2 <- round(
  pcoa$values$Relative_eig[2] * 100,
  1
)



# PCoA plot

p1 <- ggplot(
  pcoa_df,
  aes(
    x = Axis1,
    y = Axis2,
    colour = life_form
  )
) +
  
  geom_point(
    size = 4,
    alpha = 0.8
  ) +
  
  stat_ellipse(
    aes(fill = life_form),
    geom = "polygon",
    alpha = 0.15,
    colour = NA
  ) +
  
  stat_ellipse(
    linewidth = 0.8
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = paste0("PCoA1 (", var1, "%)"),
    y = paste0("PCoA2 (", var2, "%)"),
    colour = "Life form",
    fill = "Life form"
  ) +
  
  theme(
    legend.position = "right",
    axis.line = element_line(linewidth = 0.5),
    text = element_text(colour = "black")
  )



p1

ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pcoa_phylogeny_corrected.pdf",
  plot = p1,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/pcoa_phylogeny_corrected_no_cb.pdf",
  plot = p1,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)
############################################################
# 5. Betadisper plot
############################################################


disp_df <- data.frame(
  Distance = disp$distances,
  life_form = all_25_phenos$life_form
)



p2 <- ggplot(
  disp_df,
  aes(
    x = life_form,
    y = Distance,
    fill = life_form
  )
) +
  
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    colour = "black"
  ) +
  
  geom_jitter(
    width = 0.1,
    size = 2,
    alpha = 0.7
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = "",
    y = "Distance to centroid"
  ) +
  
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black")
  )



p2



############################################################
# 6. Save publication figures
############################################################


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/PCoA_trait_space_annual_vs_perennial_phylogeny_corrected.pdf",
  plot = p1,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)

ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/PCoA_trait_space_annual_vs_perennial_phylogeny_corrected_no_cb.pdf",
  plot = p1,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)




ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/Betadisper_trait_dispersion_annual_vs_perennial_phylogeny_corrected.pdf",
  plot = p2,
  width = 4,
  height = 4,
  units = "in",
  dpi = 600
)


ggsave(
  filename = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/Betadisper_trait_dispersion_annual_vs_perennial_phylogeny_corrected_no_cb.pdf",
  plot = p2,
  width = 4,
  height = 4,
  units = "in",
  dpi = 600
)

###########################################################################################
###########################################################################################
###########################################################################################


#USING GENETIC DATA FOR INFERENCE OF SPECIES NICHE OVERLAP 

#install.packages("ape")
library(ape)
library(dplyr)
library(tidyr)

#install.packages("rstatix")
#install.packages("effsize")

library(rstatix)
library(effsize)

# Data preparation 

###############################################################  
# read the genetic tree and mutate it into the correct format
###############################################################

#first generate the genetic data matrix using the phylogenetic tree created by Timo

#import new tree

genTree_raw <- read.tree("res---accession_based_ML_tree.newick")#new tree

# plot the tree with node labels to check the node number where the tree will be rooted
par(mar=c(0,0,0,0))
plot.phylo(genTree_raw); nodelabels(cex=.5)
# we will root the tree at node 115, which is the split between Psathyrostachys and Dasypyrum
genTree_rooted <- root.phylo(genTree_raw, node = 92)#140
# have a quick look at the rooted tree
plot.phylo(genTree_rooted)
# looks good

plot(genTree_raw)


#Load the 'raw' phenotypic data (not completely raw; the accessions not in the tree were already excluded and these are fitted values accross accessions). Shoot_drybiomass is used as an example trait here. The pyhlogenetic tree includes only the accessions which are present in the phenotypic data. #help

#Load the 'raw' phenotypic data (not completely raw; these are blups across seasons 2021 to 2023). The accessions not in the tree would be excluded (see below). Shoot_drybiomass is used as an example trait for starting. The pyhlogenetic tree includes only the accessions which are present in the phenotypic data.# own

library(ggplot2)
#load("comparing_AnnPer_correcting_for_relatedness.RData")

#Note: if you plan to do follow up comparisons of annauls-perennials, it important to use 
#the dictionary without outgroups. Including the outgroups is only necessary for 
#just plotting the tree (visualization).



#load phenotypic data
dtaPheno_raw <- read.csv("02_blup_estimates_all_25_traits_processed.csv")# all.phenos.csv #own including cultivated and wild barley without outgroups


#some filtering - drop accessions missing data for some traits (leaf length, width, floret number, leaf nitrogen, carbon and C:N ratio)
missing.traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544","Hcom_1204")#failure to remove these accs will cause differing number of rows in the subsequent sessions where you compare corrected and uncorrected

#missing.traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544","Hcom_1204", "Hvul_GP", "Hvul_Igri", "Hvul_Morex")#also exclude barley cultivars if required


dtaPheno_raw.clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits,]

dtaPheno_raw=dtaPheno_raw.clean #renaming dtapheno to fit naming in original code for easy downstream analysis


#remove NAs for selected trait
#dtaPheno_raw=na.omit(dtaPheno_raw)

# check the accession names in the phenotypic data
unique(dtaPheno_raw$accession)
# ... and in the genetic tree
genTree_rooted$tip.label
# the names have to have the same format, which requires some manual work.
# I created a data frame with phenotypic data in one column and the corresponding
#accDict <- read.csv("pheno-gene_dictionary.csv")

#Note: if you plan to do follow up comparisons of annauls-perennials, it important to use 
#the dictionary without outgroups. Including the outgroups is only necessary for 
#just plotting the tree (visualization).

accDict <- read.csv("pheno-gene_dictionary_new.csv")#without outgroups
#accDict <- read.csv("pheno-gene_dictionary_new_with_outgroups.csv")#with outgroups


# remove NAs
accDict <- accDict[which(!is.na(accDict$gene.acc)),]
# remove Morex. As a domesticated accessions, I do not expect 'natural' behaviour (for lifespan comparison, I will keep morex)
#accDict <- accDict[-grep("Hvul_Morex",accDict$pheno.acc),]


# remove accessions in pheno data that are not in gen data
dtaPheno <- dtaPheno_raw[which(dtaPheno_raw$accession %in% accDict$pheno.acc),]
# rename pheno accession to have the same names as gen accession
for(n in 1:nrow(dtaPheno)){
  dtaPheno[n,1] <- accDict[which(dtaPheno[n,1] == accDict$pheno.acc),2]
}
# remove accessions in gen data that are not in pheno data
accs_to_keep <- genTree_rooted$tip.label[!genTree_rooted$tip.label %in% unique(dtaPheno$accession)]
genTree <- drop.tip(genTree_rooted, accs_to_keep)
# check the new tree
#pdf(file = "phylo.tree.accs.common.to.pheno.geno.with.barley.pdf", height = 12, width = 8)
plot.phylo(genTree)
#dev.off()

#adding scale bar to plot
#help: https://cran.r-project.org/web/packages/ape/vignettes/DrawingPhylogenies.pdf
#pdf(file = "phylo.tree.accs.common.to.pheno.geno.with.barley.outgroups.pdf", height = 12, width = 12)
plot(genTree)
#add.scale.bar()
axisPhylo()
axis(4)
#dev.off() 


# looks good
#write.csv(dtaPheno, file = "dtapheno_clean.csv", row.names = FALSE)

#Calculate patristic distances (pairwise branch length distances) and transpose them into ordination space via PCoA: 

# calculate patristic distance (similar to cophenetic distance)
#pat_dist <- adephylo::distTips(genTree, tips = "all", method = c("patristic"), useC = TRUE)
pat_dist <- cophenetic.phylo(genTree)
# make PCoA from the pairwise patristic distances 
res_pcoa <- ape::pcoa(pat_dist)

#Check out the biplot:

biplot(res_pcoa, dir.axis1=-1, dir.axis2=-1)



#Check the explained variation (Relative_eig) of each PCo:

res_pcoa$values


#The first 3 PCos explain ~90% of the variation and moreover, after PCo3 there is a large drop in Relative_eig (from 0.15 to 0.02). Therefore, the first 3 PCos will be extracted to represent the phylogenetic relatedness of accessions.
#The first 3 PCos explain ~85% of the variation and moreover, after PCo3 there is a large drop in Relative_eig (from 0.12 to 0.03). Therefore, the first 3 PCos will be extracted to represent the phylogenetic relatedness of accessions #own


#This chunk does some data structure transformations, which is required for the glm functions to run properly:

#including cultivated barley (CB), wild barley (WB), AnnHord (AH) and PerHord (PH)
dta=dtaPheno #renaming dtapheno to fit naming in original code for easy downstream analysis #


# match the names in the dta table and the PCos
dta <- dta[match(names(res_pcoa$vectors[,1]),dta$accession),]
# add PCos to dta
dta$PCo1 <- res_pcoa$vectors[,1]
dta$PCo2 <- res_pcoa$vectors[,2]
dta$PCo3 <- res_pcoa$vectors[,3]
dta$PCo4 <- res_pcoa$vectors[,4]
dta$PCo5 <- res_pcoa$vectors[,5]
dta$PCo6 <- res_pcoa$vectors[,6]
dta$PCo7 <- res_pcoa$vectors[,7]
dta$PCo8 <- res_pcoa$vectors[,8]
dta$PCo9 <- res_pcoa$vectors[,9]
dta$PCo10 <- res_pcoa$vectors[,10]

dta$PCo11 <- res_pcoa$vectors[,11]
dta$PCo12 <- res_pcoa$vectors[,12]
dta$PCo13 <- res_pcoa$vectors[,13]
dta$PCo14 <- res_pcoa$vectors[,14]
dta$PCo15 <- res_pcoa$vectors[,15]
dta$PCo16 <- res_pcoa$vectors[,16]
dta$PCo17 <- res_pcoa$vectors[,17]
dta$PCo18 <- res_pcoa$vectors[,18]
dta$PCo19 <- res_pcoa$vectors[,19]
dta$PCo20 <- res_pcoa$vectors[,20]

dta$PCo21 <- res_pcoa$vectors[,21]
dta$PCo22 <- res_pcoa$vectors[,22]
dta$PCo23 <- res_pcoa$vectors[,23]
dta$PCo24 <- res_pcoa$vectors[,24]
dta$PCo25 <- res_pcoa$vectors[,25]
dta$PCo26 <- res_pcoa$vectors[,26]
dta$PCo27 <- res_pcoa$vectors[,27]
dta$PCo28 <- res_pcoa$vectors[,28]
dta$PCo29 <- res_pcoa$vectors[,29]
dta$PCo30 <- res_pcoa$vectors[,30]

dta$PCo31 <- res_pcoa$vectors[,31]
dta$PCo32 <- res_pcoa$vectors[,32]
dta$PCo33 <- res_pcoa$vectors[,33]
dta$PCo34 <- res_pcoa$vectors[,34]
dta$PCo35 <- res_pcoa$vectors[,35]
dta$PCo36 <- res_pcoa$vectors[,36]
dta$PCo37 <- res_pcoa$vectors[,37]
dta$PCo38 <- res_pcoa$vectors[,38]
dta$PCo39 <- res_pcoa$vectors[,39]
#dta$PCo40 <- res_pcoa$vectors[,40]
#dta$PCo41 <- res_pcoa$vectors[,41]


# for some reason, all variables are characters. change numbers to numeric 
for(i in 8:ncol(dta)){ #make numeric beginning column 8 of dta
  dta[,i] <- as.numeric(dta[,i])
}
# convert lifeform to factor
dta$life_form <- as.factor(dta$life_form)
# check
head(dta)

#rename lifeform
names(dta)[5] <-"lifeform"


write.csv(
  dta,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/phenos.blups.with.all.pcoas.csv",
  row.names = FALSE
)

#now perform the species niche overlap analysis using the fitted values of pcoa

#-------------------------------------------------------------------------------#
# ALL ACCESSIONS INCLUDING CULTIVATED BARLEY
#-------------------------------------------------------------------------------#

#install.packages("dynRB")
library(dynRB)
library(ggplot2)
library(reshape2)
library(vegan)
library("tidyverse")

library(RColorBrewer)
#read data

all_39_pcoas <- read.csv(
  "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/phenos.blups.with.all.pcoas.csv"
) %>% 
  #filter(life_form=="A")%>% 
  #filter(life_form=="P")%>% 
  dplyr::select(lifeform, #either use life_form, species.short
                PCo1, PCo2,PCo3,PCo4,PCo5,PCo6,PCo7,PCo8,PCo9,PCo10,
                PCo11,PCo12,PCo13,PCo14,PCo15,PCo16,PCo17,PCo18,PCo19,PCo20,
                PCo21,PCo22,PCo23,PCo24,PCo25,PCo26,PCo27,PCo28,PCo29,PCo30,
                PCo31,PCo32,PCo33,PCo34,PCo35,PCo36,PCo37,PCo38,PCo39)# 




#Formatting data for use in dynRB
#data(all_25_phenos)
head(all_39_pcoas)[,1:5]

#Quantification of size and overlap of n-dimensional hypervolumes

#51 for reliable results, use steps = 201
r <- dynRB_VPa(all_39_pcoas, steps = 201)#51

res <- r$result
#res[1:6, 1:5]#help
res[1:4, 1:5]#own

#res[1:6, c(1:2, 6:11)]#help
res[1:4, c(1:2, 6:11)]#own


#Quantification of overlaps per dimension

r <- dynRB_Pn(all_39_pcoas, steps = 201)#51

head(r$result)


#Quantification of sizes per dimension

r <- dynRB_Vn(all_39_pcoas, steps = 201)#51
head(r$result)

#Transformation of the output (to matrix format)

r <- dynRB_VPa(all_39_pcoas, steps = 201)#51
# aggregation method product  
om1 <- reshape(r$result[,1:3], direction="wide", idvar="V1", timevar="V2") 
#aggregation method mean  
om2 <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
#aggregation method gmean  
om3 <- reshape(r$result[,c(1,2,5)], direction="wide", idvar="V1", timevar="V2") 

om1

#Evaluation of the asymmetry in overlaps

r <- dynRB_VPa(all_39_pcoas, steps = 201)#51
#aggregation method mean  
om <- reshape(r$result[,c(1,2,4)], direction="wide", idvar="V1", timevar="V2") 
mantel(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)])), permutations = 1000)
plot(as.dist(om[2:ncol(om)]), as.dist(t(om[2:ncol(om)]))) 

#Visualization of overlaps using heatmaps

r <- dynRB_VPa(all_39_pcoas, steps = 201)#51  #main function of dynRB to calculate size and overlap of hypervolumes
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'
is.numeric(Overlap)
Result2 <- cbind(result, Overlap)
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black")


#In this example the hypervolumes of only one species pair do overlap, the remaining 
#species do not share space in the hypervolume (see also Fig. 4 in Junker et al. 2016).
#The following code will result in a similar heatmap with customized settings

r <- dynRB_VPa(all_39_pcoas, steps = 201)#51  
theme_change <- theme(
  plot.background = element_blank(),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  axis.line = element_blank(),
  axis.ticks = element_blank(),
  axis.text.x = element_text(colour="black", size = rel(1.5), angle=35, hjust = 1),
  axis.text.y = element_text(colour="black", size = rel(1.5)),
  axis.title.x = element_blank(),
  axis.title.y = element_blank()
)
result <- r$result
Overlap <- as.numeric(ifelse(result$V1 == result$V2, "NA", result$port_prod))  


#########################################
# 'result$port_prod' may be changed to 'result$port_mean' or 'result$port_gmean'#own break removed 
is.numeric(Overlap)
Result2<-cbind(result, Overlap)
#breaks <- seq(min(Overlap, na.rm=TRUE),max(Overlap, na.rm=TRUE),  
 #             by=round(max(Overlap, na.rm=TRUE)/10, digits=3))#10
breaks <- seq(min(Overlap, na.rm = TRUE),
              max(Overlap, na.rm = TRUE),
              by = signif(max(Overlap, na.rm = TRUE)/10, 3))
col1 <- colorRampPalette(c("white", "navyblue")) #define color gradient
ggplot(Result2, aes(x = V1, y = V2)) +
  geom_tile(data = subset(Result2, !is.na(Overlap)), aes(fill = Overlap), color="black") +
  geom_tile(data = subset(Result2,  is.na(Overlap)), fill = "lightgrey", color="black") +
  scale_fill_gradientn(colours=col1(8), guide="colorbar",  #
                       limits=c(min(Overlap, na.rm=TRUE),max(Overlap, na.rm=TRUE))) +
  theme_change


write.csv(
  Result2,
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/results_niche_overlap_genetic_annual_perennial_with_bar.csv",
  row.names = FALSE
)

# library
library(ggplot2)

#pdf("trait_vol_annual_perennial_with_bar.pdf", width = 12)
varplot2 <-
  ggplot(Result2, aes(fill=V1, y=vol_V1_gmean, x=V1)) + 
  geom_bar(stat="identity")+
  ylab("Trait hypervolume")+
  xlab("")+
  scale_fill_manual(name = "Life history",
                    labels = c("A"="Annual", "P"="Perennial"),
                    values = c("#d8b365", "#5ab4ac"))+
  #scale_fill_manual(values = c("#d8b365","#5ab4ac"))+
  theme_classic (base_size =13) +
  theme(axis.text.x=element_text(size=11,  hjust=0.5, vjust = 0.5))#angle = 90,
varplot2
#dev.off()

ggsave(
  file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/trait_hypervolume/trait_vol_annual_perennial_with_bar_genetic_data.pdf",
  plot = varplot,
  width = 900,
  height = 1000,
  units = "px",
  dpi = 300,
  bg = "transparent"
)



############################################################
# Trait-space overlap, PERMANOVA and dispersion analysis
# Annual vs Perennial groups
############################################################


############################
# 1. Hypervolume overlap test
############################

library(dynRB)
library(dplyr)


# Observed overlap
obs <- dynRB_VPa(
  all_25_phenos,
  steps = 201
)


obs_overlap <- obs$result %>%
  filter(V1 == "A", V2 == "P") %>%
  pull(port_mean)


cat("Observed overlap =", obs_overlap, "\n")



# Generate null distribution

set.seed(123)

nperm <- 999

perm_overlap <- numeric(nperm)


for(i in 1:nperm){
  
  if(i %% 50 == 0){
    print(paste("Permutation", i, "of", nperm))
  }
  
  
  perm_dat <- all_25_phenos
  
  # Randomize life-form labels
  perm_dat$life_form <- sample(perm_dat$life_form)
  
  
  tmp <- dynRB_VPa(
    perm_dat,
    steps = 201
  )
  
  
  perm_overlap[i] <- tmp$result %>%
    filter(V1 == "A", V2 == "P") %>%
    pull(port_mean)
  
}



# Permutation p-value

p_value <- (sum(perm_overlap <= obs_overlap) + 1) /
  (nperm + 1)


cat("Permutation p-value =", p_value, "\n")



# Null distribution plot

hist(
  perm_overlap,
  breaks = 30,
  main = "Null distribution of trait-space overlap",
  xlab = "Overlap"
)

abline(
  v = obs_overlap,
  col = "red",
  lwd = 3
)



############################################################
# 2. PERMANOVA
############################################################


library(vegan)


# Select traits and standardize
traits <- all_25_phenos %>%
  dplyr::select(-life_form) %>%
  scale()



# Euclidean distance matrix

dist.mat <- vegdist(
  traits,
  method = "euclidean"
)



# PERMANOVA

perm_result <- adonis2(
  traits ~ life_form,
  data = all_25_phenos,
  method = "euclidean",
  permutations = 999
)


perm_result



############################################################
# 3. Test multivariate dispersion
############################################################


disp <- betadisper(
  dist.mat,
  all_25_phenos$life_form
)


# ANOVA test

anova(disp)


# Permutation test

disp_perm <- permutest(
  disp,
  permutations = 999
)


disp_perm



############################################################
# 4. PCoA plot showing trait-space separation
############################################################


library(ape)
library(ggplot2)



# PCoA

pcoa <- ape::pcoa(dist.mat)



# Extract coordinates

pcoa_df <- data.frame(
  Axis1 = pcoa$vectors[,1],
  Axis2 = pcoa$vectors[,2],
  life_form = all_25_phenos$life_form
)



# Variance explained

var1 <- round(
  pcoa$values$Relative_eig[1] * 100,
  1
)

var2 <- round(
  pcoa$values$Relative_eig[2] * 100,
  1
)



# PCoA plot

p1 <- ggplot(
  pcoa_df,
  aes(
    x = Axis1,
    y = Axis2,
    colour = life_form
  )
) +
  
  geom_point(
    size = 4,
    alpha = 0.8
  ) +
  
  stat_ellipse(
    aes(fill = life_form),
    geom = "polygon",
    alpha = 0.15,
    colour = NA
  ) +
  
  stat_ellipse(
    linewidth = 0.8
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = paste0("PCoA1 (", var1, "%)"),
    y = paste0("PCoA2 (", var2, "%)"),
    colour = "Life form",
    fill = "Life form"
  ) +
  
  theme(
    legend.position = "right",
    axis.line = element_line(linewidth = 0.5),
    text = element_text(colour = "black")
  )



p1



############################################################
# 5. Betadisper plot
############################################################


disp_df <- data.frame(
  Distance = disp$distances,
  life_form = all_25_phenos$life_form
)



p2 <- ggplot(
  disp_df,
  aes(
    x = life_form,
    y = Distance,
    fill = life_form
  )
) +
  
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    colour = "black"
  ) +
  
  geom_jitter(
    width = 0.1,
    size = 2,
    alpha = 0.7
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  labs(
    x = "",
    y = "Distance to centroid"
  ) +
  
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black")
  )



p2



############################################################
# 6. Save publication figures
############################################################


ggsave(
  "PCoA_trait_space_annual_vs_perennial.pdf",
  p1,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)


ggsave(
  "Betadisper_trait_dispersion_annual_vs_perennial.pdf",
  p2,
  width = 5,
  height = 5,
  units = "in",
  dpi = 600
)