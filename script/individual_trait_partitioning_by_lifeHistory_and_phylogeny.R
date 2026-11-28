

# Title: Trait variance partitioning between life history and phylogeny using linear models (standard least-squares method) 

# Author: Michael Anokye
# Date: 27 September 2023 

setwd("Z:/home/anokye/Doctoral Studies_HHU/Analysis/hordeum_project/2023/ionome/output/lifespan_comparison")



library(ape)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(car)
library(adephylo)

############################################################
# 1. DATA + TREE
############################################################

#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")
genTree_raw <- read.tree("06_res---accession_based_ML_tree.newick")

genTree_rooted <- root.phylo(genTree_raw, node = 92)

dtaPheno_raw <- read.csv("02_blup_estimates_all_25_traits_processed.csv")

missing.traits <- c("Hmut_6547","Hcor_90056","Hmur_6544","Hcom_1204")
dtaPheno_raw <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits,]

#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")
accDict <- read.csv("03_pheno-gene_dictionary_new.csv")

accDict <- accDict[!is.na(accDict$gene.acc),]

dtaPheno <- dtaPheno_raw[dtaPheno_raw$accession %in% accDict$pheno.acc,]

for(i in 1:nrow(dtaPheno)){
  dtaPheno[i,1] <- accDict[which(dtaPheno[i,1] == accDict$pheno.acc),2]
}

accs_drop <- genTree_rooted$tip.label[
  !genTree_rooted$tip.label %in% unique(dtaPheno$accession)
]

genTree <- drop.tip(genTree_rooted, accs_drop)

############################################################
# 2. PCoA PHYLOGENY
############################################################

#pat_dist <- adephylo::distTips(genTree, tips="all", method="patristic", useC=TRUE)
pat_dist <- cophenetic.phylo(genTree)
res_pcoa <- ape::pcoa(pat_dist)

res_pcoa$values$Relative_eig * 100
res_pcoa$values$Relative_eig[1:3] * 100



dta <- dtaPheno
dta <- dta[match(names(res_pcoa$vectors[,1]), dta$accession),]



dta$PCo1 <- res_pcoa$vectors[,1]
dta$PCo2 <- res_pcoa$vectors[,2]
dta$PCo3 <- res_pcoa$vectors[,3]

names(dta)[names(dta) == "life_form"] <- "lifeform"
dta$lifeform <- as.factor(dta$lifeform)

############################################################
# 3. TRAITS + ORDER + LABELS
############################################################

trait_order <- c(
  "fla","ll","lw","hgt","sb.dw","cd.base","sb.har","sla","fl.n","fl.c",
  "fl.cnr","dth.ar","fn","spl","rb.har","grn.n","grn.c","grn.cnr",
  "seed.length","seed.width","seed.lwr","seed.area","tgw","seed.circ","hi"
)

trait_labels <- c(
  fla="Flag leaf area",
  ll="Flag leaf length",
  lw="Flag leaf width",
  hgt="Plant height",
  sb.dw="Dry shoot biomass",
  cd.base="Stem diameter at base",
  sb.har="Shoot biomass at harvest",
  sla="Specific leaf area",
  fl.n="Flag leaf nitrogen",
  fl.c="Flag leaf carbon",
  fl.cnr="Flag leaf C:N ratio",
  dth.ar="Days to flowering",
  fn="Floret number",
  spl="Spike length",
  rb.har="Reproductive biomass at harvest",
  grn.n="Grain nitrogen",
  grn.c="Grain carbon",
  grn.cnr="Grain C:N ratio",
  seed.length="Grain length",
  seed.width="Grain width",
  seed.lwr="Grain L:W ratio",
  seed.area="Grain area",
  tgw="Thousand grain weight",
  seed.circ="Grain circularity",
  hi="Harvest index"
)

############################################################
# 4. STARS FUNCTION
############################################################

get_star <- function(p){
  if(is.na(p)) ""
  else if(p < 0.001) "***"
  else if(p < 0.01) "**"
  else if(p < 0.05) "*"
  else ""
}

############################################################
# 5. ANALYSIS (AIC + MODEL STORAGE + VARIANCE)
############################################################

results <- map_dfr(trait_order, function(tr){
  
  if(!tr %in% names(dta)) return(NULL)
  
  y <- suppressWarnings(as.numeric(dta[[tr]]))
  
  df <- dta %>%
    mutate(y = y) %>%
    filter(is.finite(y), !is.na(y))
  
  if(nrow(df) < 10) return(NULL)
  
  # ---------------- MODELS ----------------
  m0 <- lm(y ~ lifeform, data=df)
  m1 <- lm(y ~ lifeform + PCo1, data=df)
  m2 <- lm(y ~ lifeform + PCo1 + PCo2, data=df)
  m3 <- lm(y ~ lifeform + PCo1 + PCo2 + PCo3, data=df)
  
  models <- list(m0,m1,m2,m3)
  
  best_i <- which.min(sapply(models, AIC))
  best_model <- models[[best_i]]
  
  # ---------------- VARIANCE ----------------
  a <- car::Anova(best_model, type=2)
  
  ss <- a$`Sum Sq`
  names(ss) <- rownames(a)
  total <- sum(ss, na.rm=TRUE)
  
  life_var <- if("lifeform" %in% names(ss)) ss["lifeform"] else 0
  phy_var  <- sum(ss[grep("PCo", names(ss))], na.rm=TRUE)
  resid    <- ss["Residuals"]
  
  # ---------------- TESTS ----------------
  m_life_null <- update(best_model, . ~ . - lifeform)
  p_life <- anova(m_life_null, best_model)$`Pr(>F)`[2]
  
  m_phy_null <- lm(update(formula(best_model), . ~ lifeform), data=df)
  p_phy <- anova(m_phy_null, best_model)$`Pr(>F)`[2]
  
  data.frame(
    trait = tr,
    
    best_model = paste0("m", best_i - 1),
    model_formula = deparse(formula(best_model)),
    
    lifeform_var = life_var/total,
    phylogeny_var = phy_var/total,
    residual_var = resid/total,
    
    p_life = p_life,
    p_phy = p_phy
  )
})

############################################################
# 6. ORDER + LABELS FIX
############################################################

results$trait <- factor(results$trait, levels = trait_order)

results$trait_full <- factor(
  trait_labels[as.character(results$trait)],
  levels = trait_labels[trait_order]
)

results$star_life <- sapply(results$p_life, get_star)
results$star_phy  <- sapply(results$p_phy, get_star)

############################################################
# 7. PLOT DATA
############################################################

plot_df <- results %>%
  dplyr::select(trait_full, lifeform_var, phylogeny_var, residual_var) %>%
  pivot_longer(cols=c(lifeform_var, phylogeny_var, residual_var),
               names_to="source",
               values_to="variance") %>%
  mutate(source = case_when(
    source == "lifeform_var" ~ "Lifeform",
    source == "phylogeny_var" ~ "Phylogeny",
    source == "residual_var" ~ "Residual"
  ))

############################################################
# 8. FINAL PLOT
############################################################

p <- ggplot(plot_df, aes(x=trait_full, y=variance, fill=source)) +
  geom_bar(stat="identity", position="stack") +
  
  geom_text(
    data=results,
    aes(x=trait_full, y=0.95,
        label=paste0(star_life, "/", star_phy)),
    inherit.aes=FALSE,
    size=3
  ) +
  
  scale_fill_manual(values=c(
    "Lifeform"="skyblue",
    "Phylogeny"="lightyellow",
    "Residual"="grey80"
  )) +
  
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1),
    panel.grid.major.x = element_blank()
  ) +
  
  labs(
    x="Traits",
    y="Proportion of Variance Explained",
    fill="Component"
  )
print(p)

# save plot
ggsave(
  filename = "lm/variance_part_lifehistory_phylogeny.pdf",
  plot = p,
  width = 14,
  height = 7
)

write.csv(results,
          file = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/lm/variance_partition_results.csv",
          row.names = FALSE)
