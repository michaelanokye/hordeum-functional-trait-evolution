
# ==========================================================
# RDA variance partitioning:
# Environment vs. Phylogeny effects on trait variation
# ==========================================================

library(vegan)
library(tidyverse)


# Set the working directory
setwd("Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/rda")

# Check that the working directory is correct
getwd()


# ----------------------------------------------------------
# Load and preprocess data
# ----------------------------------------------------------

dtaPheno_raw <- read.csv("Final_data_for_analysis_growth_with_env_processed2.csv") %>%
  dplyr::select(
    accession, genus, life_form, ecotype,
    fla, ll, lw, hgt, sb.dw, cd.base, sb.har,
    sla, fl.n, fl.c, fl.cnr, dth.ar, fn, spl, rb.har,
    grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
    seed.area, tgw, seed.circ, hi,
    Bio3_T, Bio4_T, Bio8_T, Bio9_T, Bio17_P, Bio19_P,
    PC1, PC2, PC3
  ) %>%
  filter(!accession %in% c("Hmur_6544", "Hcor_90056", "Hmut_6547"))

# ----------------------------------------------------------
# Define response and predictor matrices
# ----------------------------------------------------------

traits <- dtaPheno_raw[, 5:29]

env <- dtaPheno_raw[, c(
  "Bio3_T", "Bio4_T", "Bio8_T",
  "Bio9_T", "Bio17_P", "Bio19_P"
)]

phylo <- dtaPheno_raw[, c("PC1", "PC2", "PC3")]

# ----------------------------------------------------------
# Standardize data
# ----------------------------------------------------------

# Standardize traits
traits_scaled <- scale(traits)

# Standardize environmental variables
env_scaled <- as.data.frame(scale(env))

# Keep PCoA axes unscaled
phylo_data <- as.data.frame(phylo)

# Combine predictors
rda_data <- cbind(env_scaled, phylo_data)

# ==========================================================
# ENVIRONMENT ONLY
# ==========================================================

rda_env <- rda(
  traits_scaled ~ Bio3_T + Bio4_T + Bio8_T +
    Bio9_T + Bio17_P + Bio19_P,
  data = rda_data
)

env_R2 <- RsquareAdj(rda_env)
env_p <- anova.cca(rda_env, permutations = 5000)$`Pr(>F)`[1]

# ==========================================================
# ENVIRONMENT | PHYLOGENY
# ==========================================================

rda_env_phy <- rda(
  traits_scaled ~ Bio3_T + Bio4_T + Bio8_T +
    Bio9_T + Bio17_P + Bio19_P +
    Condition(PC1 + PC2 + PC3),
  data = rda_data
)

env_phy_R2 <- RsquareAdj(rda_env_phy)
env_phy_p <- anova.cca(rda_env_phy, permutations = 5000)$`Pr(>F)`[1]

# ==========================================================
# PHYLOGENY ONLY
# ==========================================================

rda_phy <- rda(
  traits_scaled ~ PC1 + PC2 + PC3,
  data = rda_data
)

phy_R2 <- RsquareAdj(rda_phy)
phy_p <- anova.cca(rda_phy, permutations = 5000)$`Pr(>F)`[1]

# ==========================================================
# PHYLOGENY | ENVIRONMENT
# ==========================================================

rda_phy_env <- rda(
  traits_scaled ~ PC1 + PC2 + PC3 +
    Condition(Bio3_T + Bio4_T + Bio8_T +
                Bio9_T + Bio17_P + Bio19_P),
  data = rda_data
)

phy_env_R2 <- RsquareAdj(rda_phy_env)
phy_env_p <- anova.cca(rda_phy_env, permutations = 5000)$`Pr(>F)`[1]

# ==========================================================
# SUMMARY TABLE
# ==========================================================

rda_results <- data.frame(
  Model = c(
    "Trait ~ Env",
    "Trait ~ Env | (Phy)",
    "Trait ~ Phy",
    "Trait ~ Phy | (Env)"
  ),
  Type = c(
    "Simple",
    "Partial",
    "Simple",
    "Partial"
  ),
  R2 = round(c(
    env_R2$r.squared,
    env_phy_R2$r.squared,
    phy_R2$r.squared,
    phy_env_R2$r.squared
  ), 4),
  Adj_R2 = round(c(
    env_R2$adj.r.squared,
    env_phy_R2$adj.r.squared,
    phy_R2$adj.r.squared,
    phy_env_R2$adj.r.squared
  ), 4),
  Variance_percent = round(c(
    env_R2$adj.r.squared,
    env_phy_R2$adj.r.squared,
    phy_R2$adj.r.squared,
    phy_env_R2$adj.r.squared
  ) * 100, 2),
  p_value = signif(c(
    env_p,
    env_phy_p,
    phy_p,
    phy_env_p
  ), 3)
)

print(rda_results)

write.csv(
  rda_results,
  "RDA_variance_partitioning_results.csv",
  row.names = FALSE
)


library(ggplot2)

# Significance labels
rda_results$Significance <- cut(
  rda_results$p_value,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "ns")
)

# Publication labels
rda_results$Model <- factor(
  rda_results$Model,
  levels = rev(c(
    "Trait ~ Env",
    "Trait ~ Env | (Phy)",
    "Trait ~ Phy",
    "Trait ~ Phy | (Env)"
  ))
)

# Plot
p <- ggplot(rda_results,
            aes(x = Model,
                y = Variance_percent,
                fill = Type)) +
  
  geom_col(width = 0.7,
           colour = "black",
           linewidth = 0.4) +
  
  geom_text(aes(label = paste0(round(Variance_percent,1),
                               "% ",
                               Significance)),
            hjust = -0.15,
            size = 5) +
  
  coord_flip() +
  
  scale_fill_manual(values = c(
    "Simple" = "#4C78A8",
    "Partial" = "#F58518"
  )) +
  
  expand_limits(y = max(rda_results$Variance_percent) * 1.18) +
  
  labs(
    x = NULL,
    y = "Adjusted variance explained (%)",
    fill = "Model type"
  ) +
  
  theme_classic(base_size = 15) +
  
  theme(
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    axis.title.y = element_blank(),
    axis.text.y = element_text(face = "bold"),
    panel.border = element_blank()
  )

p

ggsave(
  "Variance_partitioning_RDA.pdf",
  p,
  width = 7,
  height = 4,
  dpi = 600
)

ggsave(
  "Variance_partitioning_RDA.png",
  p,
  width = 7,
  height = 4.8,
  dpi = 600
)


2222222222222222222222

# ================================
# RDA variance partitioning:
# Life history vs Phylogeny effects
# ================================

library(vegan)
library(tidyverse)

# -------------------------------
# Load and preprocess data
# -------------------------------

dtaPheno_raw <- read.csv("Final_data_for_analysis_growth_with_env_processed3.csv") %>%
  dplyr::select(accession, genus, life_form, ecotype,
                fla, ll, lw, hgt, sb.dw, cd.base, sb.har, 
                sla, fl.n, fl.c, fl.cnr, dth.ar, fn, spl, rb.har, 
                grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
                seed.area, tgw, seed.circ, hi, PC1, PC2, PC3
                )

dtaPheno_raw <- dtaPheno_raw %>%
  filter(!accession %in% c("Hmur_6544", "Hcor_90056", "Hmut_6547"))


# -------------------------------
# Define data
# -------------------------------

trait_cols <- 5:29

traits <- dtaPheno_raw[, trait_cols]

life_history <- dtaPheno_raw$life_form

phylo <- dtaPheno_raw[, c("PC1","PC2","PC3")]


# Standardize traits and phylogeny
traits_scaled <- scale(traits)

#phylo_scaled <- as.data.frame(scale(phylo))
phylo_scaled <- as.data.frame(phylo)


# -------------------------------
# Combine predictors
# -------------------------------

rda_data <- data.frame(
  life_form = factor(life_history),
  phylo_scaled
)


# ==========================================================
# 1. LIFE HISTORY EFFECT
# ==========================================================

# Total life history effect
rda_life <- rda(traits_scaled ~ life_form,
                data = rda_data)

#life_total <- RsquareAdj(rda_life)$adj.r.squared
life_total_adj <- RsquareAdj(rda_life)$adj.r.squared
life_total_unadj <- RsquareAdj(rda_life)$r.squared



# Pure life history effect controlling for phylogeny
rda_life_phylo <- rda(traits_scaled ~ life_form +
                        Condition(PC1 + PC2 + PC3),
                      data = rda_data)

#life_pure <- RsquareAdj(rda_life_phylo)$adj.r.squared
life_pure_adj <- RsquareAdj(rda_life_phylo)$adj.r.squared
life_pure_unadj <- RsquareAdj(rda_life_phylo)$r.squared

# ==========================================================
# 2. PHYLOGENETIC EFFECT
# ==========================================================

# Total phylogenetic effect
rda_phylo <- rda(traits_scaled ~ PC1 + PC2 + PC3,
                 data = rda_data)

#phylo_total <- RsquareAdj(rda_phylo)$adj.r.squared
phylo_total_adj <- RsquareAdj(rda_phylo)$adj.r.squared
phylo_total_unadj <- RsquareAdj(rda_phylo)$r.squared


# Pure phylogenetic effect controlling for life history
rda_phylo_life <- rda(traits_scaled ~ PC1 + PC2 + PC3 +
                        Condition(life_form),
                      data = rda_data)

#phylo_pure <- RsquareAdj(rda_phylo_life)$adj.r.squared
phylo_pure_adj <- RsquareAdj(rda_phylo_life)$adj.r.squared
phylo_pure_unadj <- RsquareAdj(rda_phylo_life)$r.squared


# ==========================================================
# 3. Variance partitioning summary
# ==========================================================

variance_results <- data.frame(
  Component = c(
    "Life history (total)",
    "Life history (controlled for phylogeny)",
    "Phylogeny (total)",
    "Phylogeny (controlled for life history)"
  ),
  
  R2_unadjusted = c(
    life_total_unadj,
    life_pure_unadj,
    phylo_total_unadj,
    phylo_pure_unadj
  ),
  
  R2_adjusted = c(
    life_total_adj,
    life_pure_adj,
    phylo_total_adj,
    phylo_pure_adj
  )
)

variance_results$R2_unadjusted_percent <- variance_results$R2_unadjusted * 100
variance_results$R2_adjusted_percent <- variance_results$R2_adjusted * 100

print(variance_results)



# ==========================================================
# 4. Permutation tests
# ==========================================================

anova.cca(rda_life, permutations = 5000)

anova.cca(rda_life_phylo, permutations = 5000)

anova.cca(rda_phylo, permutations = 5000)

anova.cca(rda_phylo_life, permutations = 5000)

# save the permutation test results

# ==========================================================
# 4. Permutation tests
# ==========================================================

life_test <- anova.cca(rda_life, permutations = 5000)
life_pure_test <- anova.cca(rda_life_phylo, permutations = 5000)
phylo_test <- anova.cca(rda_phylo, permutations = 5000)
phylo_pure_test <- anova.cca(rda_phylo_life, permutations = 5000)

# Extract P-values

variance_results$P_value <- c(
  life_test$`Pr(>F)`[1],
  life_pure_test$`Pr(>F)`[1],
  phylo_test$`Pr(>F)`[1],
  phylo_pure_test$`Pr(>F)`[1]
)



# Create significance stars

variance_results$Significance <- cut(
  variance_results$P_value,
  breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
  labels = c("***", "**", "*", "ns")
)


# # Create the plot


library(ggplot2)


p <- ggplot(variance_results,
            aes(Component, R2_adjusted_percent)) +
  
  geom_col(fill = "#4C78A8", width = 0.7) +
  
  geom_text(aes(label = sprintf("%.1f%%", R2_adjusted_percent)),
            vjust = 1.6,
            color = "white",
            fontface = "bold",
            size = 4.5) +
  
  geom_text(aes(y = R2_adjusted_percent + 1,
                label = Significance),
            size = 6,
            fontface = "bold") +
  
  labs(
    x = NULL,
    y = expression("Adjusted "*R^2*" (%)")
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    axis.title.y = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  expand_limits(y = max(variance_results$R2_adjusted_percent) + 5)

# Display
p


ggsave(
  filename = "Figure_RDA_variance_partitioning.pdf",
  plot = p,
  width = 5,
  height = 5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
