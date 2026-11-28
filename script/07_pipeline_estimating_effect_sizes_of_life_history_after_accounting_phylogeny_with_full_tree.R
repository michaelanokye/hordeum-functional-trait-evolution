
# ============================================================
# Estimating effect sizes of life history after accounting
# for phylogeny
# Michael Anokye
# 12 Dec 2023
# ============================================================

# --- Libraries ---
library(adegenet)
library(scales)
library(RColorBrewer)
library(plyr)
library(tidyverse)
library(car)
library(ggpubr)
library(lme4)
library(lmerTest)
library(emmeans)
library(nlme)
library(afex)
library(viridis)
library(igraph)
library(factoextra)
library(psych)
library(ape)
library(dplyr)
library(phytools)
library(fpc)
library(scatterplot3d)
library(FactoClass)
library(rstatix)
library(ggplot2)
library(flextable)
library(officer)

# --- Working directory ---
setwd("Z:/home/anokye/Doctoral Studies_HHU/Analysis/hordeum_project/2023/ionome/output/lifespan_comparison")

# --- Read phylogenetic tree ---
genTree_raw <- read.tree(
  "06_res---accession_based_ML_tree.newick"
)

# --- Root tree ---
genTree_rooted <- root.phylo(
  genTree_raw,
  node = 92
)

# --- Read phenotype data ---
dtaPheno_raw <- read.csv(
  "02_blup_estimates_all_25_traits_processed.csv"
)

# --- Accessions to exclude ---
accs_to_exclude <- c(
  "Hvul_382",
  "Hbog_90046",
  "Hchi_90118",
  "Hchi_972",
  "Heuc_90342",
  "Hcor_90056",
  "Hcom_1204",
  "Hmut_6547",
  "Hmur_6544"
)

dtaPheno <- dtaPheno_raw %>%
  filter(!accession %in% accs_to_exclude)

# --- Read phenotype-gene dictionary ---
accDict <- read.csv(
  "03_pheno-gene_dictionary_new.csv"
)

accDict <- accDict %>%
  filter(!is.na(gene.acc))

# --- Keep phenotypes represented in dictionary ---
dtaPheno <- dtaPheno %>%
  filter(accession %in% accDict$pheno.acc)

# --- Replace phenotype accession with genetic accession ---
dtaPheno$accession <- accDict$gene.acc[
  match(dtaPheno$accession, accDict$pheno.acc)
]

# --- Keep only tree accessions represented in phenotype data ---
accs_to_keep <- genTree_rooted$tip.label[
  !genTree_rooted$tip.label %in% unique(dtaPheno$accession)
]

genTree <- drop.tip(
  genTree_rooted,
  accs_to_keep
)

# --- Clean phenotype data ---
dta_clean <- dtaPheno

dta_clean$life_form <- factor(
  dta_clean$life_form,
  levels = c("P", "A"),
  labels = c("Perennial", "Annual")
)

# --- Check tree/data overlap ---
common_accs <- intersect(
  genTree$tip.label,
  dta_clean$accession
)

dta_clean <- dta_clean %>%
  filter(accession %in% common_accs)

genTree <- drop.tip(
  genTree,
  setdiff(genTree$tip.label, common_accs)
)

# --- Remove duplicate accessions ---
dta_clean <- dta_clean %>%
  distinct(accession, .keep_all = TRUE)

# --- Reorder phenotype data to tree order ---
dta_clean <- dta_clean[
  match(genTree$tip.label, dta_clean$accession),
]

# --- Verify exact tree/data matching ---
stopifnot(
  identical(
    genTree$tip.label,
    dta_clean$accession
  )
)

# ============================================================
# Trait data
# ============================================================

# --- Trait matrix ---
Y <- dta_clean %>%
  select(
    fla,
    ll,
    lw,
    hgt,
    sb.dw,
    cd.base,
    sb.har,
    sla,
    fl.n,
    fl.c,
    fl.cnr,
    dth.ar,
    fn,
    spl,
    rb.har,
    grn.n,
    grn.c,
    grn.cnr,
    seed.length,
    seed.width,
    seed.lwr,
    seed.area,
    tgw,
    seed.circ,
    hi
  )

# --- Trait order ---
custom_trait_order <- c(
  "fla",
  "ll",
  "lw",
  "hgt",
  "sb.dw",
  "cd.base",
  "sb.har",
  "sla",
  "fl.n",
  "fl.c",
  "fl.cnr",
  "dth.ar",
  "fn",
  "spl",
  "rb.har",
  "grn.n",
  "grn.c",
  "grn.cnr",
  "seed.length",
  "seed.width",
  "seed.lwr",
  "seed.area",
  "tgw",
  "seed.circ",
  "hi"
)

# --- Trait labels ---
trait_labels <- c(
  fla = "Flag leaf area",
  ll = "Flag leaf length",
  lw = "Flag leaf width",
  hgt = "Plant height",
  sb.dw = "Dry shoot biomass",
  cd.base = "Culm diameter at base",
  sb.har = "Shoot biomass at harvest",
  sla = "Specific leaf area",
  fl.n = "Flag leaf nitrogen",
  fl.c = "Flag leaf carbon",
  fl.cnr = "Flag leaf C:N ratio",
  dth.ar = "Days to flowering",
  fn = "Floret number",
  spl = "Spike length",
  rb.har = "Reproductive biomass at harvest",
  grn.n = "Grain nitrogen",
  grn.c = "Grain carbon",
  grn.cnr = "Grain C:N ratio",
  seed.length = "Grain length",
  seed.width = "Grain width",
  seed.lwr = "Grain L:W ratio",
  seed.area = "Grain area",
  tgw = "Thousand grain weight",
  seed.circ = "Grain circularity",
  hi = "Harvest index"
)

# ============================================================
# PHYLOGENETIC CORRECTION
# ============================================================

# Create corrected-data object while preserving life form
Y_corrected <- data.frame(
  accession = dta_clean$accession,
  life = factor(
    dta_clean$life_form,
    levels = c("Perennial", "Annual")
  )
)

# Correct each trait for phylogeny using the tree
for (trait in custom_trait_order) {
  
  df_trait <- data.frame(
    accession = dta_clean$accession,
    value = Y[[trait]]
  )
  
  # Keep complete observations
  df_trait <- df_trait[
    complete.cases(df_trait$value),
  ]
  
  # Reorder according to the corresponding tree tips
  df_trait <- df_trait[
    match(genTree$tip.label, df_trait$accession),
  ]
  
  df_trait <- df_trait[
    !is.na(df_trait$accession) &
      !is.na(df_trait$value),
  ]
  
  # PGLS model using the phylogenetic covariance structure
  pgls_fit <- gls(
    value ~ 1,
    data = df_trait,
    correlation = corBrownian(
      phy = genTree,
      form = ~ accession
    ),
    method = "ML",
    na.action = na.omit
  )
  
  # Phylogenetically corrected trait values
  corrected_values <- residuals(pgls_fit) +
    as.numeric(coef(pgls_fit)[1])
  
  corrected_df <- data.frame(
    accession = df_trait$accession,
    corrected = as.numeric(corrected_values)
  )
  
  Y_corrected[[trait]] <- corrected_df$corrected[
    match(
      Y_corrected$accession,
      corrected_df$accession
    )
  ]
}

# Preserve Annual/Perennial order
Y_corrected$life <- factor(
  Y_corrected$life,
  levels = c("Perennial", "Annual")
)

# Remove accession after correction
Y_corrected$accession <- NULL

# ============================================================
# Compute Cohen's d, R², and descriptive statistics
# ============================================================

results_list <- lapply(custom_trait_order, function(trait) {
  df <- data.frame(
    lifeform = Y_corrected$life,
    value = Y_corrected[[trait]]
  )
  
  df$lifeform <- factor(df$lifeform, levels = c("Annual", "Perennial"))
  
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
  lm_fit <- lm(
    value ~ lifeform,
    data = df
  )
  
  r2 <- summary(lm_fit)$r.squared
  
  # Merge descriptive and effect size info
  combined <- data.frame(
    Trait = trait_labels[trait],
    Trait_code = trait,
    Mean_Annual =
      summary_stats$mean[
        summary_stats$lifeform == "Annual"
      ],
    SD_Annual =
      summary_stats$sd[
        summary_stats$lifeform == "Annual"
      ],
    N_Annual =
      summary_stats$n[
        summary_stats$lifeform == "Annual"
      ],
    Mean_Perennial =
      summary_stats$mean[
        summary_stats$lifeform == "Perennial"
      ],
    SD_Perennial =
      summary_stats$sd[
        summary_stats$lifeform == "Perennial"
      ],
    N_Perennial =
      summary_stats$n[
        summary_stats$lifeform == "Perennial"
      ],
    Effect_size_d = cd$effsize,
    CI_low = cd$conf.low,
    CI_high = cd$conf.high,
    R2 = r2,
    R2_percent = r2 * 100
  )
  
  # Significance annotation
  combined$Significance <- case_when(
    cd$conf.low > 0 &
      cd$conf.low > 0.5 ~ "***",
    cd$conf.low > 0 &
      cd$conf.low > 0.2 ~ "**",
    cd$conf.low > 0 ~ "*",
    cd$conf.high < 0 &
      cd$conf.high < -0.5 ~ "***",
    cd$conf.high < 0 &
      cd$conf.high < -0.2 ~ "**",
    cd$conf.high < 0 ~ "*",
    TRUE ~ ""
  )
  
  # Direction of effect
  combined$Direction <- ifelse(
    cd$effsize > 0,
    "Annual > Perennial",
    "Perennial > Annual"
  )
  
  # Magnitude of effect size
  combined$Effect_magnitude <- case_when(
    abs(cd$effsize) < 0.20 ~ "Negligible",
    abs(cd$effsize) < 0.50 ~ "Small",
    abs(cd$effsize) < 0.80 ~ "Medium",
    abs(cd$effsize) >= 0.80 ~ "Large",
    TRUE ~ NA_character_
  )
  
  return(combined)
})

# --- Combine and order ---
results_df <- bind_rows(results_list) %>%
  arrange(match(Trait_code, custom_trait_order))

# --- Save detailed results table ---
# write.csv(
#   results_df,
#   "Trait_effect_sizes_detailed.csv",
#   row.names = FALSE
# )



# ============================================================
# Forest plot: Cohen's d
# ============================================================

p <- ggplot(
  results_df,
  aes(
    x = Effect_size_d,
    y = reorder(Trait, Effect_size_d)
  )
) +
  geom_point(
    aes(size = R2_percent),
    color = "#e41a1c"
  ) +
  geom_errorbarh(
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    height = 0.25,
    color = "#e41a1c"
  ) +
  geom_text(
    aes(
      label = Significance,
      x = CI_high + 0.15
    ),
    size = 5
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  labs(
    x = "Cohen's d (Annual vs Perennial, corrected for phylogeny)",
    y = "Trait",
    size = "Partial R² (%)",
    title = "Effect sizes of life history after correcting for phylogeny"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10)
  )

print(p)

# --- Save plots ---
# ggsave(
#   "Effect_sizes_phylo_corrected.pdf",
#   p,
#   width = 10,
#   height = 10,
#   units = "in"
# )

# ggsave(
#   "Effect_sizes_phylo_corrected.jpeg",
#   p,
#   width = 10,
#   height = 10,
#   units = "in",
#   dpi = 300
# )

# ============================================================
# Forest plot: Cohen's d with color coding
# ============================================================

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

# --- Save plot ---
ggsave(
  "../dataset/Fig4.pdf",
  p,
  width = 10,
  height = 10,
  units = "in"
)


# --- Save plot ---
ggsave(
  "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/lm/Fig4.pdf",
  p,
  width = 10,
  height = 10,
  units = "in"
)


# ggsave(
#   "Effect_sizes_phylo_corrected_colored2.jpeg",
#   p,
#   width = 10,
#   height = 10,
#   units = "in",
#   dpi = 300
# )

# ============================================================
# Word table
# ============================================================

results_df <- results_df %>%
  arrange(desc(R2_percent))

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

results_df <- results_df %>%
  mutate(
    Units = trait_units[Trait],
    Mean_Annual_SD = paste0(
      sprintf("%.2f", Mean_Annual),
      " ± ",
      sprintf("%.2f", SD_Annual)
    ),
    Mean_Perennial_SD = paste0(
      sprintf("%.2f", Mean_Perennial),
      " ± ",
      sprintf("%.2f", SD_Perennial)
    ),
    Effect_CI = paste0(
      sprintf("%.2f", Effect_size_d),
      " [",
      sprintf("%.2f", CI_low),
      ", ",
      sprintf("%.2f", CI_high),
      "]"
    ),
    R2_fmt = sprintf(
      "%.1f",
      R2_percent
    )
  ) %>%
  select(
    Trait,
    Units,
    Mean_Annual_SD,
    Mean_Perennial_SD,
    Effect_CI,
    Effect_magnitude,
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
    "Magnitude" = Effect_magnitude,
    "Significance" = Significance,
    "Partial R² (%)" = R2_fmt,
    "Direction" = Direction
  )

# --- Create flextable ---
ft <- flextable(results_df) %>%
  autofit() %>%
  theme_booktabs() %>%
  align(
    align = "center",
    part = "all"
  ) %>%
  align(
    j = "Trait",
    align = "left",
    part = "all"
  ) %>%
  set_table_properties(
    width = 1,
    layout = "autofit"
  ) %>%
  bold(part = "header") %>%
  fontsize(
    size = 10,
    part = "body"
  ) %>%
  fontsize(
    size = 11,
    part = "header"
  ) %>%
  color(
    i = ~ Direction == "Annual > Perennial",
    color = "#d8b365"
  ) %>%
  color(
    i = ~ Direction == "Perennial > Annual",
    color = "#5ab4ac"
  )

# --- Export Word table in landscape ---
doc <- read_docx() %>%
  body_add_par(
    "Table X. Comparison of traits between annual and perennial accessions after correcting for phylogeny.",
    style = "heading 1"
  ) %>%
  body_add_par(
    "Traits are ranked by descending partial R². Means are presented as mean ± standard deviation (SD). Effect sizes are given as Cohen’s d with 95% confidence intervals; positive values indicate higher mean values in annuals.",
    style = "Normal"
  ) %>%
  body_add_flextable(ft) %>%
  body_end_section_landscape()

print(
  doc,
  target = "Z:/shared/Publications/Michael Anokye/submission_no.1/Comments submission 1/lm/TableS6.docx"
)
