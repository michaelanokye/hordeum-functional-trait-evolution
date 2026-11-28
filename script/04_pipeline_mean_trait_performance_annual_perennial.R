
# Title: Comparing mean trait performance across life history groups using blup-adjusted means

# Author: Michael Anokye
# Date: 24 October 2024

rm(list = ls()) # clear r environment


# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

#=============================================#
# LIBRARIES
#=============================================#

library(tidyverse)
library(ggpubr)
library(rstatix)
library(agricolae)
library(cowplot)
#library(here)

#=============================================#
# DATA
#=============================================#

data <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv") %>% 
  dplyr::select(accession, species.short, guide, life_form, ecotype, genus,
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,  
                dth.ar,fn,spl,rb.har,
                grn.n, grn.c, grn.cnr,seed.length, 
                seed.width, seed.lwr,seed.area, tgw,seed.circ, hi)


# Remove accessions having NAs for individual traits

# note: accessions ("Hcor_90056", "Hmut_6547", "Hmur_6544") were removed from the "blup_estimates_all_25_traits.csv" dataset 
# also removed c("Hvul_382", "Hcom_1204")) because Hcom_1204 (a lot of missing data) and Hvul_382 (never used because of absence from tree) 

# double check if these accessions are removed from "blup_estimates_all_25_traits.csv" dataset (sanity check)
data <- data %>%
  dplyr::filter(!accession %in% c("Hvul_382", "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544")) # Hcom_1204 was never used in my data and Hvul_384 (never used because of absence from tree)



colnames(data)[3] <- "group" # replace guide with group
#colnames(data)[6] <- "color" # replace genus with color


#=============================================#
# FACTOR ORDER
#=============================================#

data$group <- factor(data$group,
                     levels = c("Cultivated","Wild","AnnHord","PerHord"))

#=============================================#
# LABELS (PLAIN TEXT ONLY)
#=============================================#

data$GroupLabel <- factor(
  data$group,
  levels = c("Cultivated","Wild","AnnHord","PerHord"),
  labels = c("Cultivated barley",
             "Wild barley",
             "Annual Hordeum",
             "Perennial Hordeum")
)

#=============================================#
# COLORS
#=============================================#

guide_colors <- c(
  "Cultivated barley" = "#d8b365",
  "Wild barley" = "#d8b365",
  "Annual Hordeum" = "#d8b365",
  "Perennial Hordeum" = "#5ab4ac"
)

#=============================================#
# DISPLAY LABELS (WITH ITALICS)
#=============================================#

label_expr <- c(
  "Cultivated barley" = "Cultivated barley",
  "Wild barley" = "Wild barley",
  "Annual Hordeum" = expression("Annual " * italic(Hordeum)),
  "Perennial Hordeum" = expression("Perennial " * italic(Hordeum))
)

#=============================================#
# TRAIT LABELS
#=============================================#

trait_labels <- c(
  fla = expression("Flag leaf area (cm"^2*")"),
  ll = "Flag leaf length (cm)",
  lw = "Flag leaf width (cm)",
  hgt = "Plant height (cm)",
  sb.dw = "Dry shoot biomass after 30 days (g)",
  cd.base = "Stem diameter at the base (mm)",
  sb.har = "Shoot biomass at harvest (g)",
  sla = expression("Specific leaf area (cm"^2~mg^-1*")"),
  fl.n = "Flag leaf nitrogen (%)",
  fl.c = "Flag leaf carbon (%)",
  fl.cnr = "Flag leaf carbon-to-nitrogen ratio",
  dth.ar = "Days to flowering",
  fn = "Floret number",
  spl = "Spike length (cm)",
  rb.har = "Reproductive biomass (g)",
  grn.n = "Grain nitrogen (%)",
  grn.c = "Grain carbon (%)",
  grn.cnr = "Grain carbon-to-nitrogen ratio",
  seed.length = "Grain length (mm)",
  seed.width = "Grain width (mm)",
  seed.lwr = "Grain length-to-width ratio",
  seed.area = expression("Grain area (mm"^2*")"),
  tgw = "Thousand-grain weight (g)",
  seed.circ = "Grain circularity",
  hi = "Harvest index"
)

traits <- names(trait_labels)

#=============================================#
# FUNCTION
#=============================================#

plot_trait <- function(trait_name, show_x = FALSE) {
  
  df <- data %>% filter(!is.na(.data[[trait_name]]))
  
  if(trait_name %in% c("hi","rb.har")) {
    df <- df %>%
      mutate(!!trait_name := ifelse(group == "Cultivated", NA, .data[[trait_name]]))
  }
  
  model <- aov(as.formula(paste(trait_name, "~ group")), data = df)
  lsd <- LSD.test(model, "group", p.adj = "none")
  
  sig <- lsd$groups %>%
    rownames_to_column("group") %>%
    select(group, groups)
  
  max_vals <- df %>%
    group_by(group) %>%
    summarise(Max = max(.data[[trait_name]], na.rm = TRUE))
  
  stats <- left_join(sig, max_vals, by = "group")
  plot_data <- left_join(df, stats, by = "group")
  
  plot_data$GroupLabel <- factor(
    plot_data$group,
    levels = c("Cultivated","Wild","AnnHord","PerHord"),
    labels = names(label_expr)
  )
  
  stats$GroupLabel <- factor(
    stats$group,
    levels = c("Cultivated","Wild","AnnHord","PerHord"),
    labels = names(label_expr)
  )
  
  p <- ggplot(plot_data,
              aes(x = GroupLabel,
                  y = .data[[trait_name]],
                  fill = GroupLabel)) +
    
    geom_violin(trim = FALSE, alpha = 0.85, na.rm = TRUE) +
    geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA, na.rm = TRUE) +
    geom_jitter(width = 0.08, size = 0.8, alpha = 0.35, na.rm = TRUE) +
    
    geom_text(data = stats,
              aes(x = GroupLabel, y = Max, label = groups),
              vjust = -0.6, size = 4.2) +
    
    scale_x_discrete(labels = label_expr) +
    scale_fill_manual(values = guide_colors, labels = label_expr) +
    
    labs(x = "", y = trait_labels[[trait_name]]) +
    
    theme_classic(base_size = 14) +
    theme(
      legend.position = "none",
      axis.text.x = if(show_x)
        element_text(size = 11, angle = 25, hjust = 1)
      else
        element_blank(),
      axis.ticks.x = if(show_x) element_line() else element_blank(),
      axis.text.y = element_text(size = 12),
      axis.title.y = element_text(size = 14)
    )
  
  if(trait_name %in% c("hi","rb.har")) {
    p <- p +
      annotate("text",
               x = 1,
               y = max(df[[trait_name]], na.rm = TRUE),
               label = "n.d.",
               vjust = -0.5,
               size = 4.5)
  }
  
  return(p)
}

#=============================================#
# GENERATE PLOTS
#=============================================#

ncol <- 5
n <- length(traits)
panel_labels <- letters[1:n]

plots <- lapply(seq_along(traits), function(i) {
  
  show_x <- i > (n - ncol)
  
  p <- plot_trait(traits[i], show_x)
  
  p + annotate("text",
               x = -Inf, y = Inf,
               label = panel_labels[i],
               hjust = -0.5, vjust = 1.5,
               size = 5, fontface = "bold")
})

#=============================================#
# COMBINE + SAVE
#=============================================#

combined_plot <- plot_grid(plotlist = plots, ncol = ncol, align = "hv")

print(combined_plot)

ggsave("../dataset/Fig2_f-ad.pdf",
       combined_plot,
       width = 20,
       height = 15)
