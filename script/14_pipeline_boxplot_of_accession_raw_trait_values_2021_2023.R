# Title: Trait means of individual accessions across experimental seasons (raw data) 

# Author: Michael Anokye
# Date: 3 December, 2023

#Version info & packages ####
#version$version.string # R version
#RStudio.Version()$version # R studio version
#Sys.time() # prints out the time and date you ran the code
rm(list=ls(all=TRUE)) #Removes all variables in the global environment


library(plyr) # have to load plyr before dplyr (subsequent packages require dplyr), since if plyr loads after dplyr it messes up some dplyr functions
library(tidyverse)
library(car)
library(Hmisc)
library(corrplot)
library(ggpubr)
library(RColorBrewer)
library(devtools)
library(psych)


# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd("put your own here")
getwd() 

# File upload ####

# INDIVIDUAL SHOOT DATA
comb.shoot <- read.csv("00_all_traits_data_2021_to_2023.csv")%>% # MA_21-23_comb_tidy.csv
  filter(experiment_types=="exp1")%>%
  #filter(exp_sub=="exp1")%>%
  filter(substrate=="ed73")%>%
  filter(years.to.add=="2plus")%>%
  dplyr::select(genus,guide,accession, species.short, life_form,  replicate, substrate, experiment, experiment_types, 
                fla, ll,lw, hgt, sb.dw, cd.base, sb.har,sla,fl.n, fl.c, fl.cnr,  
                dth_after_repotting,fn,spl,rb.har,
                grn.n, grn.c, grn.cnr,seed.length, 
                seed.width, seed.lwr,seed.area, tgw,seed.circ, hi) #can add more traits



# for some reason, some variables are characters. change numbers to numeric 
#for(i in 10:ncol(comb.shoot)){ #make numeric beginning column 10 of dta
 # comb.shoot[,i] <- as.numeric(comb.shoot[,i])
#}

comb.shoot[, 10:34] <- lapply(comb.shoot[, 10:34], function(x) {
  as.numeric(as.character(x))
})


#View(comb.shoot)

# DATA FILTERING for individual trait datasets ####
#commentary for exclusions of some accessions

#Hvul_382, "Hchi_90118", "Hchi_972", Heuc_90342 - was not part of phylogenetic tree (not common between phenotypic and genetic data)
#Hmur_6544, Hcom_1204, Hcor_90056, Hmut_6547 - is missing data between seed and growth or across datasets
#Hbog_90046,Hmur_6849,Hvul_Arta,Hfle_7290, Hpat_6565,Hros_6891,Hros_6892,Hros_90391,Hpat_6881,Hpat_90365,Hpub_8538,Hmut_6546 - data present in only one growth season


acc.to.remove <- c("Hmur_6849","Hvul_Arta","Hfle_7290","Hmut_6546","Hpat_6565","Hpat_6881","Hpat_90365",
                   "Hpub_8538","Hros_6891","Hros_6892", "Hros_90391", 
                   "Hmut_6547", "Hcor_90056", "Hmur_6544","Hcom_1204", 
                   "Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342") #"Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342" 


# FOR GROWTH data
comb.shoot.clean <- comb.shoot[!comb.shoot$accession %in% acc.to.remove,]

# filter each year

data.21 <- filter (comb.shoot.clean, experiment=="MA_21")
data.22 <- filter (comb.shoot.clean, experiment=="MA_22")
data.23 <- filter (comb.shoot.clean, experiment=="MA_23")

# bind data
data.all <- rbind(data.21, data.22, data.23)

#write.csv(data.all, "data.all.csv", row.names = FALSE) 

# order accessions based on life history 

data.all$accession <- factor(data.all$accession, levels=c("Hvul_Morex", "Hvul_Igri", "Hvul_GP","Hvul_4","Hvul_64", "Hvul_369",
                                                          "Hmur_2009","Hmur_6525","Hmur_6527","Hmar_6510",
                                                          "Hmar_90240","Hmar_7294","Hpus_90148","Hpus_2049",
                                                          "Hpus_6888","Heuc_90233","Heuc_8535","Hint_15675",
                                                          "Hint_15676","Hint_6474","Hbog_8519","Hbog_90005",
                                                          "Hbra_6801","Hbra_90009", "Hbra_90222","Hcor_6454",
                                                          "Hcor_6453","Hmut_6545","Hmut_90357", "Hpat_989", 
                                                          "Hpat_2065","Hpub_6583","Hpub_6576","Hpub_2068",
                                                          "Hchi_90119","Hfle_14361","Here_6816","Hste_2021", 
                                                          "Hste_90070","Hste_2041","Hste_90152"), ordered=T)####"Hbog_90046", "Hchi_972", "Hchi_90118","Heuc_90342"


# Load required libraries
library(ggplot2)
library(ggpubr)
library(dplyr)

# Define custom colors for life span categories
colors <- c("#d8b365", "#5ab4ac")  # Brown for Annuals, Teal for Perennials

# Ordered list of traits
traits <- c("fla", "ll", "lw", "hgt", "sb.dw", "cd.base", "sb.har", "sla", "fl.n", "fl.c", "fl.cnr",
            "dth_after_repotting", "fn", "spl", "rb.har", "grn.n", "grn.c", "grn.cnr", "seed.length",
            "seed.width", "seed.lwr", "seed.area", "tgw", "seed.circ", "hi")

# Define y-axis labels with correct units
y_labels <- c(
  expression("Leaf area (cm"^2 * ")"),
  "Leaf length (cm)", "Leaf width (cm)", "Plant height (cm)", "Dry Shoot biom. 30-DAP (g)",
  "Stem diameter at base (mm)", "Shoot biomass at harvest (g)", 
  expression("Specific leaf area (cm^2 mg"^-1 * ")"),
  "Leaf nitrogen (%)", "Leaf carbon (%)", "Leaf C:N ratio", "Days to flowering",
  "Floret number", "Spike length (cm)", "Repr. biomass at harvest (g)", "Grain nitrogen (%)",
  "Grain carbon (%)", "Grain C:N ratio", "Grain length (mm)", "Grain width (mm)",
  "Grain L:W ratio", expression("Grain area (mm"^2 * ")"), "Thousand grain weight (g)",
  "Grain circularity", "Harvest index"
)

#----------------PLOT TRAITS ONE AFTER THE OTHER--------------------------------------------------#

# Map trait names to their respective y-axis labels
trait_units <- setNames(y_labels, traits)

# Create a directory to save plots (if it doesn't exist)
if (!dir.exists("Plots")) {
  dir.create("Plots")
}

# Loop through each trait and generate a separate plot
for (trait in traits) {
  
  p <- ggplot(data.all, aes(x = accession, y = .data[[trait]], fill = life_form)) +
    geom_boxplot(width = 0.265, outlier.shape = NA, color = "black", fatten = 0.265, lwd = 0.265) +  # Boxplot with mean bar and whiskers size 0.265
    #geom_jitter(size = 0.5, alpha = 0.7, width = 0.2) +  # Jitter for individual data points
    scale_fill_manual(values = colors, name = "Accession") +  # Custom colors
    labs(x = "Accession", y = trait_units[[trait]], title = trait_units[[trait]]) +  # Apply correct y-axis label
    theme_classic(base_size = 8) +  # Clean publication-style theme with text size 8
    theme(
      text = element_text(family = "Arial"),  # Use Arial font
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.line = element_line(size = 0.265, color = "black"),
      legend.position = "none"
    )
  
  # Save each plot as a separate high-quality PDF file
  filename <- paste0("Plots/", trait, "_plot.pdf")
  ggsave(filename, p, device = cairo_pdf, width = 188 / 25.4, height = 50 / 25.4, units = "in")  # Set width to 188 mm and height to 50 mm
  
  # Print each plot to visualize in R
  print(p)
}


#---------------- PLOT FIVE TRAITS AT A TIME ----------------#

library(ggplot2)
library(patchwork)

# Map trait names to their respective y-axis labels
trait_units <- setNames(y_labels, traits)

# Create a directory to save plots (if it doesn't exist)
if (!dir.exists("Plots")) {
  dir.create("Plots")
}

# Divide traits into groups of five
trait_groups <- split(traits, ceiling(seq_along(traits) / 5))

# Loop through each group of five traits
for (i in seq_along(trait_groups)) {
  
  current_traits <- trait_groups[[i]]
  
  # Generate individual plots for the five traits
  plots <- lapply(seq_along(current_traits), function(j) {
    
    trait <- current_traits[j]
    
    p <- ggplot(data.all, aes(x = accession, y = .data[[trait]], fill = life_form)) +
      geom_boxplot(
        width = 0.265,
        outlier.shape = NA,
        color = "black",
        fatten = 0.265,
        lwd = 0.265
      ) +
      scale_fill_manual(values = colors, name = "Accession") +
      labs(
        x = if (j == length(current_traits)) "Accession" else NULL,
        y = trait_units[[trait]],
        title = trait_units[[trait]]
      ) +
      theme_classic(base_size = 8) +
      theme(
        text = element_text(family = "Arial"),
        axis.line = element_line(size = 0.265, color = "black"),
        legend.position = "none"
      )
    
    # Display accession names only on the fifth plot
    if (j == length(current_traits)) {
      p <- p + theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8)
      )
    } else {
      p <- p + theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
      )
    }
    
    return(p)
  })
  
  # Arrange the five plots vertically
  combined_plot <- wrap_plots(plots, ncol = 1)
  
  # Save each group as a separate high-quality PDF
  filename <- paste0("Plots/Traits_group_", i, ".pdf")
  
  ggsave(
    filename,
    combined_plot,
    device = cairo_pdf,
    width = 188 / 25.4,
    height = (50 * length(current_traits)) / 25.4,
    units = "in"
  )
  
  # Print the combined plot
  print(combined_plot)
}
