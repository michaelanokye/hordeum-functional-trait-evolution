# Title: Map showing geographical origins of the of accessions included in my study

# Author: Michael Anokye
# Date: 11 February 2025

#install.packages("showtext")
#install.packages("devEMF")  # Run this only if devEMF is not installed
#install.packages("rnaturalearth")
#install.packages("rnaturalearthdata")
#install.packages("ggspatial")
#install.packages("sf")



# Load required libraries
library(tidyverse)
library(sf)
library(terra)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggplot2)
library(ggspatial)
library(showtext)  # Load showtext for proper font rendering
library(devEMF)    # For saving EMF format
library(showtext)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd() 

# Load Arial
font_add("Arial", "C:/Windows/Fonts/arial.ttf")  # Adjust path if needed
showtext_auto()  # Enable showtext rendering

# Load Data
data <- read.csv("../../../studies/BioClim/resources/18_env_vars_processed.csv")

data <- data %>%
  dplyr::filter(!accession %in% c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                                  "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544", "Hros_6892", "Hros_6891",
                                  "Hros_90391", "Hpat_90365", "Hfle_7290")) %>%
  dplyr::arrange(gene.accession)   # <-- correctly added here


# Separate annual and perennial species based on 'life_form' column and arrange
climate_data <- data %>% 
  mutate(life_form = factor(life_form, levels = c("A", "P")))  # A = Annual, P = Perennial

# Select relevant temperature and precipitation variables
climate_data <- climate_data %>%
  dplyr::select(Latitude, Longitude, guide, life_form, species.short, bio_1, prec_12)

# Update guide labels
climate_data <- climate_data %>% 
  mutate(guide = factor(guide, levels = c("Wild", "AnnHord", "PerHord"), 
                        labels = c("Wild Barley", "Annual Hordeum", "Perennial Hordeum")))

# Load world map and remove Antarctica and Australia
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(!sovereignt %in% c("Antarctica", "Australia"))  # Exclude Antarctica and Australia

# Get unique species list, ensuring annual species come first
species_list <- unique(climate_data$species.short[order(climate_data$life_form)])

# Define custom colors for species (using provided colors)
custom_colors <- c("#2586CC", "#A44638", "#337C61", "#6A3D9A", "#FF7F00",
                   "#bf812d", "#FB9A99", "#CAB2D6", "#88CF56", "tan4",
                   "gray70", "khaki2", "steelblue4", "brown", 
                   "yellow4", "#725E5E")


# Define custom colors for species (using provided colors)
#custom_colors <- c("#2586CC", "#A44638", "#337C61", "#6A3D9A", "#FF7F00",
 #                  "#bf812d", "#FB9A99", "#CAB2D6", "#88CF56", "tan4",
  #                 "gray70", "khaki2", "steelblue4", "brown", "#D8904F",
   #                "yellow4", "#725E5E")


# Assign colors to species (mapping species to colors in order)
species_colors <- setNames(custom_colors[1:length(species_list)], species_list)

# Convert species names into expressions for italics in the legend
species_labels <- setNames(lapply(species_list, function(x) bquote(italic(.(x)))), species_list)

# Reorder species.short factor so that the legend follows the correct order
climate_data$species.short <- factor(climate_data$species.short, levels = species_list)

# Define shape mapping for guide categories
guide_shapes <- c("Wild Barley" = 15, "Annual Hordeum" = 19, "Perennial Hordeum" = 17)

# Create the map
map <- ggplot() +
  geom_sf(data = world, fill = "white", color = "gray90") +  # World map background
  geom_point(data = climate_data, aes(x = Longitude, y = Latitude, 
                                      color = species.short, shape = guide), size = 4) +
  scale_color_manual(values = species_colors, name = "Hordeum Species", 
                     labels = species_labels) +
  scale_shape_manual(values = guide_shapes, name = "Guides") +
  scale_x_continuous(name = "Longitude", breaks = seq(-180, 180, by = 30)) +  # Explicit X-axis labels
  scale_y_continuous(name = "Latitude", breaks = seq(-60, 90, by = 30)) +  # Explicit Y-axis labels
  coord_sf(xlim = c(-130, 120), ylim = c(-60, 90)) +  # Adjusted x-axis to extend to 120°E
  annotation_scale(location = "bl", width_hint = 0.3) +  # Add scale bar
  labs(title = "Global Distribution of Hordeum Species",
       subtitle = "",
       caption = "Data Source: env.var_processed.csv") +
  theme_minimal(base_size = 8) +  # Set font size to 8 for publication
  theme(panel.background = element_rect(fill = "lightgrey", colour = "lightgrey"),  # Light grey background
        panel.grid = element_blank(),  # Remove grid lines
        axis.ticks = element_line(color = "black"),  # Ensure tick marks are visible
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.title = element_text(size = 8, face = "bold", family = "Arial"),  # Set to Arial
        legend.text = element_text(size = 8, family = "Arial"),
        axis.title = element_text(size = 8, face = "bold", family = "Arial"),
        axis.text = element_text(size = 8, color = "black", family = "Arial"),  # Ensure axis labels are visible
        plot.title = element_text(size = 10, face = "bold", family = "Arial"),
        plot.subtitle = element_text(size = 8, face = "italic", family = "Arial"),
        plot.caption = element_text(size = 6, family = "Arial"))

# Display final plot
print(map)

# Save the plot in different formats
#ggsave("Global_Climate_Map.png", map, dpi = 600, width = 12, height = 8)
#ggsave("Global_Climate_Map.svg", map, dpi = 600, width = 12, height = 8)
#ggsave("Global_Climate_Map.pdf", map, device = cairo_pdf, dpi = 600, width = 12, height = 8)
#ggsave("Fig1a_Map.pdf", map, device = cairo_pdf, dpi = 600, width = 12, height = 8)
ggsave("../dataset/FigS1b.pdf", map, dpi = 600, width = 12, height = 8)


# Save as Enhanced Metafile (EMF)
#emf("Global_Climate_Map.emf", width = 12, height = 8, emfPlus = FALSE, family = "Arial")
#print(map)
#dev.off()  # Close EMF device
