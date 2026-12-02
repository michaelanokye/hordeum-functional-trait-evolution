# Title: Generating climatic variables from worldClim database (I used WorlClim version 2 and downloaded at 2.5-minute spatial resolution)

# Author: Michael Anokye
# Date: 20 February 2024 

# libraries

library(tidyverse) 
library(raster)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd("put your own here")
getwd() 

# load observation data

#df <- read.csv("../dataset/04_accesions_environmental_coordinates.csv")
df <- read.csv("04_accesions_environmental_coordinates.csv")


# some accessions were dropped for different reasons: either absent from the accessions-based phylogenetic tree, missing leaf size traits or data present for only one season

# absent in accession-based phylogenetic tree <- c("Hvul_382", "Heuc_90342", "Hbog_90046", "Hchi_972", "Hchi_90118")
# lacking leaf size and grain traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544")
# also removed c("Hcom_1204")) because Hcom_1204 (a lot of missing data)  
# data available for one season <- c("Hros_6892", "Hros_6891","Hros_90391", "Hpat_90365", "Hfle_7290")

df <- df %>%
  dplyr::filter(!accession %in% c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                                  "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544", "Hros_6892", "Hros_6891",
                                  "Hros_90391", "Hpat_90365", "Hfle_7290"))


# extract climatic variables (2.5-minute spatial resolution). 
# You can also extract elevation, and global aridity index (ai; ratio between mean annual precipitation, P and atmospheric demand for water, PET - potential evapotranspiration, how much water could transpire if available) at similar resolutions if interesting for your study 

# Notes: bioclimatic variables were downloaded from the WolrdClim database: https://www.worldclim.org/data/worldclim21.html  

# there are multiple extract() functions in R, mainly raster, terra, dplyr/tidyr (conflict with raster). To force R to use the right one, explicitly call the correct function (here raster) to extract the files 

# elevation: note that I have not saved the tiff files for elevation due to file sizes. You may want to download it from the WoldClim database
elev=raster::extract(x=raster(paste0("../../../studies/BioClim/resources/wc2.1_2.5m_elev.tif")), 
             y=df[,c(3,2)])


# global aridity index: note that I have not saved the tiff files for gai due to file sizes. You may want to download it from the WoldClim database
gai=raster::extract(x=raster(paste0("../../../studies/BioClim/resources/ai_v3_yr.tif")), 
            y=df[,c(3,2)])/10000



# bioclimate: note that I have not saved the tiff files for bioclim variables due to file sizes. You may want to download it from the WoldClim database
bioclim.lis <- list()
for(f in list.files('../../../studies/BioClim/resources/repo_clim', pattern = "\\.tif$", full.names = T)){
  bioclim.lis[[f]] <- raster::extract(x=raster(f), y=df[,c(3,2)]) 
}
df.bioclim <- do.call('cbind',bioclim.lis)
# some renaming and reordering
colnames(df.bioclim)=c("bio1","bio10","bio11","bio12","bio13","bio14","bio15","bio16","bio17",
                       "bio18","bio19","bio2","bio3","bio4","bio5","bio6","bio7","bio8","bio9")
df.bioclim <- as.data.frame(df.bioclim[,c(1,12:19,2:11)])
# merge elevation and climate data
df.clim <- cbind(df,elev, df.bioclim, gai)

#overall merge and save
write.csv(df.clim, file= "../dataset/05_bioclimatic_variables_elevation_gai.csv", row.names = F)

# merge df and elevation and save
df.clim <- cbind(df,elev)
write.csv(df.clim, file= "../dataset/05_elevation.csv", row.names = F)


# merge df and gai and save
df.clim <- cbind(df,gai)
write.csv(df.clim, file= "../dataset/05_gai.csv", row.names = F)

# merge df and bioclimatic variables and save
df.clim <- cbind(df,df.bioclim)
write.csv(df.clim, file= "../dataset/05_bioclimatic_variables.csv", row.names = F)





