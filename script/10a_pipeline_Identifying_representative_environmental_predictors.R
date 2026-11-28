
# Title: Identifying representative environmental predictors from six mutually uncorrelated groups of highly correlated variables 
# Author: Michael Anokye
# Date: 12 February 2025

# note: I got the selected variables per collinear group from Hellwig et al. (2025). Requires more computing power (check the accompanying script, the HPC style)

############################################################
# Load libraries
############################################################
install.packages("ENMTools")
library(ENMTools)
library(terra)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd() 

############################################################
# Choose combination set (1–6)
############################################################
set <- 1   # change this to 1, 2, ..., 6 as needed

############################################################
# Read combinations and split into chunks of 70
############################################################
combinations <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/10_script_7---data_envVar_combs.csv")
chunks <- split(combinations, ceiling(seq_len(nrow(combinations)) / 70))
combinations <- chunks[[set]]

############################################################
# Read occurrence data
############################################################
dta <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/09_data---Hordeum_envVars2.5m_thinned.tsv",
                header = TRUE,
                sep = "\t")[, c(5, 7, 8)]

############################################################
# Load environmental rasters (.tif files)
############################################################
world.env <- rast(list.files('../../../studies/BioClim/resources/repo_clim', pattern = "\\.tif$", full.names = TRUE))
world.env <- setMinMax(world.env)
############################################################
# Prepare species object
############################################################
xy <- dta[, c(3, 2)]
colnames(xy) <- c("x", "y")
xy <- vect(xy, geom = c("x", "y"), crs = crs(world.env))

Hordeum <- enmtools.species(
  presence.points = xy,
  species.name = "Hordeum"
)

############################################################
# Define accessible area (background)
############################################################
Hordeum$range <- background.raster.buffer(
  Hordeum$presence.points,
  radius = 20000,
  mask = world.env
)

############################################################
# Check species object
############################################################
Hordeum <- check.species(Hordeum, env = world.env)
check.species(Hordeum)

############################################################
# Loop through variable combinations
############################################################
lis_AIC <- list()

for (i in seq_len(nrow(combinations))) {
  
  cat("Combination", i, "of", nrow(combinations), "\n")
  
  comb <- combinations[i, ]
  comb <- gsub("bio", "bio_", comb)
  
  # Build formula dynamically
  formula_str <- paste0(
    "pres ~ ",
    paste0("poly(wc2.1_2.5m_", comb, ", 2)", collapse = " + ")
  )
  
  ##########################################################
  # Run GLM
  ##########################################################
  Hordeum_glm <- enmtools.glm(
    species = Hordeum,
    env = world.env,
    f = as.formula(formula_str),
    test.prop = 0.2,
    na.action = na.exclude
  )
  
  ##########################################################
  # Evaluate model
  ##########################################################
  Hordeum_glm_envSpac <- env.evaluate(
    Hordeum,
    Hordeum_glm,
    env = world.env,
    bg.source = "background",
    n.background = 20000
  )
  
  ##########################################################
  # Calibration test
  ##########################################################
  Hordeum_glm_calTest <- enmtools.calibrate(
    Hordeum_glm,
    recalibrate = FALSE,
    cuts = 11,
    env = world.env,
    n.background = 20000,
    na.action = na.exclude,
    nCores = 2
  )
  
  ##########################################################
  # Store results
  ##########################################################
  lis_AIC[[i]] <- data.frame(
    combination = paste0(gsub("wc2.1_2.5m_", "", comb), collapse = " "),
    AIC_glm = Hordeum_glm$model$aic,
    AUC_enSpace_glm = Hordeum_glm_envSpac@auc,
    ECE_glm = Hordeum_glm_calTest$ECE
  )
}

############################################################
# Combine and save results
############################################################
df_AIC <- do.call(rbind, lis_AIC)

write.csv(
  df_AIC,
  paste0("res---AIC_envVar_combinations_set", set, ".csv"),
  row.names = FALSE
)

############################################################
# Done
############################################################