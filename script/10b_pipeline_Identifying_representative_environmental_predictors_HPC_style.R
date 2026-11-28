# Title: Identifying representative environmental predictors from six mutually uncorrelated groups of highly correlated variables 
# Author: Michael Anokye
# Date: 12 February 2025


library(ENMTools)
library(terra)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd() 

############################################################################ hpc specific #################################################
args <- commandArgs(trailingOnly = TRUE)
set <- as.numeric(args[1])

# read possible variable between-group combinations (see script_7.1)
combinations <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/10_script_7---data_envVar_combs.csv")
if (set == 1) {combinations <- combinations[1:70, ]}
if (set == 2) {combinations <- combinations[71:140, ]}
if (set == 3) {combinations <- combinations[141:210, ]}
if (set == 4) {combinations <- combinations[211:280, ]}
if (set == 5) {combinations <- combinations[281:350, ]}
if (set == 6) {combinations <- combinations[351:420, ]}

##########################################################################################################################################
# read the thinned occurrence data (see 6_create_envVar_dataset)
dta <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/09_data---Hordeum_envVars2.5m_thinned.tsv",
                header = TRUE,
                sep = "\t")[, c(5, 7, 8)]

#get worldclim bioclimate data in res=5
#world.env <- worldclim_global(var='bio', res=2.5, path = "./")
#once downloaded, add elevation from the WorldClim2 webpage
#world.env <- rast(list.files("wc2.1_2.5m/", full.names = TRUE))#help
world.env <- rast(list.files('../../../studies/BioClim/resources/repo_clim', pattern = "\\.tif$"))#own
world.env <- setMinMax(world.env)


# create ENMtools object for Hordeum
xy <- dta[, 3:2]
colnames(xy) <- c("x", "y")
xy <- vect(xy, geom = c("x", "y"), crs = crs(world.env))
Hordeum <- enmtools.species(presence.points = xy, species.name = "Hordeum")
#############################################################################################################
Hordeum$range <- background.raster.buffer(Hordeum$presence.points,
                                          radius = 20000,
                                          mask = world.env)
#############################################################################################################
Hordeum <- check.species(Hordeum, env = world.env)

# object sanity check
check.species(Hordeum)
# --- looks good


# loop through combinations and extract AIC
lis_AIC <- list()
for (c in seq_len(nrow(combinations))) {
  # keep track of the progress
  print(paste0("Combination ", c, " of ", nrow(combinations)))
  # extract combination
  comb <- combinations[c, ]
  print(paste0("combination: ", c))
  # rename variable names to fit the names of the SpatialRaster world.env
  comb <- gsub("bio", "bio_", comb)
  ###########################################################################################################################
  # run GLM to model niche
  Hordeum_glm <- enmtools.glm(species = Hordeum,
                              env = world.env,
                              f = as.formula(paste0("pres ~ ", paste0("poly(wc2.1_2.5m_", comb,", 2)", collapse = " + "))),
                              test.prop = 0.2,
                              na.action = na.exclude)
  print("Hordeum_glm_envSpac")
  Hordeum_glm_envSpac <- env.evaluate(Hordeum, Hordeum_glm, env = world.env,
                                      bg.source = "background", n.background = 20000)
  print("Hordeum_glm_calTest")
  Hordeum_glm_calTest <- enmtools.calibrate(Hordeum_glm, recalibrate = F, cuts = 11, env = world.env,
                                            n.background = 20000,
                                            na.action = na.exclude,
                                            nCores = 2)
  ##############################################################################################################################
  
  # extract the model's AIC and save it to the list
  lis_AIC[[c]] <- data.frame("combination" = paste0(gsub("wc2.1_2.5m_","", comb), collapse = " "),
                             "AIC_glm" = Hordeum_glm$model$aic,
                             "AUC_enSpace_glm" = Hordeum_glm_envSpac@auc,
                             "ECE_glm" = Hordeum_glm_calTest$ECE)
}; df_AIC <- do.call("rbind", lis_AIC)

# write to file
write.csv(df_AIC, paste0("res---AIC_envVar_combinations_set", set,".csv"), quote = FALSE)
