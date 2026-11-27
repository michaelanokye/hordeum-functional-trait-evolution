
# Title: generating Best Linear Unbiased Prediction (BLUP), BLUP-adjusted means of phenotypic traits for downstream analysis 

# Author: Michael Anokye
# Date: 12 December, 2023


library(lme4)
library(tidyverse)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

#Load in data

#Note: this dataset arise from manual, carbon and nitrogen, grain and leaf area plus specific leaf area measurements (four data types). 
# since there were more experiments, I have filtered only experiment one, substrate ED73 and materials with more than two years of data for the purposes of this arc. 
# 
data.Pheno <- read.csv("../dataset/00_all_traits_data_2021_to_2023.csv") %>% # 
  filter(
    experiment_types == "exp1",
    substrate == "ed73",
    years.to.add == "2plus"
  )

# sanity check - ensure all traits columns are numeric

for(i in 21:ncol(data.Pheno)){ 
  data.Pheno[,i] <- as.numeric(data.Pheno[,i])
}

# Warning messages:In as.numeric(data.all[, i]) : NAs introduced by coercion - all missing data columns now replaced with NAs allowing columns to be properly defined

## Here i will compute blup adjusted means of traits for all experimental seasons or years (2021-2023). Selected traits were 25
#  All accessions phenotyped in just a single year will excluded from blup computations. Only accessions with two or three years of data will be advanced further

data.21 <- filter (data.Pheno, experiment=="MA_21")
data.22 <- filter (data.Pheno, experiment=="MA_22")
data.23 <- filter (data.Pheno, experiment=="MA_23")

data.all <- rbind(data.21, data.22, data.23)


# check the data structure
head(data.all)


## Data cleaning - I selected the design columns of interested attributes and traits of interest
dta_raw <- data.all %>%
  dplyr::select(accession, replicate, experiment, genus, guide, species.short,
         life_form, ecotype, substrate,
         fla, ll, lw, hgt, sb.dw, cd.base, sb.har,
         sla, fl.n, fl.c, fl.cnr, dth_after_repotting, fn, spl, rb.har,
         grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
         seed.area, tgw, seed.circ, hi)


# change the year variable from the experiment names
dta_raw$experiment <- as.factor(paste0("20", substr(dta_raw$experiment,4,5)))
colnames(dta_raw)[3] <- "year"

# change accession and replicate to 
dta_raw$accession <- as.factor(dta_raw$accession)
dta_raw$replicate <- as.factor(dta_raw$replicate)

# Then I transformed the table to a balanced table, i.e. a table that contains an entry for each design entry:

# 3 (years) * 4 (replicates) * 50 (accessions) = 600 entries

# This is not necessary, but I find it easier to see which accessions were present in which years this way.

lis.out <- list()
for(acc in unique(dta_raw$accession)){
  dataSub <- dta_raw[which(dta_raw$accession == acc),]
  if(length(unique(dataSub$year)) == 3){
    lis.out[[acc]] <- dataSub
  }else{
    for(y in c("2021","2022","2023")){
      if(y %in% unique(dataSub$year)){
        next}else{
          tmp <- dataSub[1:4,]
          tmp$year <- y
          tmp[,c(4:ncol(tmp))] <- NA
          dataSub <- as.data.frame(rbind(dataSub, tmp))
        }
      lis.out[[acc]] <- dataSub    
    }
  }
}; dta <- do.call("rbind", lis.out)


# I wrote that to a new file, which I used for the further procedure:

write.csv(dta, "../dataset/01_data_cleaned_all_traits_2021_2023.csv", quote = F, row.names = F)


# clear the environment
rm(list = ls())

# load the new data table
dta <- read.csv("../dataset/01_data_cleaned_all_traits_2021_2023.csv")

# now, start calculating the blup-adjusted means for the traits

# SEED LENGTH MODEL

lme4_model_sdl <- lmer(seed.length ~ (1 | accession) + (1 | year) + (1 | accession:year),
                       data=dta)
hist(resid(lme4_model_sdl), breaks = 150)

plot(lme4_model_sdl)# variance looks homogeneous to me

# get blup either by using the inti package or lmer package


# USING LMER PACKAGE 

# since model is already fitted using lmer for seed length, I will go ahead to get the blup

# two ways to calculate the BLUP adjusted means

# 1. get the intercept
intercept <- fixef(lme4_model_sdl)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_sdl)$accession)$`(Intercept)`

# You may notice that you have calculated the geno_eff as well. It is a little confusing, because sometimes this is called BLUP.
# Summing up the intercept and the geno_eff yield the BLUP or BLUP adjusted mean, what ever notation you prefer. I think calling that BLUP is the more common.

intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_sdl)$accession

# Apparently, the coef() function returns the BLUP adjusted means (or just BLUPS) already

# USING INTI PACKAGE

#if(!require("inti")){remotes::install_github("flavjack/inti")}
library(inti)

#Calculate BLUPs of SEED LENGTH:
est_inti <- H2cal(data = dta, 
                  trait = "seed.length", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F, #set to true for diagnosis
                  outliers.rm = F #set to true for diagnosis
)

# The BLUP adjusted means are just called BLUPs in the inti package and can be extracted simply by running:

est_inti$blups

# The est_inti object contains a number of other entries. For example the model:
est_inti$model

# This is the same as calculated by inti: (activate the inti_BLUP to compare with lme4)
blup_out_sdl <- data.frame(accession = est_inti$blups[,1],
           inti_BLUP = est_inti$blups$seed.length, # approach 1
           lme4_BLUP_1 = intercept + geno_eff) # approach 2 (I used this for all traits since both approach gave c. similar results)


colnames(blup_out_sdl)[2] <- "seed.length"

# save
# write.csv(blup_out_sdl, file = "seed_length_blup_out.csv",row.names = FALSE)
dir.create("../dataset/blups_estimates_25_traits", showWarnings = FALSE)

write.csv(
  blup_out_sdl,
  file = "../dataset/blups_estimates_25_traits/seed_length_blup_out.csv",
  row.names = FALSE
)


# SEED WIDTH

lme4_model_sdw <- lmer(seed.width ~ (1 | accession) + (1 | year) + (1 | accession:year),
                       data=dta)
hist(resid(lme4_model_sdw), breaks = 150)

plot(lme4_model_sdw)# looks like gaussian, but the variance is not homogeneous at all. I will use a natural log transformation

dta$sdwLog <- log(dta$seed.width)
# run the model again like above
lme4_sdwLog_model <- lmer(sdwLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                          data=dta)

##boundary (singular) fit: see help('isSingular')

# get BLUPs
(logBlups <- coef(lme4_sdwLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sdwLog_model), breaks = 150)

plot(lme4_sdwLog_model) # better than before


#Retransform:
back_transformed_BLUPS_sdw <- exp(logBlups) * exp(0.5 * var(logBlups))

# Note that I cannot not simply use the exponent exp(logBlups) (= elogBlups) to transform the 
# log scaled dependent variable back to the raw scale, because that yield biased estimate. 
# I need to use the so called Smearing factor exp(0.5 * var(logBlups)) for that. 
# But this is only the case for log transformations.

# The smearing factor comes with the two important assumptions that the residuals of the model 
# with the log transformed variable are normal and homoscedastic (see here (https://timeseriesreasoning.com/contents/robust-linear-models/) for a detailed explanation (unfortunately in python)). 
# However, this seems to be the case for fla (see below), so this is fine.

#Therefore, this are the BLUPs for fla that can be used for subsequent analyses:

back_transformed_BLUPS_sdw

back_transformed_BLUPS_sdw <- rownames_to_column(back_transformed_BLUPS_sdw, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_sdw)[2] <- "seed.width"

#write.csv(back_transformed_BLUPS_sdw, file = "seed_width_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sdw,
  file = "../dataset/blups_estimates_25_traits/seed_width_blup_out.csv",
  row.names = FALSE
)


# SEED LENGTH WIDTH RATIO

lme4_model_sdlwr <- lmer(seed.lwr ~ (1 | accession) + (1 | year) + (1 | accession:year),
                       data=dta)
hist(resid(lme4_model_sdlwr), breaks = 150)

plot(lme4_model_sdlwr)# variance looks homogeneous to me


#USING LMER PACKAGE FIRST

# 1. get the intercept
intercept <- fixef(lme4_model_sdlwr)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_sdlwr)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_sdlwr)$accession


# USING INTI PACKAGE

#if(!require("inti")){remotes::install_github("flavjack/inti")}
#library(inti)

# Calculate BLUPs of SEED LENGTH:
est_inti <- H2cal(data = dta, 
                  trait = "seed.lwr", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means 

est_inti$blups

# The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_sdlwr <- data.frame(accession = est_inti$blups[,1],
                           #inti_BLUP = est_inti$blups$seed.lwr,
                           lme4_BLUP_1 = intercept + geno_eff)


colnames(blup_out_sdlwr)[2] <- "seed.lwr"
#write.csv(blup_out_sdlwr, file = "seed_lwr_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_sdlwr,
  file = "../dataset/blups_estimates_25_traits/seed_lwr_blup_out.csv",
  row.names = FALSE
)

# SEED CIRCULARITY

lme4_model_sdcir <- lmer(seed.circ ~ (1 | accession) + (1 | year) + (1 | accession:year),
                       data=dta)
hist(resid(lme4_model_sdcir), breaks = 150)

plot(lme4_model_sdcir)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$sdcirLog <- log(dta$seed.circ)
# run the model again like above
lme4_sdcirLog_model <- lmer(sdcirLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                          data=dta)


# get BLUPs
(logBlups <- coef(lme4_sdcirLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sdcirLog_model), breaks = 150)

plot(lme4_sdcirLog_model)#better than before


# Retransform:
back_transformed_BLUPS_sdcir <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sdcir

back_transformed_BLUPS_sdcir <- rownames_to_column(back_transformed_BLUPS_sdcir, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_sdcir)[2] <- "seed.circ"

#write.csv(back_transformed_BLUPS_sdcir, file = "seed_circularity_blup_out.csv", row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sdcir,
  file = "../dataset/blups_estimates_25_traits/seed_circularity_blup_out.csv",
  row.names = FALSE
)

# SEED AREA
lme4_model_sdar <- lmer(seed.area ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_sdar), breaks = 150)

plot(lme4_model_sdar)# looks like gaussian, but the variance is not homogeneous at all. I will use a natural log transformation

dta$sdarLog <- log(dta$seed.area)
# run the model again like above
lme4_sdarLog_model <- lmer(sdarLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_sdarLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sdarLog_model), breaks = 150)

plot(lme4_sdarLog_model)#better than before


#Retransform:
back_transformed_BLUPS_sdar <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sdar

back_transformed_BLUPS_sdar <- rownames_to_column(back_transformed_BLUPS_sdar, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_sdar)[2] <- "seed.area"

#write.csv(back_transformed_BLUPS_sdar, file = "seed_area_blup_out.csv", row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sdar,
  file = "../dataset/blups_estimates_25_traits/seed_area_blup_out.csv",
  row.names = FALSE
)

# THOUSAND GRAIN WEIGHT

lme4_model_sdtgw <- lmer(tgw ~ (1 | accession) + (1 | year) + (1 | accession:year),
                        data=dta)
hist(resid(lme4_model_sdtgw), breaks = 150)

plot(lme4_model_sdtgw)# looks like gaussian, but the variance is not homogeneous at all. I will use a natural log transformation

dta$sdtgwLog <- log(dta$tgw)
# run the model again like above
lme4_sdtgwLog_model <- lmer(sdtgwLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)

# get BLUPs
(logBlups <- coef(lme4_sdtgwLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sdtgwLog_model), breaks = 150)

plot(lme4_sdtgwLog_model)#better than before


#Retransform:
back_transformed_BLUPS_sdtgw <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sdtgw

back_transformed_BLUPS_sdtgw <- rownames_to_column(back_transformed_BLUPS_sdtgw, var = "accession") %>% as_tibble()


colnames(back_transformed_BLUPS_sdtgw)[2] <- "tgw"

#write.csv(back_transformed_BLUPS_sdtgw, file = "seed_tgw_blup_out.csv", row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sdtgw,
  file = "../dataset/blups_estimates_25_traits/seed_tgw_blup_out.csv",
  row.names = FALSE
)


# SEED NITROGEN

lme4_model_grn.n <- lmer(grn.n ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_grn.n), breaks = 150)

plot(lme4_model_grn.n)# variance looks homogeneous to me

# get blups either by using The inti package or The lmer package


# USING LMER PACKAGE FIRST

# since model is already fitted using lmer for seed nitrogen, I will go ahead to get the blups

# two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_grn.n)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_grn.n)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_grn.n)$accession


#Calculate BLUPs of SEED LENGTH:
est_inti <- H2cal(data = dta, 
                  trait = "grn.n", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_grn.n <- data.frame(accession = est_inti$blups[,1],
                             #inti_BLUP = est_inti$blups$grn.n,
                             lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_grn.n)[2] <- "grn.n"

#write.csv(blup_out_grn.n, file = "seed_nitrogen_blup_out.csv",row.names = FALSE)
write.csv(
  blup_out_grn.n,
  file = "../dataset/blups_estimates_25_traits/seed_nitrogen_blup_out.csv",
  row.names = FALSE
)


# GRAIN CARBON

lme4_model_grn.c <- lmer(grn.c ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_grn.c), breaks = 150)

plot(lme4_model_grn.c)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$grn.cLog <- log(dta$grn.c)
# run the model again like above
lme4_grn.cLog_model <- lmer(grn.cLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_grn.cLog_model)$accession)

# Check assumptions again:
hist(resid(lme4_grn.cLog_model), breaks = 150)

plot(lme4_grn.cLog_model)#better than before


# Retransform:
back_transformed_BLUPS_grn.c <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_grn.c

back_transformed_BLUPS_grn.c <- rownames_to_column(back_transformed_BLUPS_grn.c, var = "accession") %>% as_tibble()


colnames(back_transformed_BLUPS_grn.c)[2] <- "grn.c"

#write.csv(back_transformed_BLUPS_grn.c, file = "seed_carbon_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_grn.c,
  file = "../dataset/blups_estimates_25_traits/seed_carbon_blup_out.csv",
  row.names = FALSE
)

# GRAIN CARBON TO NITROGEN RATIO

lme4_model_grn.cnr <- lmer(grn.cnr ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_grn.cnr), breaks = 150)

plot(lme4_model_grn.cnr)# variance looks homogeneous to me

# get blups either by using The inti package or The lmer package


#USING LMER PACKAGE FIRST

# since model is already fitted using lmer for seed carbon:nitrogen ratio, I will go ahead to get the blups

# two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_grn.cnr)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_grn.cnr)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_grn.cnr)$accession


#USING INTI PACKAGE


#Calculate BLUPs of grain carbon:nitrogen ratio:
est_inti <- H2cal(data = dta, 
                  trait = "grn.cnr", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means 

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_grn.cnr <- data.frame(accession = est_inti$blups[,1],
                             #inti_BLUP = est_inti$blups$grn.cnr,
                             lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_grn.cnr)[2] <- "grn.cnr"

#write.csv(blup_out_grn.cnr, file = "seed_carbon_to_nitrogen_ratio_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_grn.cnr,
  file = "../dataset/blups_estimates_25_traits/seed_carbon_to_nitrogen_ratio_blup_out.csv",
  row.names = FALSE
)


# FLAG LEAF NITROGEN

lme4_model_fl.n <- lmer(fl.n ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_fl.n), breaks = 150)

plot(lme4_model_fl.n)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


#USING LMER PACKAGE FIRST

#since model is already fitted using lmer for leaf nitrogen, I will go ahead to get the blups

#two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_fl.n)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_fl.n)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_fl.n)$accession


#USING INTI PACKAGE


#Calculate BLUPs of grain carbon:nitrogen ratio:
est_inti <- H2cal(data = dta, 
                  trait = "fl.n", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_fl.n <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$fl.n,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_fl.n)[2] <- "fl.n"

#write.csv(blup_out_fl.n, file = "leaf_nitrogen_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_fl.n,
  file = "../dataset/blups_estimates_25_traits/leaf_nitrogen_blup_out.csv",
  row.names = FALSE
)

# FLAG LEAF CARBON

lme4_model_fl.c <- lmer(fl.c ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_fl.c), breaks = 150)

plot(lme4_model_fl.c)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


#USING LMER PACKAGE FIRST

#since model is already fitted using lmer for leaf carbon, I will go ahead to get the blups

#two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_fl.c)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_fl.c)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_fl.c)$accession


#USING INTI PACKAGE


#Calculate BLUPs of flag leaf carbon:
est_inti <- H2cal(data = dta, 
                  trait = "fl.c", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_fl.c <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$fl.c,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_fl.c)[2] <- "fl.c"

#write.csv(blup_out_fl.c, file = "leaf_carbon_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_fl.c,
  file = "../dataset/blups_estimates_25_traits/leaf_carbon_blup_out.csv",
  row.names = FALSE
)

#FLAG LEAF CARBON TO NITROGEN RATIO

lme4_model_fl.cnr <- lmer(fl.cnr ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_fl.cnr), breaks = 150)

plot(lme4_model_fl.cnr)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$fl.cnrLog <- log(dta$fl.cnr)
# run the model again like above
lme4_fl.cnrLog_model <- lmer(fl.cnrLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_fl.cnrLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_fl.cnrLog_model), breaks = 150)

plot(lme4_fl.cnrLog_model)#better than before


# Retransform:
back_transformed_BLUPS_fl.cnr <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_fl.cnr

back_transformed_BLUPS_fl.cnr <- rownames_to_column(back_transformed_BLUPS_fl.cnr, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_fl.cnr)[2] <- "fl.cnr"

#write.csv(back_transformed_BLUPS_fl.cnr, file = "leaf_carbon_to_nitrogen_ratio_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_fl.cnr,
  file = "../dataset/blups_estimates_25_traits/leaf_carbon_to_nitrogen_ratio_blup_out.csv",
  row.names = FALSE
)

# FLAG LEAF AREA (some adjusted means were negative)

lme4_model_fla <- lmer(fla ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_fla), breaks = 150)

plot(lme4_model_fla)# looks like gaussian, but the variance is not homogeneous at all. I will use a natural log transformation

dta$flaLog <- log(dta$fla)
# run the model again like above
lme4_flaLog_model <- lmer(flaLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)

##boundary (singular) fit: see help('isSingular')

# get BLUPs
(logBlups <- coef(lme4_flaLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_flaLog_model), breaks = 150)

plot(lme4_flaLog_model)#better than before


# Retransform:
back_transformed_BLUPS_fla <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_fla

back_transformed_BLUPS_fla <- rownames_to_column(back_transformed_BLUPS_fla, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_fla)[2] <- "fla"

#write.csv(back_transformed_BLUPS_fla, file = "flag_leaf_area_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_fla,
  file = "../dataset/blups_estimates_25_traits/flag_leaf_area_blup_out.csv",
  row.names = FALSE
)

# LEAF LENGTH (some adjusted means were negative)

lme4_model_ll <- lmer(ll ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_ll), breaks = 150)

plot(lme4_model_ll)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


# USING LMER PACKAGE FIRST

# since model is already fitted using lmer for leaf length, I will go ahead to get the blups

#two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_ll)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_ll)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_ll)$accession


#USING INTI PACKAGE


#Calculate BLUPs of flag leaf length:
est_inti <- H2cal(data = dta, 
                  trait = "ll", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_ll <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$ll,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_ll)[2] <- "ll"

#write.csv(blup_out_ll, file = "leaf_length_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_ll,
  file = "../dataset/blups_estimates_25_traits/leaf_length_blup_out.csv",
  row.names = FALSE
)


# LEAF WIDTH

lme4_model_lw <- lmer(lw ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_lw), breaks = 150)

plot(lme4_model_lw)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$lwLog <- log(dta$lw)
# run the model again like above
lme4_lwLog_model <- lmer(lwLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)

##boundary (singular) fit: see help('isSingular')

# get BLUPs
(logBlups <- coef(lme4_lwLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_lwLog_model), breaks = 150)

plot(lme4_lwLog_model)#better than before


#Retransform:
back_transformed_BLUPS_lw <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_lw

back_transformed_BLUPS_lw <- rownames_to_column(back_transformed_BLUPS_lw, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_lw)[2] <- "lw"

#write.csv(back_transformed_BLUPS_lw, file = "leaf_width_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_lw,
  file = "../dataset/blups_estimates_25_traits/leaf_width_blup_out.csv",
  row.names = FALSE
)

#SPECIFIC LEAF AREA

lme4_model_sla <- lmer(sla ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_sla), breaks = 150)

plot(lme4_model_sla)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$slaLog <- log(dta$sla)
# run the model again like above
lme4_slaLog_model <- lmer(slaLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)

##boundary (singular) fit: see help('isSingular')

# get BLUPs
(logBlups <- coef(lme4_slaLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_slaLog_model), breaks = 150)

plot(lme4_slaLog_model)#better than before


# Retransform:
back_transformed_BLUPS_sla <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sla

back_transformed_BLUPS_sla <- rownames_to_column(back_transformed_BLUPS_sla, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_sla)[2] <- "sla"

#write.csv(back_transformed_BLUPS_sla, file = "specific_leaf_area_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sla,
  file = "../dataset/blups_estimates_25_traits/specific_leaf_area_blup_out.csv",
  row.names = FALSE
)


#PLANT HEIGHT (some adjusted means were negative)

lme4_model_hgt <- lmer(hgt ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_hgt), breaks = 150)

plot(lme4_model_hgt)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


#USING LMER PACKAGE FIRST

#since model is already fitted using lmer for plant height, I will go ahead to get the blups

#two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_hgt)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_hgt)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_hgt)$accession


#USING INTI PACKAGE


#Calculate BLUPs of plant height:
est_inti <- H2cal(data = dta, 
                  trait = "hgt", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_hgt <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$hgt,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_hgt)[2] <- "hgt"

#write.csv(blup_out_hgt, file = "plant_height_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_hgt,
  file = "../dataset/blups_estimates_25_traits/plant_height_blup_out.csv",
  row.names = FALSE
)

# FLORET NUMBER

lme4_model_fn <- lmer(fn ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_fn), breaks = 150)

plot(lme4_model_fn)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$fnLog <- log(dta$fn)
# run the model again like above
lme4_fnLog_model <- lmer(fnLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_fnLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_fnLog_model), breaks = 150)

plot(lme4_fnLog_model)#better than before


#Retransform:
back_transformed_BLUPS_fn <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_fn

back_transformed_BLUPS_fn <- rownames_to_column(back_transformed_BLUPS_fn, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_fn)[2] <- "fn"

#write.csv(back_transformed_BLUPS_fn, file = "floret_number_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_fn,
  file = "../dataset/blups_estimates_25_traits/floret_number_blup_out.csv",
  row.names = FALSE
)


# SPIKE LENGTH

lme4_model_spl <- lmer(spl ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_spl), breaks = 150)

plot(lme4_model_spl)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$splLog <- log(dta$spl)
# run the model again like above
lme4_splLog_model <- lmer(splLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_splLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_splLog_model), breaks = 150)

plot(lme4_splLog_model)#better than before


# Retransform:
back_transformed_BLUPS_spl <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_spl

back_transformed_BLUPS_spl <- rownames_to_column(back_transformed_BLUPS_spl, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_spl)[2] <- "spl"

#write.csv(back_transformed_BLUPS_spl, file = "spike_length_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_spl,
  file = "../dataset/blups_estimates_25_traits/spike_length_blup_out.csv",
  row.names = FALSE
)


# DAYS TO FLOWERING

lme4_model_dth.ar <- lmer(dth_after_repotting ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_dth.ar), breaks = 150)

plot(lme4_model_dth.ar)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


# USING LMER PACKAGE FIRST

# since model is already fitted using lmer for days to heading (after repotting), I will go ahead to get the blups

# two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_dth.ar)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_dth.ar)$accession)$`(Intercept)`


intercept + geno_eff

# 2.I then notice that this is the same like:
coef(lme4_model_dth.ar)$accession


#USING INTI PACKAGE


#Calculate BLUPs of day to flowering after repotting:
est_inti <- H2cal(data = dta, 
                  trait = "dth_after_repotting", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_dth.ar <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$dth_after_repotting,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_dth.ar)[2] <- "dth.ar"

#write.csv(blup_out_dth.ar, file = "days_to_heading_after_repotting_blup_out.csv",row.names = FALSE)
write.csv(
  blup_out_dth.ar,
  file = "../dataset/blups_estimates_25_traits/days_to_heading_after_repotting_blup_out.csv",
  row.names = FALSE
)

# SHOOT BIOMASS DRY WEIGHT (some adjusted means were -ve)

lme4_model_sb.dw <- lmer(sb.dw ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_sb.dw), breaks = 150)

plot(lme4_model_sb.dw)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$sb.dwLog <- log(dta$sb.dw)
# run the model again like above
lme4_sb.dwLog_model <- lmer(sb.dwLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_sb.dwLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sb.dwLog_model), breaks = 150)

plot(lme4_sb.dwLog_model)#better than before


# Retransform:
back_transformed_BLUPS_sb.dw <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sb.dw

back_transformed_BLUPS_sb.dw <- rownames_to_column(back_transformed_BLUPS_sb.dw, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_sb.dw)[2] <- "sb.dw"

#write.csv(back_transformed_BLUPS_sb.dw, file = "shoot_biomass_dry_weight_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sb.dw,
  file = "../dataset/blups_estimates_25_traits/shoot_biomass_dry_weight_blup_out.csv",
  row.names = FALSE
)

# STEM CULM DIAMETER BASE (some adjusted means were -ve)

lme4_model_cd.base <- lmer(cd.base ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_cd.base), breaks = 150)

plot(lme4_model_cd.base)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$cd.baseLog <- log(dta$cd.base)
# run the model again like above
lme4_cd.baseLog_model <- lmer(cd.baseLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_cd.baseLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_cd.baseLog_model), breaks = 150)

plot(lme4_cd.baseLog_model)#better than before


# Retransform:
back_transformed_BLUPS_cd.base <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_cd.base

back_transformed_BLUPS_cd.base <- rownames_to_column(back_transformed_BLUPS_cd.base, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_cd.base)[2] <- "cd.base"

#write.csv(back_transformed_BLUPS_cd.base, file = "culm_diameter_base_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_cd.base,
  file = "../dataset/blups_estimates_25_traits/culm_diameter_base_blup_out.csv",
  row.names = FALSE
)

# SHOOT BIOMASS HARVEST (some adjusted means were -ve)

lme4_model_sb.har <- lmer(sb.har ~ (1 | accession) + (1 | year) + (1 | accession:year),
                         data=dta)
hist(resid(lme4_model_sb.har), breaks = 150)

plot(lme4_model_sb.har)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$sb.harLog <- log(dta$sb.har)
# run the model again like above
lme4_sb.harLog_model <- lmer(sb.harLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                            data=dta)


# get BLUPs
(logBlups <- coef(lme4_sb.harLog_model)$accession)

#Check assumptions again:
hist(resid(lme4_sb.harLog_model), breaks = 150)

plot(lme4_sb.harLog_model)#better than before


# Retransform:
back_transformed_BLUPS_sb.har <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_sb.har

back_transformed_BLUPS_sb.har <- rownames_to_column(back_transformed_BLUPS_sb.har, var = "accession") %>% as_tibble()


colnames(back_transformed_BLUPS_sb.har)[2] <- "sb.har"

#write.csv(back_transformed_BLUPS_sb.har, file = "shoot_biomass_at_harvest_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_sb.har,
  file = "../dataset/blups_estimates_25_traits/shoot_biomass_at_harvest_blup_out.csv",
  row.names = FALSE
)

# REPRODUCTIVE BIOMASS HARVEST

lme4_model_rb.har <- lmer(rb.har ~ (1 | accession) + (1 | year) + (1 | accession:year),
                          data=dta)
hist(resid(lme4_model_rb.har), breaks = 150)

plot(lme4_model_rb.har)# looks like gaussian, but the variance is not homogeneous. I will use a natural log transformation

dta$rb.harLog <- log(dta$rb.har)
# run the model again like above
lme4_rb.harLog_model <- lmer(rb.harLog ~ (1 | accession) + (1 | year) + (1 | accession:year),
                             data=dta)

# get BLUPs
(logBlups <- coef(lme4_rb.harLog_model)$accession)

# Check assumptions again:
hist(resid(lme4_rb.harLog_model), breaks = 150)

plot(lme4_rb.harLog_model)#better than before


# Retransform:
back_transformed_BLUPS_rb.har <- exp(logBlups) * exp(0.5 * var(logBlups))


back_transformed_BLUPS_rb.har

back_transformed_BLUPS_rb.har <- rownames_to_column(back_transformed_BLUPS_rb.har, var = "accession") %>% as_tibble()

colnames(back_transformed_BLUPS_rb.har)[2] <- "rb.har"

#write.csv(back_transformed_BLUPS_rb.har, file = "reproductive_biomass_at_harvest_blup_out.csv",row.names = FALSE)
write.csv(
  back_transformed_BLUPS_rb.har,
  file = "../dataset/blups_estimates_25_traits/reproductive_biomass_at_harvest_blup_out.csv",
  row.names = FALSE
)


# HARVEST INDEX - some adjusted means were -ve

lme4_model_hi <- lmer(hi ~ (1 | accession) + (1 | year) + (1 | accession:year),
                           data=dta)
hist(resid(lme4_model_hi), breaks = 150)

plot(lme4_model_hi)# variance looks homogeneous to me

#get blups either by using The inti package or The lmer package


#USING LMER PACKAGE FIRST

#since model is already fitted using lmer for seed carbon:nitrogen ratio, I will go ahead to get the blups

#two ways to calculate the BLUP adjusted means.

# 1. get the intercept
intercept <- fixef(lme4_model_hi)
# calculate the genotype effect
geno_eff <- c(ranef(lme4_model_hi)$accession)$`(Intercept)`


intercept + geno_eff

# 2. I then notice that this is the same like:
coef(lme4_model_hi)$accession


#USING INTI PACKAGE


#Calculate BLUPs of harvest index:
est_inti <- H2cal(data = dta, 
                  trait = "hi", 
                  gen.name = "accession", 
                  rep.n = 4,
                  year.n = 3,
                  year.name = "year",
                  fixed.model = "(1|year) + accession",
                  random.model = "(1|accession) + (1|year) + (1|accession:year)",
                  plot_diag = F,
                  outliers.rm = F
)

# extract the BLUP adjusted means

est_inti$blups

#The est_inti object contains a number of other entries. For example the model:
est_inti$model

#This is the same as calculated by inti:
blup_out_hi <- data.frame(accession = est_inti$blups[,1],
                               #inti_BLUP = est_inti$blups$hi,
                               lme4_BLUP_1 = intercept + geno_eff)

colnames(blup_out_hi)[2] <- "hi"
#write.csv(blup_out_hi, file = "harvest_index_blup_out.csv", row.names = FALSE)
write.csv(
  blup_out_hi,
  file = "../dataset/blups_estimates_25_traits/harvest_index_blup_out.csv",
  row.names = FALSE
)


########################################
########################################
########################################


#merging tables

# Load library
library(data.table)

# Get a List of all files with .csv extensions. In my case, I placed all those files into a folder called  blup_estimates_all_25_traits

filenames <- list.files(
  path = "../dataset/blups_estimates_25_traits",
  pattern = "blup_out\\.csv$",
  full.names = TRUE
)

# Load data sets
list.DFs <- lapply(filenames,fread) # fread is same as read.table

#all.traits <- do.call('cbind',list.DFs)

all.traits <- Reduce(function(x, y) merge(x, y, by = "accession", all = TRUE),
                     list.DFs)

all.traits <- all.traits[, -19] #just for comparison between inti and lmer

#write and process
write.csv(all.traits, file = "../dataset/02_blup_estimates_all_25_traits_raw.csv", row.names = FALSE)# note that I added other columns (e.g. life_form, guide, ecotype, species.short etc) for later analysis

##############

# alternatively,  as long as you have the datasets in your r environment, you can also merge

merge.acc.all <- Reduce(function(x,y) merge(x,y, all=T, # all = T ensures that dataframes with no matching accessions are still added to the new merged dataframe
                                            by=c("accession")), # have to do whole hierarchy or it creates new columns
                             list(blup_out_sdl, back_transformed_BLUPS_sdw, blup_out_sdlwr, back_transformed_BLUPS_sdcir,
                             back_transformed_BLUPS_sdar, back_transformed_BLUPS_sdtgw, blup_out_grn.n,
                             back_transformed_BLUPS_grn.c, blup_out_grn.cnr, blup_out_fl.n, blup_out_fl.c,
                             back_transformed_BLUPS_fl.cnr, back_transformed_BLUPS_fla, blup_out_ll, back_transformed_BLUPS_lw,
                             back_transformed_BLUPS_sla,blup_out_hgt, back_transformed_BLUPS_fn, back_transformed_BLUPS_spl,
                             blup_out_dth.ar, back_transformed_BLUPS_sb.dw, back_transformed_BLUPS_cd.base,back_transformed_BLUPS_sb.har,
                             back_transformed_BLUPS_rb.har,blup_out_hi))# put all data frames to merge here
View(merge.acc.all)# 

merge.acc.all <- merge.acc.all[, -3] #just for comparison between inti and lmer


#write and process
write.csv(merge.acc.all, file = "../dataset/02_blup_estimates_all_25_traits_raw.csv", row.names = FALSE)

