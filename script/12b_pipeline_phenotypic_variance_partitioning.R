
# Title: Trait partitioning with individual climatic variables 

# Author: Michael Anokye
# Date: 30 December, 2023

rm(list = ls())

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

#source ("../dataset/11_Rfunctions.R")# adapted from Chang et al., 2022
source("../../../studies/EnvironmentalVariablesClusteringSchmidStyle/resources/11_Rfunctions.R")# adapted from Chang et al., 2022


library(vegan)
library(tidyverse)

# Read in phenotype 

#dtaPheno_raw <- read.csv("../dataset/02_blup_estimates_all_25_traits.csv")
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv")


# filtering
# Remove accessions missing on tree and those having NAs for leaf size traits
# absent in accession-based phylogenetic tree <- c("Hvul_382", "Heuc_90342", "Hbog_90046", "Hchi_972", "Hchi_90118")
# lacking leaf size and grain traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544")
# also removed c("Hcom_1204")) because Hcom_1204 (a lot of missing data)  


exclude.accs <- c("Hvul_382", "Hbog_90046", "Hchi_90118", "Hchi_972", "Heuc_90342",
                  "Hcor_90056", "Hcom_1204", "Hmut_6547", "Hmur_6544")  


dtaPheno_raw.clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% exclude.accs,]

dtaPheno_raw=dtaPheno_raw.clean


merge.acc.all = dtaPheno_raw.clean 
merge.acc.all <- merge.acc.all[, !names(merge.acc.all) %in% 
                                 c("species.short", "genus", "guide", "life_form", "ecotype", "substrate")]


merge.acc.all <- merge.acc.all[!merge.acc.all$accession %in% c("Hvul_Morex","Hvul_Igri","Hvul_GP"),]

# move accession to rownames and scale data

df <- scale(merge.acc.all %>% remove_rownames() %>% 
              column_to_rownames(var = 'accession'))

# save as dataframe
df=as.data.frame(df)

geno=df

Y <- as.matrix(geno)


# load environmental data
#env <- read.csv("../dataset/12_Env_data_38accessions_6Env_variables_2.5m_new.csv", row.names = 1)
env <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/12_Env_data_38accessions_6Env_variables_2.5m_new.csv", row.names = 1)


# standardize data
predictor <- as.data.frame(scale(env)) 

# load Proxy PCOA's estimated using phylogenetic distance matrix (reference tree provided by Timo)
#alsQ <- read.csv("../dataset/17_pca.phylogeny_new2.csv", row.names = 1)
alsQ <- read.csv("../../../studies/PhylogeneticTree/resources/17_pca.phylogeny_new2.csv", row.names = 1)

alsQ <- alsQ[, -1]#ecotype
alsQ <- as.matrix(alsQ)


### double check the sample order
all(rownames(predictor) == rownames(alsQ)) # all correct

#all(rownames(predictor) == rownames(lifespan)) # all correct read lifespan below before checking
#all(rownames(predictor) == rownames(sel.mem)) # all correct read sel.me below before checking


#load life-history (binary data of zero's and one's for perennials and  annuals respectively)
#lifespan <- read.csv("../dataset/13_lifespan_new.csv", row.names = 1)
lifespan <- read.csv("../../../studies/LifeHistoryGroups/resources/13_lifespan_new.csv", row.names = 1)

lifespan <- as.matrix(lifespan)


# Moran's eigenvector maps (MEMs)

#* We use MEMs to model the spatial autocorrelation in RDA.

#* MEMs are computed based on the approach of [Forester et al. (2018)](https://onlinelibrary.wiley.com/doi/abs/10.1111/mec.14584). Please cite their work and also [Dray et al. (2006)](https://doi.org/10.1016/j.ecolmodel.2006.02.015) if you use the R codes showing here.

#* **Please note the forward selection requires considerable computational resources, so it's better to do it with a powerful computer.** 

# Moran's eigenvector maps (MEMs)

#* We use MEMs to model the spatial autocorrelation in RDA.

#* MEMs are computed based on the approach of [Forester et al. (2018)](https://onlinelibrary.wiley.com/doi/abs/10.1111/mec.14584). Please cite their work and also [Dray et al. (2006)](https://doi.org/10.1016/j.ecolmodel.2006.02.015) if you use the R codes showing here.

#* **Please note the forward selection requires considerable computational resources, so its better to do with a powerful computer.

library(adespatial)
library(geosphere)
library(spdep)

## load geographic coordinates
#geo <- read.csv("../dataset/14_geo_coordinates_38accessions_new.csv", header = T)#use this
geo <- read.csv("../../../studies/GeoCoordinates/resources/14_geo_coordinates_38accessions_new.csv", header = T)



## calculate mean geographic coordinates of samples from each deme
grp.coord <- cbind(tapply(geo$Longitude, INDEX = geo$GeoGroup, mean), tapply(geo$Latitude, INDEX = geo$GeoGroup, mean))


## 1. generate MEMs
## 1.1 make neighborhood network
nb      <- graph2nb(gabrielneigh(grp.coord, nnmult = 100), sym=TRUE)      # Gabriel graph: neighbor definition

## 1.2 produce spatial weights matrix
listW   <- nb2listw(nb,style="W")   

## 1.3 Calculate the distances between neighbours -> 'longlat = TRUE' for longitude-latitude decimal degrees data
disttri <- nbdists(nb,grp.coord, longlat = TRUE)                  

## 1.4 Use inverse distance as weights
fdist   <- lapply(disttri,function(x) x^(-1))               

## 1.5 Revised spatial weights matrix
listW   <- nb2listw(nb,glist=fdist,style="W")               

## 1.6 Eigen analysis of W 
MEM <- scores.listw(listW, MEM.autocor = "all")         
rownames(MEM) <- rownames(grp.coord)

## 1.7 Match MEMs of demes to samples
mem.full <- as.data.frame(apply(MEM, 2, function(x){x[match(geo$GeoGroup,rownames(MEM))]}))
#rownames(mem.full) <- geo$vcfID #help
rownames(mem.full) <- geo$Accession_ID 

## 2. Forward selection (datasets to compare should not have NAs)
fwsel.mem <- forward.sel(Y = as.matrix(Y), X = as.matrix(mem.full)) # significant if p-value < 0.05

# extract the significant MEMs (p < 0.05)
sel.mem <- mem.full[,colnames(mem.full) %in% fwsel.mem$variables]

library("readr")
#save 
#write.csv(mem.full, file = "../dataset/15_Full_MEM.38accessions_new.csv")
#saveRDS(fwsel.mem, file = "../dataset/16_dbMEM_forward_selection_38accessionsvsFullMEM.RDS")


# load complete dbMEMs
mem.full <- read.csv("../../da-12_variance_partitioning/dataset/15_Full_MEM.38accessions_new.csv", row.names = 1)


# load the result of forward selection
fwsel.mem <- readRDS("../../da-12_variance_partitioning/dataset/16_dbMEM_forward_selection_38accessionsvsFullMEM.RDS")

# extract the significant MEMs (p < 0.05)
sel.mem <- mem.full[,colnames(mem.full) %in% fwsel.mem$variables]


##------------------------------------------------------------------------------
# Partitioning trait variation
##------------------------------------------------------------------------------

## Simple RDA

### Contribution of phylogeny

#### Fit an RDA model

rda.snp.alsQ <- rda(as.matrix(Y) ~ as.matrix(alsQ))
rda.snp.alsQ

RsquareAdj(rda.snp.alsQ)

#### Permutation test

rda.snp.alsQ.anova <- anova(rda.snp.alsQ, permutations = 5000)
rda.snp.alsQ.anova

#write.csv(rda.snp.alsQ.anova, file = "../dataset/rda/simple_rda_phylogeny_anova_5000perm_38accessions_25phenos.csv")
#saveRDS(rda.snp.alsQ.anova, file = "../dataset/rda/simple_rda_phylogeny_anova_5000perm_38accessions_25phenos.RDS")

### Contribution of spatial autocorrelation

#### Fit an RDA model

rda.snp.sp <- rda(as.matrix(Y) ~ as.matrix(sel.mem)) 
rda.snp.sp

RsquareAdj(rda.snp.sp)

#### Permutation test

rda.snp.sp.anova <- anova(rda.snp.sp, permutations = 5000)
rda.snp.sp.anova

#write.csv(rda.snp.sp.anova, file = "../dataset/rda/simple_rda_fwselMEM_anova_5000perm_38accessions_25phenos.csv")
#saveRDS(rda.snp.sp.anova, file = "../dataset/rda/simple_rda_fwselMEM_anova_5000perm_38accessions_25phenos.RDS")


### Contribution of lifespan

#### Fit an RDA model

rda.snp.ls <- rda(as.matrix(Y) ~ as.matrix(lifespan)) 
rda.snp.ls

RsquareAdj(rda.snp.ls)

#### Permutation test

rda.snp.ls.anova <- anova(rda.snp.ls, permutations = 5000)
rda.snp.ls.anova

#write.csv(rda.snp.ls.anova, file = "../dataset/rda/simple_rda_lifespan_anova_5000perm_38accessions_25phenos.csv")
#saveRDS(rda.snp.ls.anova, file = "../dataset/rda/simple_rda_lifespan_anova_5000perm_38accessions_25phenos.RDS")


### Contribution of all environmental variables

#### Fit an RDA model

#Here, we fit all environmental variables in an RDA model to evaluate the proportion of genomic variation explained by environments. An ANOVA is performed by the permutation test with the `anova` function.

rda.snp.env <- rda(as.formula(paste("Y ~ ",paste(colnames(predictor), collapse = " + "), sep = "")), data = predictor)#use this (same as below)
#rda.trait.env <- rda(as.matrix(Y) ~ as.matrix(predictor))#
rda.snp.env

RsquareAdj(rda.snp.env)

# Total inertia
total <- rda.snp.env$tot.chi

# Constrained inertia
constrained <- rda.snp.env$CCA$tot.chi

# Unconstrained inertia
unconstrained <- rda.snp.env$CA$tot.chi

# Create dataframe
rda_summary_df <- data.frame(
  Inertia = c(total, constrained, unconstrained),
  Proportion = c(
    1,
    constrained / total,
    unconstrained / total
  ),
  Rank = c(
    NA,
    rda.snp.env$CCA$rank,
    rda.snp.env$CA$rank
  ),
  row.names = c("Total", "Constrained", "Unconstrained")
)

rda_summary_df
#### Permutation test

#**One should notice that permutation will take some time to finish.** # not applicable to my dataset

rda.snp.env.anova <- anova(rda.snp.env, permutations = 5000)
rda.snp.env.anova

#write.csv(rda.snp.env.anova, file = "../dataset/rda/simple_rda_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(rda.snp.env.anova, file = "../dataset/rda/simple_rda_anova_5000perm_38accessions_6envs_25phenos.RDS")
#write.csv(rda_summary_df, file = "../dataset/TableS7.csv")


### Individual effect of each environmental variable

#To evaluate the effect for each environmental variable, we fit one environmental variable in an RDA model at a time. 
#Permutation tests are carried out to test the significance of each environmental variable

env.anova <- lapply(1:ncol(predictor),function(x){anova(rda(Y ~ predictor[,x]), permutations = 5000)} )
names(env.anova) <- colnames(predictor)

env.anova

#saveRDS(env.anova, file = "../dataset/rda/simple_rda_single_env_anova_5000perm.RDS")

# sort the ANOVA result
envstat <- cbind(sapply(env.anova, function(x){x$F[1]}),
                 sapply(env.anova, function(x){x$Variance[1]}),
                 sapply(env.anova, function(x){x$Variance[1]/sum(x$Variance)})*100,
                 sapply(env.anova, function(x){x$`Pr(>F)`[1]}))

# Add significance stars based on p-value
#envstat$significance <- cut(envstat$pvalue, 
 #                           breaks = c(-Inf, 0.001, 0.01, 0.05, Inf), 
  #                          labels = c("***", "**", "*", ""))

envstat_significance <- cut(envstat,
                            breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                            labels = c("***", "**", "*", ""))

rownames(envstat) <- colnames(predictor)
colnames(envstat) <- c("F","Var","PerceVar", "pvalue")
rda.snp.env.anova.ind <- envstat[order(envstat[,1],decreasing = T),]
rda.snp.env.anova.ind


#write.csv(rda.snp.env.anova.ind, file = "../dataset/rda/simple_rda_single_env_anova_sort_5000perm.csv")
#saveRDS(rda.snp.env.anova.ind, file = "../dataset/rda/simple_rda_single_env_anova_sort_5000perm.RDS")

write.csv(rda.snp.env.anova.ind, file = "../dataset/Table 1a.csv")
saveRDS(rda.snp.env.anova.ind, file = "../dataset/Table 1a.RDS")


### Marginal effect of each environmental variable

#By using the argument `by = "margin"`, an environmental variable will be tested with a model given the remnant variables.

rda.snp.env.anova.bymar <- anova.cca(rda.snp.env, model = "direct",by = "margin", parallel = 2,permutations = how(nperm = 5000))
rda.snp.env.anova.bymar

#write.csv(rda.snp.env.anova.bymar, file = "../dataset/rda/simple_rda_anova_5000perm_bymargin_38accessions_6envs_25phenos.csv")
#saveRDS(rda.snp.env.anova.bymar, file = "../dataset/rda/simple_rda_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")

#combine predictors

variables <- data.frame(lifespan, predictor, sel.mem, alsQ)


##------------------------------------------------------------------------------
## Partial RDA controlling phylogeny and space
##------------------------------------------------------------------------------

### Total effect of all environmental variables

#### Fit a partial RDA model
rda.snp.env.alsQ <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(as.matrix(PC1 + PC2 + PC3)), scale = F, data = variables)#control phylogeny
rda.snp.env.alsQ

RsquareAdj(rda.snp.env.alsQ)

#### Permutation test

rda.snp.env.alsQ.anova <- anova(rda.snp.env.alsQ, permutations = 5000)
rda.snp.env.alsQ.anova
#write.csv(rda.snp.env.alsQ.anova, file = "../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(rda.snp.env.alsQ.anova, file = "../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_38accessions_6envs_25phenos.RDS")

### Individual effect of each environmental variable

#phylogeny alone
env.anova <- lapply(1:ncol(predictor),function(x){anova(rda(Y ~ predictor[,x] + Condition(as.matrix(alsQ))), permutations = 5000)} )#adding covariate phylogeny
names(env.anova) <- colnames(predictor)
env.anova

#saveRDS(env.anova, file = "../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_5000perm.RDS")


tol.var <- sum(env.anova[[1]]$Variance)
envstat <- cbind(sapply(env.anova, function(x){x$F[1]}),
                 sapply(env.anova, function(x){x$Variance[1]}), 
                 sapply(env.anova, function(x){x$Variance[1]/tol.var})*100,
                 sapply(env.anova, function(x){x$`Pr(>F)`[1]}))

envstat <- as.data.frame(envstat)
colnames(envstat) <- c("F","Var","PerceVar", "pvalue")
envstat$significance <- cut(envstat$pvalue, 
                            breaks = c(-Inf, 0.001, 0.01, 0.05, Inf), 
                            labels = c("***", "**", "*", ""))

rownames(envstat) <- colnames(predictor)
rda.snp.env.alsQ.anova.ind <- envstat[order(envstat[,1],decreasing = T),]
rda.snp.env.alsQ.anova.ind

#write.csv(rda.snp.env.alsQ.anova.ind, file = "../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_sort_5000perm.csv")
#saveRDS(rda.snp.env.alsQ.anova.ind, file = "../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_sort_5000perm.RDS")
write.csv(rda.snp.env.alsQ.anova.ind, file = "../dataset/Table 1b.csv")


### Marginal effect of each environmental variable

rda.snp.env.alsQ.anova.bymar <- anova.cca(rda.snp.env.alsQ, model = "direct",by = "margin", parallel = 4, permutations = how(nperm = 5000))
rda.snp.env.alsQ.anova.bymar

#write.csv(rda.snp.env.alsQ.anova.bymar, file = "../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_bymargin_38accessions_6envs_25phenos.csv")
#saveRDS(rda.snp.env.alsQ.anova.bymar, file = "../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")
write.csv(rda.snp.env.alsQ.anova.bymar, file = "../dataset/Table S8.csv")



##------------------------------------------------------------------------------
## Partial RDA controlling spatial autocorrelation#own
##------------------------------------------------------------------------------
### Total effect of all environmental variables

#### Fit a partial RDA model

rda.snp.env.sp <- rda(as.matrix(Y) ~ as.matrix(predictor) + Condition(as.matrix(sel.mem)))#own control for space
rda.snp.env.sp

#### Permutation test

rda.snp.env.sp.anova <- anova(rda.snp.env.sp, permutations = 5000)
rda.snp.env.sp.anova

#write.csv(rda.snp.env.sp.anova, file = "../dataset/rda/partial_rda_fwselMEM_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(rda.snp.env.sp.anova, file = "../dataset/rda/partial_rda_fwselMEM_anova_5000perm_38accessions_6envs_25phenos.RDS")


##----------------------------------------------------------------------------------------------------------------------
# load results - necessary if computation takes times thus results generated and saved.   
##----------------------------------------------------------------------------------------------------------------------
rda.snp.alsQ.anova <- readRDS("../dataset/rda/simple_rda_phylogeny_anova_5000perm_38accessions_25phenos.RDS")

rda.snp.sp.anova <- readRDS("../dataset/rda/simple_rda_fwselMEM_anova_5000perm_38accessions_25phenos.RDS")

rda.snp.env.anova <- readRDS("../dataset/rda/simple_rda_anova_5000perm_38accessions_6envs_25phenos.RDS")

rda.snp.ls.anova <- readRDS("../dataset/rda/simple_rda_lifespan_anova_5000perm_38accessions_25phenos.RDS")

rda.snp.env.anova.ind <- readRDS("../dataset/rda/simple_rda_single_env_anova_5000perm.RDS")#**

rda.snp.env.anova.bymar <- readRDS("../dataset/rda/simple_rda_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")#**

rda.snp.env.alsQ.anova <- readRDS("../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_38accessions_6envs_25phenos.RDS")

rda.snp.env.alsQ.anova.ind <- readRDS("../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_5000perm.RDS")#**

rda.snp.env.alsQ.anova.bymar <- readRDS("../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")#**

rda.snp.env.sp.anova <- readRDS("../dataset/rda/partial_rda_fwselMEM_anova_5000perm_38accessions_6envs_25phenos.RDS")

###-----------------------------------------------------------------------------------------------------------------------------------------------


##-------------------------------------------------------------------------------
# ALTERNATIVE SCRIPTING: PARTIAL RDA MODELS 
##-------------------------------------------------------------------------------

# 5. Variance partitioning, with partial RDA (pRDA)

## Full model: trait variation explained by environment, space, phylogeny and lifespan
pRDAfull <- rda(as.matrix(Y) ~ as.matrix(predictor) + as.matrix(sel.mem) + as.matrix(alsQ) + as.matrix(lifespan))
RsquareAdj(pRDAfull)
aovpRDAfull <- anova(pRDAfull)
aovpRDAfull
summary(pRDAfull)

RsquareAdj(pRDAfull)

#### Permutation test

pRDAfull.anova <- anova(pRDAfull, permutations = 5000)
pRDAfull.anova

#write.csv(pRDAfull.anova, file = "../dataset/rda/simple_rda_full_model_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDAfull.anova, file = "../dataset/rda/simple_rda_full_model_anova_5000perm_38accessions_6envs_25phenos.RDS")


# Pure environment model: accounting for space, phylogeny and lifespan
#pRDAclim <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3 + ls),  variables)

# accounting for phylogeny alone
pRDAclim <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(PC1 + PC2 + PC3),  variables)
#pRDAclim <- rda(as.matrix(Y) ~ as.matrix(predictor) + Condition(as.matrix(alsQ)))
RsquareAdj(pRDAclim)
aovpRDAclim <- anova(pRDAclim)
aovpRDAclim
summary(pRDAclim)

#### Permutation test

pRDAclim.anova <- anova(pRDAclim, permutations = 5000)
pRDAclim.anova 
#write.csv(pRDAclim.anova, file = "../dataset/rda/partial_rda_pure_climate_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDAclim.anova, file = "../dataset/rda/partial_rda_pure_climate_anova_5000perm_38accessions_6envs_25phenos.RDS")


## Pure phylogeny: accounting for environment alone
pRDAstruct <- rda(formula = Y ~ PC1 + PC2 + PC3 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  variables)
RsquareAdj(pRDAstruct)
aovpRDAstruct <- anova(pRDAstruct)
aovpRDAstruct
summary(pRDAstruct)

#### Permutation test

pRDAstruct.anova <- anova(pRDAstruct, permutations = 5000)
pRDAstruct.anova
#write.csv(pRDAstruct.anova, file = "../dataset/rda/partial_rda_pure_phylogeny_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDAstruct.anova, file = "../dataset/rda/partial_rda_pure_phylogeny_anova_5000perm_38accessions_6envs_25phenos.RDS")


#pure geography: #accounting for environment, lifespan and phylogeny
pRDAgeog <- rda(formula = Y ~ MEM1 + MEM2 + MEM3 + MEM4 + Condition(PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + ls),  variables)
RsquareAdj(pRDAgeog)
aovpRDAgeog <- anova(pRDAgeog)
aovpRDAgeog
summary(pRDAgeog)

#### Permutation test

pRDAgeog.anova <- anova(pRDAgeog, permutations = 5000)
pRDAgeog.anova
#write.csv(pRDAgeog.anova, file = "../dataset/rda/partial_rda_pure_space_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDAgeog.anova, file = "../dataset/rda/partial_rda_pure_space_anova_5000perm_38accessions_6envs_25phenos.RDS")

#pure life-history/lifespan: accounting for environment, space and phylogeny
pRDAls <- rda(formula = Y ~ ls + Condition(PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + MEM1 + MEM2 + MEM3 + MEM4),  variables)
RsquareAdj(pRDAls)
aovpRDAls <- anova(pRDAls)
aovpRDAls
summary(pRDAls)

#### Permutation test

pRDAls.anova <- anova(pRDAls, permutations = 5000)
pRDAls.anova
#write.csv(pRDAls.anova, file = "../dataset/rda/partial_rda_pure_lifespan_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDAls.anova, file = "../dataset/rda/partial_rda_pure_lifespan_anova_5000perm_38accessions_6envs_25phenos.RDS")

##--------------------------------------------------------------------------------
# additional models: two-way
##--------------------------------------------------------------------------------

#environment + space conditioning on phylogeny and/or lifespan
pRDA.clim.sp <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + MEM1 + MEM2 + MEM3 + MEM4 + Condition(PC1 + PC2 + PC3 + ls),  variables)
RsquareAdj(pRDA.clim.sp)
aovpRDAclimsp <- anova(pRDA.clim.sp)
aovpRDAclimsp
summary(pRDA.clim.sp)

#### Permutation test

pRDA.clim.sp.anova <- anova(pRDA.clim.sp, permutations = 5000)
pRDA.clim.sp.anova

#write.csv(pRDA.clim.sp.anova, file = "../dataset/rda/partial_rda_climate_space_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.clim.sp.anova, file = "../dataset/rda/partial_rda_climate_space_anova_5000perm_38accessions_6envs_25phenos.RDS")


#environment + phylogeny conditioning on space and/or lifespan
pRDA.clim.phy <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + PC1 + PC2 + PC3 + Condition(MEM1 + MEM2 + MEM3 + MEM4 + ls),  variables)
RsquareAdj(pRDA.clim.phy)
aovpRDAclimphy <- anova(pRDA.clim.phy)
aovpRDAclimphy
summary(pRDA.clim.phy)

#### Permutation test

pRDA.clim.phy.anova <- anova(pRDA.clim.phy, permutations = 5000)
pRDA.clim.phy.anova

#write.csv(pRDA.clim.phy.anova, file = "../dataset/rda/partial_rda_climate_phylogeny_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.clim.phy.anova, file = "../dataset/rda/partial_rda_climate_phylogeny_anova_5000perm_38accessions_6envs_25phenos.RDS")


#phylogeny + space conditioning on environment and/or lifespan
pRDA.phy.sp <- rda(formula = Y ~ MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + ls),  variables)
RsquareAdj(pRDA.phy.sp)
aovpRDAphysp <- anova(pRDA.phy.sp)
aovpRDAphysp
summary(pRDA.phy.sp)

#### Permutation test

pRDA.phy.sp.anova <- anova(pRDA.phy.sp, permutations = 5000)
pRDA.phy.sp.anova

#write.csv(pRDA.phy.sp.anova, file = "../dataset/rda/partial_rda_phylogeny_space_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.phy.sp.anova, file = "../dataset/rda/partial_rda_phylogeny_space_anova_5000perm_38accessions_6envs_25phenos.RDS")


#environment + lifespan  conditioning on space and phylogeny
pRDA.clim.ls <- rda(formula = Y ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + ls + Condition(MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3),  variables)
RsquareAdj(pRDA.clim.ls)
aovpRDAclimls <- anova(pRDA.clim.ls)
aovpRDAclimls
summary(pRDA.clim.ls)

#### Permutation test

pRDA.clim.ls.anova <- anova(pRDA.clim.ls, permutations = 5000)
pRDA.clim.ls.anova

#write.csv(pRDA.clim.ls.anova, file = "../dataset/rda/partial_rda_climate_lifespan_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.clim.ls.anova, file = "../dataset/rda/partial_rda_climate_lifespan_anova_5000perm_38accessions_6envs_25phenos.RDS")


#phylogeny + lifespan  conditioning on space and climate
pRDA.phy.ls <- rda(formula = Y ~  PC1 + PC2 + PC3 + ls + Condition(MEM1 + MEM2 + MEM3 + MEM4 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  variables)
RsquareAdj(pRDA.phy.ls)
aovpRDAphyls <- anova(pRDA.phy.ls)
aovpRDAphyls
summary(pRDA.phy.ls)

#### Permutation test

pRDA.phy.ls.anova <- anova(pRDA.phy.ls, permutations = 5000)
pRDA.phy.ls.anova

#write.csv(pRDA.phy.ls.anova, file = "../dataset/rda/partial_rda_phylogeny_lifespan_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.phy.ls.anova, file = "../dataset/rda/partial_rda_phylogeny_lifespan_anova_5000perm_38accessions_6envs_25phenos.RDS")


#spatial + lifespan  conditioning on phylogeny and climate
pRDA.sp.ls <- rda(formula = Y ~  MEM1 + MEM2 + MEM3 + MEM4 + ls + Condition(PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  variables)
RsquareAdj(pRDA.sp.ls)
aovpRDAspls <- anova(pRDA.sp.ls)
aovpRDAspls
summary(pRDA.sp.ls)

#### Permutation test

pRDA.sp.ls.anova <- anova(pRDA.sp.ls, permutations = 5000)
pRDA.sp.ls.anova

#write.csv(pRDA.sp.ls.anova, file = "../dataset/rda/partial_rda_space_lifespan_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.sp.ls.anova, file = "../dataset/rda/partial_rda_space_lifespan_anova_5000perm_38accessions_6envs_25phenos.RDS")

# three way

#lifespan+space+phylogeny conditioning on env
pRDA.ls.phy.sp <- rda(formula = Y ~  MEM1 + MEM2 + MEM3 + MEM4 + ls + PC1 + PC2 + PC3 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  variables)
RsquareAdj(pRDA.ls.phy.sp)
aovpRDAlsphysp <- anova(pRDA.ls.phy.sp)
aovpRDAlsphysp
summary(pRDA.ls.phy.sp)

#### Permutation test

pRDA.ls.phy.sp.anova <- anova(pRDA.ls.phy.sp, permutations = 5000)
pRDA.ls.phy.sp.anova

#write.csv(pRDA.ls.phy.sp.anova, file = "../dataset/rda/partial_rda_phylogeny_space_lifespan_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.ls.phy.sp.anova, file = "../dataset/rda/partial_rda_phylogeny_space_lifespan_anova_5000perm_38accessions_6envs_25phenos.RDS")

##-------------------------------------------------
#env+sp+phy conditioning on lifespan

pRDA.env.sp.phy <- rda(formula = Y ~  MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(ls),  variables)
RsquareAdj(pRDA.env.sp.phy)
aovpRDAenvspphy <- anova(pRDA.env.sp.phy)
aovpRDAenvspphy
summary(pRDA.env.sp.phy)

#### Permutation test

pRDA.env.sp.phy.anova <- anova(pRDA.env.sp.phy, permutations = 5000)
pRDA.env.sp.phy.anova

#write.csv(pRDA.env.sp.phy.anova, file = "../dataset/rda/partial_rda_phylogeny_space_environment_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.env.sp.phy.anova, file = "../dataset/rda/partial_rda_phylogeny_space_environment_anova_5000perm_38accessions_6envs_25phenos.RDS")

##-----------------------------------------------------
#env+ls+phy conditioning on space
pRDA.env.ls.phy <- rda(formula = Y ~  ls + PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(MEM1 + MEM2 + MEM3 + MEM4),  variables)
RsquareAdj(pRDA.env.ls.phy)
aovpRDAenvlsphy <- anova(pRDA.env.ls.phy)
aovpRDAenvlsphy
summary(pRDA.env.ls.phy)

#### Permutation test

pRDA.env.ls.phy.anova <- anova(pRDA.env.ls.phy, permutations = 5000)
pRDA.env.ls.phy.anova

#write.csv(pRDA.env.ls.phy.anova, file = "../dataset/rda/partial_rda_phylogeny_lifespan_environment_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.env.ls.phy.anova, file = "../dataset/rda/partial_rda_phylogeny_lifespan_environment_anova_5000perm_38accessions_6envs_25phenos.RDS")

##-------------------------------------------
#space+env+ls conditioning on phy
pRDA.sp.env.ls <- rda(formula = Y ~  ls + MEM1 + MEM2 + MEM3 + MEM4 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(PC1 + PC2 + PC3),  variables)
RsquareAdj(pRDA.sp.env.ls)
aovpRDAspenvls <- anova(pRDA.sp.env.ls)
aovpRDAspenvls
summary(pRDA.sp.env.ls)

#### Permutation test

pRDA.sp.env.ls.anova <- anova(pRDA.sp.env.ls, permutations = 5000)
pRDA.sp.env.ls.anova

#write.csv(pRDA.sp.env.ls.anova, file = "../dataset/rda/partial_rda_space_lifespan_environment_anova_5000perm_38accessions_6envs_25phenos.csv")
#saveRDS(pRDA.sp.env.ls.anova, file = "../dataset/rda/partial_rda_space_lifespan_environment_anova_5000perm_38accessions_6envs_25phenos.RDS")


##----------------------------------------------------------------------------------
# Results
##----------------------------------------------------------------------------------
## Partitioning trait variation

#Now, we can look at our results. With the summary table of RDA, we can access the proportion of trait variation 
#explained by phylogeny, spatial autocorrelation and environmental variables, respectively. 
#For example, in the summary table of `rda.snp.alsQ`, we can find that about 15% of variation is explained 

rda.snp.alsQ
rda.snp.sp
rda.snp.env


#Three RDA models are significant in the permutation test.

rda.snp.alsQ.anova
rda.snp.sp.anova
rda.snp.env.anova


#To calculate adjusted $R^2$, we can use `RsquareAdj` function.

RsquareAdj(rda.snp.alsQ)
RsquareAdj(rda.snp.sp)
RsquareAdj(rda.snp.env)



rda.snp.env.alsQ
rda.snp.env.sp

RsquareAdj(rda.snp.env.alsQ)
RsquareAdj(rda.snp.env.sp)

rda.snp.env.alsQ.anova
rda.snp.env.sp.anova


# alternative results
pRDAclim 
pRDAstruct 
pRDAgeog 
pRDAls


RsquareAdj(pRDAclim)
RsquareAdj(pRDAstruct)
RsquareAdj(pRDAgeog)
RsquareAdj(pRDAls)



pRDAclim.anova
pRDAstruct.anova
pRDAgeog.anova
pRDAls.anova


#addtional models

pRDA.clim.sp
pRDA.clim.phy
pRDA.phy.sp

pRDA.clim.sp.anova
pRDA.clim.phy.anova
pRDA.phy.sp.anova

pRDA.clim.ls.anova
pRDA.phy.ls.anova
pRDA.sp.ls.anova

rda.snp.env.anova.ind

# I can further investigate the individual effects and marginal effects of environmental variables.

# visualize tables summarizing the anova results for all environmental variables (one variable was fitted in an RDA model at a time)
anova_matrix <- rda.snp.env.anova.ind
#anova_matrix <- round(anova_matrix, 4)

round_numeric <- function(x, digits = 4) {
  
  if (is.numeric(x)) {
    return(round(x, digits))
  }
  
  if (is.list(x)) {
    return(lapply(x, round_numeric, digits = digits))
  }
  
  if (is.data.frame(x)) {
    x[] <- lapply(x, round_numeric, digits = digits)
    return(x)
  }
  
  return(x)
}

anova_matrix <- round_numeric(anova_matrix)

# individual effects and marginal effects without conditioning on phylogeny,
rda.snp.env.anova.ind
rda.snp.env.anova.bymar

# individual effects and marginal effects controlling the effect of phylogeny
rda.snp.env.alsQ.anova.ind
rda.snp.env.alsQ.anova.bymar


# prepare data for making a stack plot

## 0. full model: calculate the proportion of explained trait variation (including environment+space+phylogeny+lifespan)
expvars0 <-
  c(summary(pRDAfull)$partial.chi/summary(pRDAfull)$tot.chi, 
    summary(pRDAfull)$constr.chi/summary(pRDAfull)$tot.chi,
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100

## 1. pure climate: calculate the proportion of explained trait variation (accounting for phylogeny, lifespan and spatial autocorrelation)
expvars1 <-
  c(summary(pRDAclim)$partial.chi/summary(pRDAclim)$tot.chi, 
    summary(pRDAclim)$constr.chi/summary(pRDAclim)$tot.chi,
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100

## 2. phylogeny: calculate the proportion of explained trait variation (accounting for environment, lifespan and space)
expvars2 <-
  c(summary(pRDAstruct)$partial.chi/summary(pRDAstruct)$tot.chi, 
    summary(pRDAstruct)$constr.chi/summary(pRDAstruct)$tot.chi,
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100

## 3. pure space: calculate the proportion of explained trait variation (including models accounting for environment, lifespan and population structure)
expvars3 <-
  c(summary(pRDAgeog)$partial.chi/summary(pRDAgeog)$tot.chi, # variation explained by population structure
    summary(pRDAgeog)$constr.chi/summary(pRDAgeog)$tot.chi, # variation explained exclusively by space
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 4. pure lifespan: calculate the proportion of explained trait variation (including models accounting for environment, lifespan and population structure)
expvars4 <-
  c(summary(pRDAls)$partial.chi/summary(pRDAls)$tot.chi, # variation explained by covariates
    summary(pRDAls)$constr.chi/summary(pRDAls)$tot.chi, # variation explained exclusively by lifespan
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env

#additional models

## 5. climate and space: calculate the proportion of explained trait variation (accounting for lifespan and phylogeny)
expvars5 <-
  c(summary(pRDA.clim.sp)$partial.chi/summary(pRDA.clim.sp)$tot.chi, # variation explained by covariates
    summary(pRDA.clim.sp)$constr.chi/summary(pRDA.clim.sp)$tot.chi, # variation explained exclusively by climate and space
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 6. climate and phylogeny: calculate the proportion of explained trait variation (accounting for lifespan and space)
expvars6 <-
  c(summary(pRDA.clim.phy)$partial.chi/summary(pRDA.clim.phy)$tot.chi, # variation explained by covariates
    summary(pRDA.clim.phy)$constr.chi/summary(pRDA.clim.phy)$tot.chi, # variation explained exclusively by climate and phylogeny
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 7. space and phylogeny: calculate the proportion of explained trait variation (accounting for environment, and lifespan)
expvars7 <-
  c(summary(pRDA.phy.sp)$partial.chi/summary(pRDA.phy.sp)$tot.chi, # variation explained by covariates
    summary(pRDA.phy.sp)$constr.chi/summary(pRDA.phy.sp)$tot.chi, # variation explained exclusively by space and phylogeny
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env

#more models

## 8. environment and lifespan: calculate the proportion of explained trait variation (accounting for phylogeny and space)
expvars8 <-
  c(summary(pRDA.clim.ls)$partial.chi/summary(pRDA.clim.ls)$tot.chi, # variation explained by covariates
    summary(pRDA.clim.ls)$constr.chi/summary(pRDA.clim.ls)$tot.chi, # variation explained exclusively by environment and lifespan
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 9. phylogeny and lifespan: calculate the proportion of explained trait variation (accounting for environment and space)
expvars9 <-
  c(summary(pRDA.phy.ls)$partial.chi/summary(pRDA.phy.ls)$tot.chi, # variation explained by covariates
    summary(pRDA.phy.ls)$constr.chi/summary(pRDA.phy.ls)$tot.chi, # variation explained exclusively by phylogeny and lifespan
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 10. space and lifespan: calculate the proportion of explained trait variation (accounting for environment and phylogeny)
expvars10 <-
  c(summary(pRDA.sp.ls)$partial.chi/summary(pRDA.sp.ls)$tot.chi, # variation explained by covariates
    summary(pRDA.sp.ls)$constr.chi/summary(pRDA.sp.ls)$tot.chi, # variation explained exclusively by space and lifespan
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 11. environment: calculate the proportion of explained trait variation (without conditioning)
expvars11 <-
  c(summary(rda.snp.env)$partial.chi/summary(rda.snp.env)$tot.chi, # variation explained by environment
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi, # variation explained exclusively by env
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 12. spatial: calculate the proportion of explained trait variation (without conditioning)
expvars12 <-
  c(summary(rda.snp.sp)$partial.chi/summary(rda.snp.sp)$tot.chi, # variation unexplained 
    summary(rda.snp.sp)$constr.chi/summary(rda.snp.sp)$tot.chi, # variation explained exclusively by spatial
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 13. phylogeny: calculate the proportion of explained trait variation (without conditioning)
expvars13 <-
  c(summary(rda.snp.alsQ)$partial.chi/summary(rda.snp.alsQ)$tot.chi, # variation unexplained
    summary(rda.snp.alsQ)$constr.chi/summary(rda.snp.alsQ)$tot.chi, # variation explained exclusively by phylogeny
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


## 14. lifespan: calculate the proportion of explained trait variation (without conditioning)
expvars14 <-
  c(summary(rda.snp.ls)$partial.chi/summary(rda.snp.ls)$tot.chi, # variation explained by unexplained
    summary(rda.snp.ls)$constr.chi/summary(rda.snp.ls)$tot.chi, # variation explained exclusively by lifespan
    summary(rda.snp.env)$constr.chi/summary(rda.snp.env)$tot.chi )*100 # variation explained exclusively by env


# format as a data.frame for ggplot to make a stack plot
#pure environment, space, phylogeny and their residuals (without lifespan)
#expvar.data2 <- data.frame(type = factor(c(rep("Trait\nvariation", 4)),levels = c("Trait\nvariation")),
#                          Factor = factor(c(c("Environment", "Space", "Population structure", "Residual")), levels = c("Environment", "Space", "Population structure", "Residual")),
#                         value = c(c(expvars1[2], expvars3[2], expvars2[2], 100 - (expvars1[2]+ expvars2[2] + expvars3[2])))#
#)


#note: includes lifespan simplified
#pure environment, space, lifespan, phylogeny and their residuals
expvar.data2 <- data.frame(type = factor(c(rep("Trait\nvariation", 5)),levels = c("Trait\nvariation")),
                          Factor = factor(c(c("Environment", "Space", "Phylogeny", "Lifespan","Residual")), levels = c("Environment", "Space", "Phylogeny", "Lifespan", "Residual")),
                         value = c(c(expvars1[2], expvars3[2], expvars2[2], expvars4[2], 100 - (expvars1[2]+ expvars2[2] + expvars3[2] + expvars4[2])))#
)


#not including residuals

## format as a data.frame for ggplot to make a stack plot
expvar.data <- data.frame(type = factor(c(rep("Trait\nvariation1", 6),rep(c("Trait\nvariation2", "Trait\nnvariation3"), times = 1, each = 4)), levels = c("Trait\nvariation1","Trait\nvariation2", "Trait\nnvariation3")),
                          Factor = factor(c(c("Environment + Space", "Environment + Phylogeny", "Phylogeny + Space", "Environment + Lifespan", "Phylogeny + Lifespan", "Space + Lifespan"),rep(c("Environment", "Space", "Phylogeny", "Lifespan"), 2)), levels = c("Environment", "Environment + Space","Space", "Environment + Phylogeny", "Phylogeny", "Phylogeny + Space", "Lifespan", "Environment + Lifespan", "Phylogeny + Lifespan", "Space + Lifespan")),
                          value = c(c(expvars5[2], expvars6[2], expvars7[2], expvars8[2], expvars9[2],expvars10[2]),#predictor combinations
                                    c(expvars11[1], expvars12[1], expvars13[1], expvars14[1]),#without conditioning 
                                    c(expvars1[2], expvars3[2], expvars2[2], expvars4[2]))#after conditioning
)

#write.csv(expvar.data, file = "../dataset/rda/predictors_variance_explanation_25_phenos.csv")
##-----------------------------------------------------------------------------------------------------------------------------------
#load saved data from earlier models fitted 

rda.snp.env.anova.ind <- readRDS("../dataset/rda/simple_rda_single_env_anova_5000perm.RDS")

rda.snp.env.anova.bymar <- readRDS("../dataset/rda/simple_rda_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")

rda.snp.env.alsQ.anova <- readRDS("../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_38accessions_6envs_25phenos.RDS")

rda.snp.env.alsQ.anova.ind <- readRDS("../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_5000perm.RDS")

rda.snp.env.alsQ.anova.bymar <- readRDS("../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")

#---------------------------------------------------------------------------------------------------------------------------------------------------------------------#


##------------------------------------------------------------------------------
# load ANOVA results of individual environmental variables
##------------------------------------------------------------------------------

## 1. load the anova of single variable model

env.anova <- readRDS("../dataset/rda/simple_rda_single_env_anova_5000perm.RDS")

tol.var <- sum(env.anova[[1]]$Variance)

envstat <- cbind(sapply(env.anova, function(x){x$F[1]}),
                 sapply(env.anova, function(x){x$Variance[1]}),
                 sapply(env.anova, function(x){x$Variance[1]/tol.var})*100,
                 sapply(env.anova, function(x){x$`Pr(>F)`[1]}))
rownames(envstat) <- colnames(predictor)
colnames(envstat) <- c("F","Var","PerceVar", "pvalue")

#write.csv(envstat, file = "../dataset/rda/simple_rda_anova_individual_effect_env_vars.csv")

## 2. load anova of single variable model conditioning on phylogeny
env.anova <- readRDS("../dataset/rda/partial_rda_conditioning_phylogeny_38accessions_single_env_anova_5000perm.RDS")

tol.var <- sum(env.anova[[1]]$Variance)

envstat2 <- cbind(sapply(env.anova, function(x){x$F[1]}),
                  sapply(env.anova, function(x){x$Variance[1]}),
                  sapply(env.anova, function(x){x$Variance[1]/tol.var})*100,
                  sapply(env.anova, function(x){x$`Pr(>F)`[1]}))
rownames(envstat2) <- colnames(predictor)
colnames(envstat2) <- c("F","Var","PerceVar", "pvalue")

#write.csv(envstat2, file = "../dataset/rda/partial_rda_anova_individual_effect_env_vars.csv")

## 3. load the anova of marginal effect
env.anova <- readRDS("../dataset/rda/simple_rda_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")


envstat3 <- cbind(env.anova$F[1:6],
                  env.anova$Variance[1:6],
                  env.anova$Variance[1:6]/tol.var*100,
                  env.anova$`Pr(>F)`[1:6])
rownames(envstat3) <- attributes(env.anova)$row.names[1:6]
colnames(envstat3) <- c("F","Var","PerceVar", "pvalue")

#write.csv(envstat3, file = "../dataset/rda/simple_rda_bymargin_anova_individual_effect_env_vars_new.csv")

## 4. load anova of marginal effect conditioning on phylogeny
env.anova <- readRDS("../dataset/rda/partial_rda_effect_of_environmental_variables_anova_5000perm_bymargin_38accessions_6envs_25phenos.RDS")

envstat4 <- cbind(env.anova$F[1:6],
                  env.anova$Variance[1:6],
                  env.anova$Variance[1:6]/tol.var*100,
                  env.anova$`Pr(>F)`[1:6])
rownames(envstat4) <- attributes(env.anova)$row.names[1:6]
colnames(envstat4) <- c("F","Var","PerceVar", "pvalue")

#write.csv(envstat4, file = "../dataset/rda/partial_rda_bymargin_anova_individual_effect_env_vars_new.csv")

## format as a data.frame for ggplot to make a grouped bar chart

#with marginal effects
prop_axes<-data.frame(env=rep(rownames(envstat),4),
                      variance_expl = c(envstat[,"PerceVar"], 
                                        envstat2[,"PerceVar"],envstat3[,"PerceVar"],envstat4[,"PerceVar"]),
                      Method = factor(c(rep("simple_single",6), rep("partial_single",6),rep("simple_margin",6),
                                        rep("partial_margin",6)),
                                      levels = c("simple_single","partial_single","simple_margin","partial_margin") )
)

#without marginal
prop_axes<-data.frame(env=rep(rownames(envstat),2),
                     variance_expl = c(envstat[,"PerceVar"], envstat2[,"PerceVar"]),
                    Method = factor(c(rep("simple_single",6), rep("partial_single",6)),
                                   levels = c("simple_single","partial_single"))
)


#write.csv(prop_axes, file = "../dataset/rda/proportions_individual_env_38accessions_25_phenos.csv")

## modify the labels of environmental variables to make them more intelligible
prop_axes$env <- as.character(prop_axes$env)
prop_axes$env[grep(prop_axes$env, pattern = "Bio3_T")] <- "Isothermality"
prop_axes$env[grep(prop_axes$env, pattern = "Bio4_T")] <- "Temperature seasonality"
prop_axes$env[grep(prop_axes$env, pattern = "Bio8_T")] <- "Mean Temperature of wettest quarter"
prop_axes$env[grep(prop_axes$env, pattern = "Bio9_T")] <- "Mean Temperature of driest quarter"
prop_axes$env[grep(prop_axes$env, pattern = "Bio17_P")] <- "Precipitation of driest quarter"
prop_axes$env[grep(prop_axes$env, pattern = "Bio19_P")] <- "Precipitation of coldest quarter"
#-------------------------------------------------------------------------

# make figures of explained phenotypic variation
#pdf(file = paste("rda_variation_part_of_pheno_and_phylo_struct.pdf"))
library(ggplot2)
# All models put together in a plot

#pdf("rda_variance_partitioning_of_traits_by_all_predictors_simple_partial.pdf", height=5, width = 6)
varplot <-
  ggplot(expvar.data, aes(fill=Factor, y=value, x=type, label = round(value, digits = 2))) +
  #coord_flip() +
  geom_bar(position="stack", stat="identity")+
  geom_text(size = 5, position = position_stack(vjust = 0.5))+
  ylab("Explained variation (%)")+
  xlab("")+
  #coord_cartesian(xlim = c(1, 3),clip = "off")+
  coord_cartesian(xlim = c(1, 3), ylim = c(0, 150), clip = "off")+
  annotate("text", x = -0.2, y = 105, label = "bold(A)", parse = TRUE, size = 8) +
  
  #labs(tag = "A") +
  #scale_fill_manual(values = c("#FF9966","#9999FF", "#99CCFF", "#DCDCDC"))+#without lifespan
  scale_fill_manual(values = c("#ef8a62","#9999FF", "#abd9e9", "wheat","#99FF99", "#ffffbf","#f3c9f2","#77CCCC","#DDDD77", "paleturquoise"))+ 
  scale_x_discrete(labels = c("Trait\nvariation1", "Trait\nvariation2","Trait\nvariation3"))+
  theme(axis.text.x=element_text(size=11),
        legend.text=element_text(size=14,face="bold"),
        axis.title=element_text(size=16,face="bold"),
        legend.title = element_blank(),
        legend.position = c(1.1, 0.95),
        #legend.position = c(0.25, 0.92),
        legend.justification = c(0, 1),
        text = element_text(size = 12,face = "bold"),
        #panel.background = element_rect(fill = 'white', colour = 'white')
        plot.margin = unit(c(2,20,1,3),"cm")
        #plot.margin = unit(c(2,2,2,2),"cm")
  )

varplot
#dev.off()

# sub-setting: environment, space, phylogeny, and lifespan. For pure contribution of each predictor, others were used as covariates for their respective pure contributions

#read data
expvar_data2 <- read.csv("../dataset/rda/expvar.data2_new.csv")

#guide order
guide_order <- c("Environment","Space","Phylogeny","Lifespan", "Confounded","Unexplained")
expvar_data2$Factor <- factor(expvar_data2$Factor,levels = guide_order )

#pdf("phenos_variance_partitioning_pRDA_new.pdf", height=5, width = 6)
varplot <-
  ggplot(expvar_data2, aes(fill=Factor, y=value, x=type, label = round(value, digits = 2))) +
  #coord_flip() +
  geom_bar(position="stack", stat="identity")+
  geom_text(size = 5, position = position_stack(vjust = 0.5))+
  ylab("Explained variation (%)")+
  xlab("")+
  #coord_cartesian(xlim = c(1, 3),clip = "off")+
  coord_cartesian(xlim = c(1, 3),clip = "off")+
  #coord_cartesian(xlim = c(1, 3), ylim = c(0, 150), clip = "off")+
  annotate("text", x = -0.2, y = 105, label = "bold(A)", parse = TRUE, size = 8) +
  
  #labs(tag = "A") +
  #scale_fill_manual(values = c("#FF9966","#9999FF", "#99CCFF", "#DCDCDC"))+#without lifespan
  scale_fill_manual(values = c("#99FF99", "#77CCCC", "#abd9e9","wheat","#ffffbf", "grey"))+ 
  #scale_x_discrete(labels = c("Trait\nvariation1", "Trait\nvariation2","Trait\nvariation3"))+
  scale_x_discrete(labels = c("Trait\nvariation"))+
  theme(axis.text.x=element_text(size=11),
        legend.text=element_text(size=14,face="bold"),
        axis.title=element_text(size=16,face="bold"),
        legend.title = element_blank(),
        legend.position = c(1.1, 0.95),
        #legend.position = c(0.25, 0.92),
        legend.justification = c(0, 1),
        text = element_text(size = 12,face = "bold"),
        #panel.background = element_rect(fill = 'white', colour = 'white')
        #plot.margin = unit(c(2,20,1,3),"cm")
        plot.margin = unit(c(2,20,1,5),"cm")#
        #plot.margin = unit(c(2,2,2,2),"cm")
  )

varplot
#dev.off()

# with marginal
#pdf("rda_variation_part_of_ind_vars_simple_partial.pdf", height=5, width = 8)
varbars <-
  ggplot(prop_axes, aes(y=variance_expl, x=env, fill=Method)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.8) +
  scale_fill_manual(values=c('dimgray','gray', '#b3cde3','paleturquoise')) +#'blue', 'deepskyblue'
  ylab("Explained trait \nvariation (%)") +
  xlab("") +
  #coord_cartesian(clip = "off", xlim = c(1,12), ylim = c(0,4))+
  coord_cartesian(clip = "off", xlim = c(1,6), ylim = c(0,8))+#own (xlim =-1,7 and ylim= 0,12 are used to define limits of x and y axis (infer from values)
  #annotate("text", x = -0.2, y = 7.5, label = "bold(B)",parse = TRUE, size = 8) +#help
  annotate("text", x = -0.2, y = 20, label = "bold(B)",parse = TRUE, size = 8) +#own (x=-0.2 and y=22 are used to position label B )
  theme(axis.text.x=element_text(size=12, angle = 60, hjust=1, face="bold"), axis.text.y=element_text(size=12),
        axis.title.y = element_text(size=16, face="bold"), legend.text = element_text(size=13, face="bold"),
        #legend.title = element_text(size=14, face="bold"),
        legend.title = element_blank(),
        legend.position = "bottom")

varbars
#dev.off()

#without marginal
#pdf("rda_variation_part_of_ind_vars_simple_partial2_new.pdf", height=5, width = 8)
varbars <-
  ggplot(prop_axes, aes(y=variance_expl, x=env, fill=Method)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.8) +
  scale_fill_manual(values=c('dimgray','gray')) +# 'dimgray','gray', 'blue', 'deepskyblue'
  ylab("Explained trait \nvariation (%)") +
  xlab("") +
  #coord_cartesian(clip = "off", xlim = c(1,12), ylim = c(0,4))+#help
  coord_cartesian(clip = "off", xlim = c(1,6), ylim = c(0,12))+#own (xlim =-1,7 and ylim= 0,12 are used to define limits of x and y axis (infer from values)
  #annotate("text", x = -0.2, y = 7.5, label = "bold(B)",parse = TRUE, size = 8) +#help
  annotate("text", x = -0.2, y = 20, label = "bold(B)",parse = TRUE, size = 8) +#own (x=-0.2 and y=22 are used to position label B )
  theme(axis.text.x=element_text(size=12, angle = 60, hjust=1, face="bold"), axis.text.y=element_text(size=12),
        axis.title.y = element_text(size=16, face="bold"), legend.text = element_text(size=13, face="bold"),
        #legend.title = element_text(size=14, face="bold"),
        legend.title = element_blank(),
        legend.position = "bottom")

varbars
#dev.off()

#Finally, we visualize the results of variation partitioning.

library(ggplot2)
print(varplot + annotation_custom(ggplotGrob(varbars), xmin = 4, xmax = 6, ymin = -12, ymax = 62))#own (xmin=4 (corresponds to number that follows the first plot) and xmax=6 (corresponds to number of predictors) and ymin and ymax are used to position figures A nad B respectively

#dev.off()
#write.csv(prop_axes, file = "trait_var_explained_env_after_phylogeny_lifespan_correction.csv")

