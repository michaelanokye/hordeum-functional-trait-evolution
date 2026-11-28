
# Title: Trait partitioning based on redundancy analysis (RDA)

# Author: Michael Anokye
# Date: "2023-09-11 18:44:53 CEST"

rm(list=ls(all=TRUE)) #Removes all variables in the global environment

# Sys.time() # prints out the time and date you ran the code

# options(scipen = 999) # stops anything from being in scientific notation

# Install packages and load libraries

# 1. Loading data and creating genotype files

# a. get PCoA scores to correct for phylogenetic relatedness 
# b. selection on climatic variables
# c. get MEMs to represent spatial structure
# d. perform RDA

# Using blup-adjusted means of 2021-2023 dataset 

# Libraries

# Colors 
library(adegenet)
library(scales)
library(RColorBrewer)
#library(readxl)
library(plyr) # have to load plyr before dplyr (subsequent packages require dplyr), since if plyr loads after dplyr it messes up some dplyr functions
library(tidyverse)
library(car)
#library(xlsx)
library(Hmisc)
library(corrplot)
library(ggpubr)
#library(XLConnect)
library(lme4)
library(lmerTest)
library(emmeans)
library(nlme)
library(afex)
library(viridis)
library(igraph)
library(factoextra)
library(missMDA)
library(RColorBrewer)
library(devtools)
#library(ggbiplot) # have to have devtools loaded and install via install_github("vqv/ggbiplot")
library(psych)
#install.packages("ape")
#install.packages("phytools")
library(ape)
library(dplyr)
library(tidyr)
library(phytools)
#install.packages("fpc")
#install.packages("scatterplot3d")
#install.packages("FactoClass")
library(fpc)                # cluster.stats
# only for 3D PCA plots
library(scatterplot3d)      # scatterplot3d
library(FactoClass)         # addgrids3d


# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd() 


############################################################
# GETTING PHYLOGENETIC PCoA SCORES
############################################################

# read the genetic tree and mutate it into the correct format
# match genetic and phenotypic datasets before calculating cophenetic/ptristic distances


#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")#new tree
genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")


# plot the tree with node labels to check the node number where the tree will be rooted
par(mar=c(0,0,0,0))
plot.phylo(genTree_raw); nodelabels(cex=.5)
# I will root the tree at node 92, which is the split between Psathyrostachys and Dasypyrum
genTree_rooted <- root.phylo(genTree_raw, node = 92)
# have a quick look at the rooted tree
plot.phylo(genTree_rooted)
# looks good

plot(genTree_raw)


# Load the 'raw' phenotypic data (not completely raw; these are fitted values across accessions). The accessions not in the tree would be excluded (see below). Shoot_drybiomass is used as an example trait for starting. The pyhlogenetic tree includes only the accessions which are present in the phenotypic data.# own

library(ggplot2)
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

# check the accession names in the phenotypic data
unique(dtaPheno_raw$accession)
# ... and in the genetic tree
genTree_rooted$tip.label
# the names have to have the same format, which requires some manual work.
# I created a data frame with phenotypic data in one column and the corresponding
#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")


# remove NAs
accDict <- accDict[which(!is.na(accDict$gene.acc)),]

# remove Morex, GP and Igri. As a domesticated accessions, I do not expect 'natural' behaviour
accDict <- accDict[-grep("Hvul_Morex",accDict$pheno.acc),]
accDict <- accDict[-grep("Hvul_GP",accDict$pheno.acc),]
accDict <- accDict[-grep("Hvul_Igri",accDict$pheno.acc),]


# remove accessions in phenotype data that are not in genetic data
dtaPheno <- dtaPheno_raw[which(dtaPheno_raw$accession %in% accDict$pheno.acc),]
# rename phenotype accession to have the same names as genetic accession
for(n in 1:nrow(dtaPheno)){
  dtaPheno[n,1] <- accDict[which(dtaPheno[n,1] == accDict$pheno.acc),2]
}
# remove accessions in genetic data that are not in phenotype data
accs_to_keep <- genTree_rooted$tip.label[!genTree_rooted$tip.label %in% unique(dtaPheno$accession)]
genTree <- drop.tip(genTree_rooted ,accs_to_keep)
# check the new tree
plot.phylo(genTree)
# looks good

#####################################################################
# CALCULATING DISTANCES USING PATRISTIC 
#####################################################################

# Calculate patristic distances (pairwise branch length distances) and transpose them into ordination space via PCoA: 
# Note: Patristic distance or cophenetic distance serves similar purpose

pat_dist <- adephylo::distTips(genTree, tips = "all", method = c("patristic"), useC = TRUE)
# make PCoA from the pairwise patristic distances 
res_pcoa <- ape::pcoa(pat_dist)

# Check out the biplot

biplot(res_pcoa, dir.axis1=-1, dir.axis2=-1)


#Check the explained variation (Relative_eig) of each PCo:

res_pcoa$values

# save patristic distances in a matrix and write

pat_dist=as.matrix(pat_dist)
# write.csv(pat_dist, file = "../dataset/11_patristic.dist.38accs.csv")

#read in processed patristic distance matrix dataset
patristic_dist_acc <- read.csv("../dataset/11_patristic.dist.38accs.csv")#note that I added life_form column mannualy before reding in dataset

# perform PCoA (as this uses euclidean distances, this is a PCA; I just prefer the cmdscale command over prcomp)
patristic_dist_acc.2 = patristic_dist_acc[,3:40]
res.pcoa <- cmdscale(dist(scale(patristic_dist_acc.2)), eig=TRUE, k=3)


# create a vector defining cluster membership, i.e. the different ecotypes/life-history
#dtaPheno$ecotype <- as.factor(dtaPheno$ecotype)
#clusters <- as.character(patristic_dist_acc$ecotype)
clusters <- as.character(patristic_dist_acc$life_form)

#clusters <- patristic_dist_acc[,6]#own, 6 = ecotype in patristic_dist_acc
#clusters[clusters=="WEM"] <- 1
#clusters[clusters=="CA"] <- 2
#clusters[clusters=="NoA"] <- 3
#clusters[clusters=="CAP"] <- 4
#clusters[clusters=="PG"] <- 5
#clusters <- as.numeric(clusters)

clusters[clusters=="A"] <- 1
clusters[clusters=="P"] <- 2
clusters <- as.numeric(clusters)

phylo.pca = "PCA using phylogeny edge length"

# create a data frame for plotting
plot.PCA <- data.frame(ID=patristic_dist_acc[,1], # 1 = accession column in patristic_dist_acc data set
                       group=clusters,
                       PCox=res.pcoa$points[,1],
                       PCoy=res.pcoa$points[,2],
                       PCoz=res.pcoa$points[,3])

plot.PCA$col <- 'NA'
plot.PCA$col[which(clusters==1)] <- "#d8b365" # A
plot.PCA$col[which(clusters==2)] <- "#5ab4ac" # P

#write.csv(plot.PCA, file = "pca.phylogeny_new2.csv", row.names = FALSE) # use the three proxy PCoA axis to represent phylogeny 

# 2D plot
#pdf(file = "2021_2023_pca.geno.separated.by.edge.length.2d.pdf", height = 4, width = 5)
plot(plot.PCA[,3],plot.PCA[,4],col=plot.PCA$col,pch=19,
     xlab = paste0("PC1: ",
                   round((100* (res.pcoa$eig [1]/sum(res.pcoa$eig ))),digits = 4),
                   "%"),
     ylab = paste0("PC2: ",
                   round((100* (res.pcoa$eig [2]/sum(res.pcoa$eig ))),digits = 4),
                   "%"),
     main = phylo.pca)
#dev.off()

# 3D plot
#pdf(file = "2021_2023_pca.geno.separated.by.edge.length.3d.pdf")
s3d <- scatterplot3d(plot.PCA[,3:5],color=plot.PCA$col,
                     pch=19, grid=T, box=F, type='h', main = phylo.pca,
                     xlab = paste0("PC1: ",
                                   round((100* (res.pcoa$eig[1]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     ylab = paste0("PC2: ",
                                   round((100* (res.pcoa$eig[2]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     zlab = paste0("PC3: ",
                                   round((100* (res.pcoa$eig[3]/sum(res.pcoa$eig))),digits = 4),
                                   "%"),
                     angle =60)
addgrids3d(plot.PCA[,3:5], grid = c("xy", "xz", "yz"),angle = 60)
#dev.off()


####################################################################################################
####################################################################################################
####################################################################################################

# Selection of environmental variables 

# In my case, Chang et al., 2022 method adopted to group 19 climatic variables into 6 collinear or syntheic groups (refer to scrip - 09_pre_process_env_data_final.R)
# I selected one variable per collinear group by performing climatic niche modelling for the entire Hordeum clade using generalized linear models (GLM) implemented in ENMTools - Timo style: option 1. Model performance was evaluated using AIC (come back here)
# refer to my R script named: Identifying_representative_environmental_predictors
# Other methods

# Forward variable selection environmental variables 

# Here, you can conduct forward selection of environmental variables, without and with accounting for spatial structure
# See: https://www.davidzeleny.net/anadat-r/doku.php/en:forward_sel_examples: option 2

##########################################skip############################################################
#library(psych)
#library(vegan)
#library(adegenet)
#library(caret)
#library(rgdal)
#library(lavaan)
#library(simba)
#library(ggpubr)
#library(adespatial)
# other libraries for spatial analysis
#library(gradientForest)       # gradientForest
#library(ade4)                 # dudi.pca
#library(PerformanceAnalytics) # chart.Correlation
#library(geosphere)            # distm
#library(vegan)                # vegdist
#library(ggplot2)
#library(gridExtra)            # grid.arrange
#library(SoDA)                 # geoXY

##########################################skip end############################################################

# Before generating distance based Moran eigen vector maps (MEMs) to represent spatial structure, read in datasets including:
# phenotypic data, life history, geo-coordinates, proxy PCoA axis, and selected climatic or environmental variables

# Read in phenotype 

merge.acc.all = dtaPheno_raw 
merge.acc.all <- merge.acc.all[, !names(merge.acc.all) %in% 
                                 c("species.short", "genus", "guide", "life_form", "ecotype", "substrate")]


merge.acc.all <- merge.acc.all[!merge.acc.all$accession %in% c("Hvul_Morex","Hvul_Igri","Hvul_GP"),]

# move accession to rownames and scale data

df <- scale(merge.acc.all %>% remove_rownames() %>% 
              column_to_rownames(var = 'accession'))

# save as dataframe
df=as.data.frame(df)

gen=df

dim(gen)

gen.imp <- apply(gen, 2, function(x) replace(x, is.na(x), as.numeric(names(which.max(table(x))))))# check missing data. NAs are replaced with mode (pick most frequent value for a column to replace NAs - mode)
sum(is.na(gen.imp)) # No NAs

# Read environmental predictors - six pre-selected variables 

#env <- read.csv("../dataset/12_Env_data_38accessions_6Env_variables_2.5m_new.csv")
env <- read.csv("../../../studies/RepresentativeEnvironmentalVariableSelection/resources/12_Env_data_38accessions_6Env_variables_2.5m_new.csv")


str(env) # Look at the structure of the data frame

# Confirm that genotypes and environmental data are in the same order
identical(rownames(gen), env[,1]) 
# TRUE


# RDA is a regression-based method, and so can be subject to problems when using highly correlated predictors (Dormann et al., 2013). 
# Generally, the |r| > 0.7 “rule of thumb” is a good guideline for removing correlated predictors. 
# We will also check for multicollinearity using Variance Inflation Factors (VIF), below. 

pairs.panels(env[,2:7], scale=T) # Bio3_T and Bio4_T correlation (-0.76) slightly above the threshold using representative variables per collinear group. 

library(corrplot)
corrplot(cor(env[,2:7]), type="upper") # without scaling env

#Scale environmental predictors 
pred<- env[,c(2:7)]
unscaled_pred <- pred
pred[,c(1:6)] <- scale(pred[,c(1:6)])
pairs.panels(pred, scale=T)

#load life-history (binary data of zero's and one's for perennials and  annuals respectively)

#lifespan <- read.csv("../dataset/13_lifespan_new.csv", row.names = 1)
lifespan <- read.csv("../../../studies/LifeHistoryGroups/resources/13_lifespan_new.csv", row.names = 1)


# Identifying spatial (geographic) structure

# selection of spatial variables

# Moran's eigenvector maps (MEMs)

#* I used MEMs to model the spatial autocorrelation in RDA.

#* MEMs are computed based on the approach of [Forester et al. (2018)](https://onlinelibrary.wiley.com/doi/abs/10.1111/mec.14584). Please cite their work and also [Dray et al. (2006)](https://doi.org/10.1016/j.ecolmodel.2006.02.015) if you use the R codes showing here.

#* **Please note the forward selection requires considerable computational resources, so it's better to do it with a powerful computer.** 


#source("../dataset/11_Rfunctions.R") 
source("../../../studies/EnvironmentalVariablesClusteringSchmidStyle/resources/11_Rfunctions.R")# adapted from Chang et al., 2022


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
rownames(mem.full) <- geo$Accession_ID #own

## 2. Forward selection (datasets to compare should not have NAs)
fwsel.mem <- forward.sel(Y = as.matrix(gen), X = as.matrix(mem.full)) # significant if p-value < 0.05

# extract the significant MEMs (p < 0.05)
sel.mem <- mem.full[,colnames(mem.full) %in% fwsel.mem$variables]# four MEMs were identified. This will be used to represent spatial structure in downstream analysis

library("readr")
#save 
#write.csv(mem.full, file = "../dataset/15_Full_MEM.38accessions_new.csv")
#saveRDS(fwsel.mem, file = "../dataset/16_dbMEM_forward_selection_38accessionsvsFullMEM.RDS")


mem.full <- read.csv("../dataset/15_Full_MEM.38accessions_new.csv", row.names = 1)


# load the result of forward selection
fwsel.mem <- readRDS("../dataset/16_dbMEM_forward_selection_38accessionsvsFullMEM.RDS")


#a.pca.scores <- read.csv("../dataset/17_pca.phylogeny_new2.csv", row.names = 1)
a.pca.scores <- read.csv("../../../studies/PhylogeneticTree/resources/17_pca.phylogeny_new2.csv", row.names = 1)

#a.pca.scores <- read.csv("pca.phylogeny_new.csv", row.names = 1)

# Table gathering all variables to run RDA

# The code to run the RDA is simple. However, I highly recommend Borcard et al. (2011) for details on the implementation and interpretation of RDA models and the objects created by vegan. 
# RDA runs relatively quickly on most data sets, however on a very large data set it can take 15-20 minutes, depending on the computer.

Variables <- data.frame(lifespan, a.pca.scores, pred, sel.mem) 

library(vegan)

# 4. Variance partitioning, with simple (RDA)

### Contribution of phylogeny - 3 PCoAs are used to model phylogeny 
rda.trait.alsQ <- rda(formula = gen ~ PC1 + PC2 + PC3, data = Variables)#
rda.trait.alsQ

### Contribution of space
rda.trait.sp <- rda(formula = gen ~ MEM1 +  MEM2 + MEM3 + MEM4, data = Variables)#
rda.trait.sp

### Contribution of all environmental variables
rda.trait.env <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P, data = Variables) 
rda.trait.env

aovrda.trait.env <- anova(rda.trait.env)
aovrda.trait.env
summary(rda.trait.env)

### Contribution of lifespan

rda.trait.ls <- rda(formula = gen ~ ls, data = Variables)#
rda.trait.ls


# Variance partitioning, with partial RDA (pRDA): identifying unique contribution of different factors (account for covariates)

# Modified from: "RDA applications in landscape genomics" "Thibaut Capblancq & Brenna Forester"

# I decomposed the unique contributions of climate, phylogehy, space (spatial structure with dbMEMs) and life history 
# I used four sets of variables: 
# 1 the six selected bioclimate variables (‘pred’); 
# 2 three proxies of phylogeny (PCoA scores along the first three axes of a genetic PCA conducted on the 38 accessions;  
# 3 the significant spatial variables (space MEM1-MEM4) to characterize geographic variation; and
# 4 life history (categorization of accessions into annuals and perennials) as described by Bothmer et al., 1995.  

#Variables[1:5,]#cehcking first 5 rows
#dim(Variables)

## Full model

pRDAfull <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3 + ls, data = Variables)# all climate variables together with space, life history and phylogeny
#pRDAfull <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + PC1 + PC2 + PC3 + ls, data = Variables)# all climate variables together with life history and phylogeny
RsquareAdj(pRDAfull)
aovpRDAfull <- anova(pRDAfull)
aovpRDAfull
summary(pRDAfull)


## Pure climate model
pRDAclim <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(MEM1 + MEM2 + MEM3 + MEM4 + PC1 + PC2 + PC3 + ls),  Variables)# accounted for space, lifespan and phylogeny
RsquareAdj(pRDAclim)
aovpRDAclim <- anova(pRDAclim)
aovpRDAclim
summary(pRDAclim)


# climate controlled for phylogeny alone
pRDAclim2 <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(PC1 + PC2 + PC3),  Variables)#accounted for phylogeny
RsquareAdj(pRDAclim2)
aovpRDAclim2 <- anova(pRDAclim2)
aovpRDAclim2
summary(pRDAclim2)


# climate controlled for phylogeny and life history
pRDAclim3 <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(PC1 + PC2 + PC3 + ls),  Variables)#accounted for phylogeny and life history
RsquareAdj(pRDAclim3)
aovpRDAclim3 <- anova(pRDAclim3)
aovpRDAclim3
summary(pRDAclim3)


# Pure phylogeny
#pRDAstruct <- rda(formula = gen ~ PC1 + PC2 + PC3 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + MEM1 + MEM2 + MEM3 + MEM4 + ls),  Variables)#accounted for environment, lifespan and space
pRDAstruct <- rda(formula = gen ~ PC1 + PC2 + PC3 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  Variables)# accounted for only climatic variables
RsquareAdj(pRDAstruct)
aovpRDAstruct <- anova(pRDAstruct)
aovpRDAstruct
summary(pRDAstruct)


##Pure geography model 
pRDAgeog <- rda(formula = gen ~ MEM1 + MEM2 + MEM3 + MEM4 + Condition(Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + PC1 + PC2 + PC3 + ls),  Variables) #accounted for environment, lifespan and phylogeny
RsquareAdj(pRDAgeog)
aovpRDAgeog <- anova(pRDAgeog)
aovpRDAgeog
summary(pRDAgeog)


#Pure lifespan
#pRDAls <- rda(formula = gen ~ ls + Condition(PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + MEM1 + MEM2 + MEM3 + MEM4),  Variables) #accounted for environment, space and phylogeny
pRDAls <- rda(formula = gen ~ ls + Condition(PC1 + PC2 + PC3 + Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P),  Variables) #accounted for environment, and phylogeny
RsquareAdj(pRDAls)
aovpRDAls <- anova(pRDAls)
aovpRDAls
summary(pRDAls)


# now, I will focus on variation explained by environment variables combined after accounting for phylogeny alone. I will rename the object for convenience 
# I will explore how environmental variables drive trait variation, and in turn life history variation through trait-environment associations
# I dropped space in subsequent analysis - environment explained higher and significant proportion of trait variation than space  
mp.rda <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P + Condition(PC1 + PC2 + PC3),  Variables) 
mp.rda 

# First, note that we will have as many constrained (“RDA”) axes as we have predictors in the model. 
# All residual variance is then modeled by PCA (the unconstrained “PC” axes). 
# The proportion of the variance explained by the environmental predictors is given under the “Proportion” column for “Constrained”; this is equivalent to the R2 of a multiple regression. 
# Just like in multiple regression, this R2 will be biased and should be adjusted based on the number of predictors. 
# We can calculate the adjusted R2 using:
  
RsquareAdj(mp.rda)

summary(eigenvals(mp.rda, model = "constrained"))
screeplot(mp.rda, main="Eigenvalues of constrained axes all isolates") # Here, you can see that the first three constrained axes explain most of the variance. The screeplot provides an informal (and quick) way to determine how many constrained axes to include when we search for candidate traits (below). We could start by investigating RDA axes that explain the most variance (excluding those after the “drop off” point in the screeplot)

# Now I will check my RDA model for significance using formal tests. 
# We can assess both the full model and each constrained axis using F-statistics (Legendre et al, 2010). 
# The null hypothesis is that no linear relationship exists between the traits data and the environmental predictors. 
# See ?anova.cca for more details and options.


library(doParallel)
detectCores()#4
detectCores(logical = F)#4

Sys.getenv("MC_CORES") 
Sys.setenv("MC_CORES"=4L) 
options("mc.cores") 

library(parallel)
options("mc.cores"=4L) 
options("mc.cores") 

signif.full <- anova.cca(mp.rda, parallel=getOption("mc.cores")) # default is permutation=999
signif.full

# The full model is significant, but that doesn’t tell me much. I'll check each constrained axis for significance using the code below. For this test, each constrained axis is tested using all previous constrained axes as conditions. See ?anova.cca and Legendre et al. (2010) for details. The purpose here is to determine which constrained axes we should investigate for candidate trait.

# This analysis can be time intensive (taking up to a few hours for big datasets). 
# the first constrained axis is significant (p-value = 0.025*). This corresponds with our evaluation of the screeplot above.

signif.axis <- anova.cca(mp.rda, by="axis", parallel=getOption("mc.cores")) # only RDA1 axis is significant (0.021*)
signif.axis


# Finally, vegan has a simple function for checking Variance Inflation Factors for the predictor variables used in the model:
vif.cca(mp.rda)

# All values are below 10, and most are below 5, which indicates that multicollinearity among these predictors shouldn’t be a problem for the model.


#Plot the RDA
# We’ll start with simple triplots from vegan. Here we’ll use scaling=3 (also known as “symmetrical scaling”) for the ordination plots. This scales the traits and individual scores by the square root of the eigenvalues. See Borcard et al. (2011) or the vegan help for more information on scaling in RDA plots.

pdf(file = "../dataset/Fig5e.pdf", height = 10, width = 12)
plot(mp.rda, scaling=3)          # default is axes 1 and 2 
dev.off()

#pdf(file = "2021-2023_pheno_env_rda_plot_1_3_new_conditioned_on_phylogeny_lifeHistory.pdf", height = 10, width = 12)
plot(mp.rda, choices = c(1, 3), scaling=3)  # axes 1 and 3 
#dev.off()


# Here, the traits are in red (in the center of each plot), and the individuals are the black circles. The blue vectors are the environmental predictors. The relative arrangement of these items in the ordination space reflects their relationship with the ordination axes, which are linear combinations of the predictor variables.

# Let’s make some more informative plots. I will color the individual points based on their ecotype, which we can find in the env data set.


#Variables[, 2] <- as.factor(Variables[, 2]) # ecology
Variables[, 1] <- as.factor(Variables[, 1]) # life history
#levels(Variables$ecotype) # for ecology
levels(Variables$ls) # for life history
#cluster <- Variables$ecotype
cluster <- Variables$ls
library(scales)
library(RColorBrewer)

#ord.col5.lev <- c("#99d8c9", "#ff7f00","#fff7bc", "#FEE0D2", "#9ECAE1") # ecology
ord.col5.lev <- c("#5ab4ac", "#d8b365") # life history
show_col(ord.col5.lev)
bg <- ord.col5.lev


# This time, I will set the plots up and add each component in separately:
  
# axes 1 & 2
#pdf(file="2021-2023_RDA_clim_cond_sc3_10x8_1_2_new_conditioned_on_phylogeny_lifeHistory.pdf", width =10, height = 8)
pdf(file="../dataset/Fig5c.pdf", width =10, height = 8)
plot(mp.rda, type="n", scaling=3)
points(mp.rda, display="species", pch=20, cex=0.7, col="gray32", scaling=3)           # the traits
points(mp.rda, display="sites", pch=21, cex=1.3, col="black", scaling=3, bg=bg[cluster]) # the accessions
text(mp.rda, scaling=3, display="bp", col="black", cex=1, lwd=2)                           # the predictors
legend("topleft", legend=levels(cluster), bty="n", col="black", pch=21, cex=0.6, pt.bg=bg)
dev.off()

# axes 1 & 3
#pdf(file="2021-2023_RDA_clim_cond_sc3_10x8_1_3_new_conditioned_on_phylogeny_lifeHistory.pdf", width =10, height = 8)
plot(mp.rda, type="n", scaling=3, choices=c(1,3))
points(mp.rda, display="species", pch=20, cex=0.7, col="gray32", scaling=3, choices=c(1,3))
points(mp.rda, display="sites", pch=21, cex=1.3, col="black", scaling=3, bg=bg[cluster], choices=c(1,3)) # the accessions
text(mp.rda, scaling=3, display="bp", col="black", cex=1, choices=c(1,3))                           # the predictors
legend("bottomright", legend=levels(cluster), bty="n", col="gray32", pch=21, cex=0.6, pt.bg=bg)
#dev.off()

# RDA plot conditioned on phylogeny

vec_col = scales::alpha("blue",0.6)
#ord.col5.lev2 <- c("#99d8c9","#ff7f00", "#fff7bc", "#FEE0D2", "#9ECAE1") # ecology
ord.col5.lev2 <- c("#5ab4ac", "#d8b365") # life history
show_col(ord.col5.lev2)
bg2 <- ord.col5.lev2

#pchh <- c(0, 1, 2, 5, 6) # ecology
pchh <- c(1, 2) # life history

perc <- round(100*(summary(mp.rda)$cont$importance[2, 1:2]), 2)
# help: https://stackoverflow.com/questions/75315088/rda-triplot-in-r-plot-only-numeric-explanatory-variables-as-arrows-factors-as

#pdf(file = "2021-2023_RDA_clim_cond_popstr_scores_10X8_grayadmx_1_2_new_conditioned_on_phylogeny_lifeHistory.pdf", width = 10, height = 8)
par(mar=c(6,6,6,6))
plot(scores(mp.rda, display='wa'), type="none", scaling=1, cex.axis=1.2, cex.lab=1.2, xlab = paste0("RDA1 (", perc[1], "%)"), ylab = paste0("RDA2 (", perc[2], "%)"),las=1)
#points(scores(mp.rda, display='wa'), display="sites", pch = pchh[as.numeric(as.factor(Variables$ecotype))], cex=1.3, col="black", bg=bg2[cluster], scaling=1)
points(scores(mp.rda, display='wa'), display="sites", pch = pchh[as.numeric(as.factor(Variables$ls))], cex=1.3, col="black", bg=bg2[cluster], scaling=1)

abline(0,0, lty=2, col="gray50")
abline(v=0, lty=2, col="gray50")
vectors <- scores(mp.rda, display='bp')

text(mp.rda, scaling=1, display="bp", col="black", cex=1, lwd=2)#here scaling 2 bc we want the original vectors, and climatic axes will be made based on those scores  
axis(side=3, at = c(-8,-4, -1 ,0, 1, 4, 8), labels = c(-6.0, -3.0,-1.0, 0,  1.0, 3.0, 6.0) , cex.axis=1.2, col=vec_col, col.ticks=vec_col,col.axis=vec_col)
mtext('Clim Correlation RDA1', side=3, cex=1.2, adj=0.55, padj=-3.7, col=vec_col, font=1)

axis(side=4, at = c(-8,-4, -1,0, 1, 2, 8), labels = c(-6.0, -3.0, -1.0, 0,  1.0, 3.0, 6.0), cex.axis=1.2, las=1,col=vec_col, col.ticks=vec_col,col.axis=vec_col)
mtext('Clim Correlation RDA2', side=4, cex=1.2, adj=0.55, padj=5.5, col=vec_col,font=1)
#dev.off()


# plotting environmental variables, accessions, and traits alone - conditioned on phylogeny
# Packages
#library('readxl')
library(vegan)
library(ggplot2)
library(ggpmisc)
library(ggpointdensity)
library(ggrepel)
library(ggpubr)

summary_rda <- summary(mp.rda)
#vif.cca(trait.rda)


# Extract RDA components
Importance_RDA <- summary_rda$cont$importance
Importance_RDA <- round(Importance_RDA, 4)
#write.csv(Importance_RDA, "file= summary_rda_env_cond_phylogeny.csv")

plot_coordinates <- as.data.frame(summary_rda$sites)
trait_coordinates <- as.data.frame(summary_rda$species)
env_coordinates <- as.data.frame(summary_rda$biplot)
#write.csv(trait_coordinates, "Table_xy.csv")

trait_coordinates$varname <- c("GrnL", "GrnW", "GrnLW", "GrnCir", "GrnA", "TGW",
                               "FLA", "FLL", "FLW", "SLA", "HGT",
                               "FN", "SPL", "DTF", "SbDW", "CdB",
                               "SbHar", "RbHar", "HI", "GrnN", "GrnC",
                               "GrnCN", "FLN", "FLC", "FLCN")


env_coordinates$varname <- c("Bio3_T", "Bio4_T", "Bio8_T",
                             "Bio9_T", "Bio17_P", "Bio19_P")


# Plot RDA
# Axis 1 vs. Axis 2
#pdf(file = "2021-2023_RDA_clim_cond_phylogeny_10X8_grayadmx_1_2_new_conditioned_on_phylogeny_lifeHistory.pdf", width = 10, height = 8)
(RDA12 <- ggplot(data = plot_coordinates, mapping = aes(x = RDA1, y = RDA2)) + 
   geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
   geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed")  +
   
   geom_pointdensity(size = 0.1) +
   scale_colour_continuous(low = "gray90", high = "gray19") +
   
   ##### bioclimatic variable #####    
 geom_segment(data = env_coordinates[1:6,], mapping=aes(x=0, y=0, xend=1.5*RDA1, yend=1.5*RDA2),
              arrow = arrow(type = "open", length = unit(0.01, "npc")),
              size=0.5, color="black", linetype = 1) + #firebrick3
   #geom_text_repel()
   geom_text_repel(
     data = env_coordinates[1:6,], aes(label=varname, x = 1.5*RDA1, y = 1.5*RDA2),
     color="black", size = 4.5) + #firebrick3
   
   
 geom_segment(data = trait_coordinates, mapping=aes(x=0, y=0, xend= 1.5*RDA1, yend=1.5*RDA2),
              arrow = arrow(type = "closed", length = unit(0.01, "npc")), #closed
              size=0.5, color="royalblue3", linetype = 2) +
   geom_text_repel(data = trait_coordinates, aes(x = 1.5*RDA1, y = 1.5*RDA2, label = varname),
                   parse = TRUE, size = 4.5, color = "royalblue3") +
   
   theme_bw() + theme(panel.grid.major=element_line(colour=NA), panel.grid.minor = element_blank(), legend.position="none") + 
   
   theme(plot.title = element_text(size=14,face="bold"),
         axis.text=element_text(size=12),
         axis.title=element_text(size=12,face="bold"))+
   xlab(paste('RDA1 (', Importance_RDA[2,1]*100, '%)', sep ='')) +
   ylab(paste('RDA2 (', Importance_RDA[2,2]*100, '%)', sep ='')) +
   xlim(-1, 1.5) +
   ylim(-1, 1)
)

#dev.off()

# RDA not conditioned 

mp.rda.uncond.ld <- rda(formula = gen ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P,  Variables) 
mp.rda.uncond.ld

RsquareAdj(mp.rda.uncond.ld)

summary(eigenvals(mp.rda.uncond.ld, model = "constrained"))
screeplot(mp.rda.uncond.ld, main="Eigenvalues of constrained axes all isolates")

signif.full.unc <- anova.cca(mp.rda.uncond.ld, parallel=getOption("mc.cores")) # default is permutation=999
signif.full.unc


signif.axis.unc <- anova.cca(mp.rda.uncond.ld, by="axis", parallel=getOption("mc.cores")) # RDA1 is significant (0.002**)
signif.axis.unc

# RDA plot not conditioned

pdf(file = "../dataset/Fig5d.pdf", height = 10, width = 12)
plot(mp.rda.uncond.ld, scaling=3)          # default is axes 1 and 2 #own
dev.off()


# axes 1 & 2

#pdf(file = "2021-2023_RDA_clim_uncond_sc3_txt2_new.pdf", width =10, height = 8)
pdf(file = "../dataset/Fig5b.pdf", width =10, height = 8)
plot(mp.rda.uncond.ld, type="n", scaling=3)
points(mp.rda, display="species", pch=20, cex=0.7, col="gray32", scaling=3)           # the traits
points(mp.rda.uncond.ld, display="sites", pch=21, cex=1.3, col="black", scaling=3, bg=bg[cluster]) # the accessions
text(mp.rda.uncond.ld, scaling=2, display="bp", col="black", cex=1, lwd=2)                           # the predictors
legend("topleft", legend=levels(cluster), bty="n", col="black", pch=21, cex=0.6, pt.bg=bg)
dev.off()


vec_col = scales::alpha("blue",0.6)
#ord.col5.lev2 <- c("#99d8c9","#ff7f00", "#fff7bc", "#FEE0D2", "#9ECAE1") # ecology
ord.col5.lev2 <- c("#5ab4ac", "#d8b365") # life history
show_col(ord.col5.lev2)
bg2 <- ord.col5.lev2

#pchh <- c(0, 1, 2, 5, 6) # ecology
pchh <- c(1, 2) # life history
perc <- round(100*(summary(mp.rda.uncond.ld)$cont$importance[2, 1:2]), 2)

#pdf(file = "2021-2023_RDA_clim_uncond_scores_10x8_grayadmx_new.pdf", width = 10, height = 8)
par(mar=c(6,6,6,6))
plot(scores(mp.rda.uncond.ld, display='wa'), type="none", scaling=1, cex.axis=1.2, cex.lab=1.2, xlab = paste0("RDA1 (", perc[1], "%)"), ylab = paste0("RDA2 (", perc[2], "%)"),las=1)
#points(scores(mp.rda.uncond.ld, display='wa'), display="sites", pch = pchh[as.numeric(as.factor(Variables$ecotype))], cex=1.3, col="black", bg=bg2[cluster], scaling=1)
points(scores(mp.rda.uncond.ld, display='wa'), display="sites", pch = pchh[as.numeric(as.factor(Variables$ls))], cex=1.3, col="black", bg=bg2[cluster], scaling=1)


abline(0,0, lty=2, col="gray50")
abline(v=0, lty=2, col="gray50")
vectors <- scores(mp.rda.uncond.ld, display='bp')
text(mp.rda.uncond.ld, scaling=1, display="bp", col="black", cex=1, lwd=2)  #, labels =NULL
axis(side=3, at = c(-8,-4, -1 ,0, 1, 4, 8), labels = c(-8.0, -4.0,-1.0, 0,  1.0, 4.0, 8.0), cex.axis=1.2, col=vec_col, col.ticks=vec_col,col.axis=vec_col)
mtext('Clim Correlation RDA1', side=3, cex=1.2, adj=0.65, padj=-3.7, col=vec_col, font=1)
axis(side=4, at = c(-8,-4, -1 ,0, 1, 4, 8), labels = c(-8.0, -4.0,-1.0, 0,  1.0, 4.0, 8.0) , cex.axis=1.2, las=1,col=vec_col, col.ticks=vec_col,col.axis=vec_col)
mtext('Clim Correlation RDA2', side=4, cex=1.2, padj=4, col=vec_col,font=1)
#dev.off()

#plotting environmental variables, accessions, and traits alone - not conditioned on phylogeny

summary_rda <- summary(mp.rda.uncond.ld)
vif.cca(mp.rda.uncond.ld)

# Extract RDA components
Importance_RDA <- summary_rda$cont$importance
Importance_RDA <- round(Importance_RDA, 4)
#write.csv(Importance_RDA, "rda_summary_env_uncond.csv")

plot_coordinates <- as.data.frame(summary_rda$sites)
trait_coordinates <- as.data.frame(summary_rda$species)
env_coordinates <- as.data.frame(summary_rda$biplot)
#write.csv(trait_coordinates, "Table_xy_2.csv")

trait_coordinates$varname <- c("GrnL", "GrnW", "GrnLW", "GrnCir", "GrnA", "TGW",
                               "FLA", "FLL", "FLW", "SLA", "HGT",
                               "FN", "SPL", "DTF", "SbDW", "CdB",
                               "SbHar", "RbHar", "HI", "GrnN", "GrnC",
                               "GrnCN", "FLN", "FLC", "FLCN")


env_coordinates$varname <- c("Bio3_T", "Bio4_T", "Bio8_T",
                             "Bio9_T", "Bio17_P", "Bio19_P")


# Plot RDA
# Axis 1 vs. Axis 2 
#pdf(file = "2021-2023_RDA_clim_unconditioned_10X8_grayadmx_1_2_new.pdf", width = 10, height = 8)#41 acc
(RDA12 <- ggplot(data = plot_coordinates, mapping = aes(x = RDA1, y = RDA2)) + 
    geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
    geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed")  +
    
    geom_pointdensity(size = 0.1) +
    scale_colour_continuous(low = "gray90", high = "gray19") +
    
    ##### bioclimatic variable #####    
  geom_segment(data = env_coordinates[1:6,], mapping=aes(x=0, y=0, xend=1.5*RDA1, yend=1.5*RDA2),
               arrow = arrow(type = "open", length = unit(0.01, "npc")),
               size=0.5, color="black", linetype = 1) + #firebrick3
    #geom_text_repel()
    geom_text_repel(
      data = env_coordinates[1:6,], aes(label=varname, x = 1.5*RDA1, y = 1.5*RDA2),
      color="black", size = 4.5) + #firebrick3
    
  geom_segment(data = trait_coordinates, mapping=aes(x=0, y=0, xend= 1.5*RDA1, yend=1.5*RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")), #closed
               size=0.5, color="royalblue3", linetype = 2) +
    geom_text_repel(data = trait_coordinates, aes(x = 1.5*RDA1, y = 1.5*RDA2, label = varname),
                    parse = TRUE, size = 4.5, color = "royalblue3") +
    
    theme_bw() + theme(panel.grid.major=element_line(colour=NA), panel.grid.minor = element_blank(), legend.position="none") + 
    
    theme(plot.title = element_text(size=14,face="bold"),
          axis.text=element_text(size=12),
          axis.title=element_text(size=12,face="bold"))+
    xlab(paste('RDA1 (', Importance_RDA[2,1]*100, '%)', sep ='')) +
    ylab(paste('RDA2 (', Importance_RDA[2,2]*100, '%)', sep ='')) +
    xlim(-2, 1.5) +
    ylim(-2, 1)
)

#dev.off()


#Identify candidate traits putatively involved in local adaptation

library(pegas)
library(ggplot2)
library(raster)
#library(rgdal)
#library(LEA)
library(RColorBrewer)
library(ggpubr)
#library(qvalue)
library(robust)
#library(WMDB)
#library(ggVennDiagram)
library(cowplot)
library(corrplot)
#library(rgeos)
#library(bigutilsr)
library(vegan)


# Identify candidate SNPs involved in local adaptation
# I will use the loadings of the traits in the ordination space to determine which traits are candidates for local adaptation. 
# The trait loadings are stored as species in the RDA object. I’ll extract the trait loadings from the first significant constrained axes:
  
load.rda <- vegan::scores(mp.rda, choices = 1:4, display = "species") #shows traits and their rda scores 
load.rda

#write.csv(load.rda, file = "trait_scores_versus_rda1_6_pc1_25_cond_phylogeny.csv")#


#use when needed
#load.rda <- scores(mp.rda, choices=c(1:4), display="bp")  #shows environments scores and their rda scores
#load.rda

#write.csv(load.rda, file = "environment_scores_versus_rda1_6_cond_phylogeny.csv")#


#use when needed
#load.rda <- scores(mp.rda, choices=c(1:4), display="wa")  #shows accessions and their rda scores
#load.rda

#use when needed
#load.rda <- scores(mp.rda, choices=c(1:4), display="all")  #shows all types of scores
#load.rda

#write.csv(load.rda, "trait_loading_scores_first_3_constr_axis_cond_new.csv")#for trait loadings

#If we look at histograms of the loadings on each RDA axis, we can see their (relatively normal) distributions. Traits loading at the center of the distribution are not showing a relationship with the environmental predictors; those loading in the tails are, and are more likely to be under selection as a function of those predictors (or some other predictor correlated with them).

hist(load.rda[,1], main="Loadings on RDA1")
hist(load.rda[,2], main="Loadings on RDA2")
hist(load.rda[,3], main="Loadings on RDA3")


# I’ve written a simple function (adopted from Chang et al., 2022) to identify traits that load in the tails of these distributions. I’ll start with a 2 standard deviation cutoff (two-tailed p-value = 0.0027). As with all cutoffs, this can be modified to reflect the goals of the analysis and our tolerance for true positives vs. false positives. For example, if you needed to be very conservative and only identify those trait under very strong selection (i.e., minimize false positive rates), you could increase the number of standard deviations to 3.5 (two-tailed p-value = 0.0005). This would also increase the false negative rate. If you were less concerned with false positives, and more concerned with identifying as many potential candidate trait as possible (including those that may be under weaker selection), you might choose a 2.5 standard deviation cutoff (two-tailed p-value = 0.012).

#I define the function here as outliers, where x is the vector of loadings and z is the number of standard deviations to use:

outliers <- function(x,z){
  lims <- mean(x) + c(-1, 1) * z * sd(x)     # find loadings +/-z sd from mean loading     
  x[x < lims[1] | x > lims[2]]               # locus names in these tails
}


# Checking normality on axis distribution 

#install.packages("ggpubr")
library("dplyr")
library("ggpubr")

ggdensity(load.rda[,1],
          main = "Density plot of loadings on RDA1",
          xlab = "Loadings on RDA1")
ggqqplot(load.rda[,1])


ggdensity(load.rda[,2],
          main = "Density plot of loadings on RDA2",
          xlab = "Loadings on RDA2")
ggqqplot(load.rda[,2])

ggdensity(load.rda[,3],
          main = "Density plot of loadings on RDA3",
          xlab = "Loadings on RDA3")
ggqqplot(load.rda[,3])



# Now let’s apply it to each significant constrained axis:
# Outliers in RDA conditioned to phylogeny
  
#with threshold
cand1 <- outliers(load.rda[,1],1.8) #used two standard deviation from the mean. not so strict
cand2 <- outliers(load.rda[,2],1.8) 
cand3 <- outliers(load.rda[,3],1.8) 


length(cand1) #1 with 1.8 sd  
length(cand2) #1 with 1.8 sd  
length(cand3) #1 with 1.8 sd  

#with threshold
ncand <- length(cand1) + length(cand2) + length(cand3)
ncand #3 


#Next, I’ll organize our results by making one data frame with the axis, trait name, loading, & correlation with each predictor:

cand1 <- cbind.data.frame(rep(1,times=length(cand1)), names(cand1), unname(cand1))
cand2 <- cbind.data.frame(rep(2,times=length(cand2)), names(cand2), unname(cand2))
cand3 <- cbind.data.frame(rep(3,times=length(cand3)), names(cand3), unname(cand3))


#with strict threshold
colnames(cand1) <- colnames(cand2) <- colnames(cand3) <- c("axis","snp","loading")
cand <- rbind(cand1, cand2, cand3)
cand$snp <- as.character(cand$snp)


# I will add in the correlations of each candidate trait with the six environmental predictors:

foo <- matrix(nrow=(ncand), ncol=6)  # 6 columns for 6 predictors
colnames(foo) <- c("Bio3_T ", "Bio4_T", "Bio8_T", "Bio9_T", "Bio17_P", "Bio19_P")
for (i in 1:length(cand$snp)) {
  nam <- cand[i,2]
  snp.gen <- gen[,nam]
  foo[i,] <- apply(pred,2,function(x) cor(x,snp.gen))
}

cand <- cbind.data.frame(cand,foo)  
head(cand)


#Investigate the candidates
#Looking for duplicate detections

length(cand$snp[duplicated(cand$snp)])  # 0 duplicate detection 


foo <- cbind(cand$axis, duplicated(cand$snp)) 
table(foo[foo[,1]==1,2]) # no duplicates on axis 1
## 
##   
## 
table(foo[foo[,1]==2,2]) #  0 duplicate on axis 2
## 
##  0   
## 
table(foo[foo[,1]==3,2]) # 0 duplicate on axis 3
## 
##  0 
cand <- cand[!duplicated(cand$snp),] # remove duplicate detections if true
cand
#write.csv(cand, "2021-2023_outliersRDAcond_2sd_new.csv")

#Next, we’ll see which of the predictors each candidate trait is most strongly correlated with:

for (i in 1:length(cand$snp)) {
  bar <- cand[i,]
  cand[i,10] <- names(which.max(abs(bar[4:9]))) # gives the variable       
  cand[i,11] <- max(abs(bar[4:9]))              # gives the correlation    
}

colnames(cand)[10] <- "predictor"  
colnames(cand)[11] <- "correlation" 


table(cand$predictor) 

#write.csv(cand, "2021-2023_outliersRDAcond_2sd_cor_new_conditioned_on_phylogeny.csv")


#Based on the strongest correlations, most traits are associated with two temperature (temperature of the driest quarter with precipitation of the coldest quarter accounting for the second highest. 

#Note that, in some cases, correlations may be strong for multiple variables (depending on collinearity among predictors). It may be useful to consider how candidate traits are correlated with multiple predictors. We could, for example, look at the cand object and investigate correlations with predictors other than the predictor with the highest correlation coefficient. However, for this analysis I focused on the strongest correlations of each trait with one predictor.

#Plot the traits
#Let’s look at RDA plots again, but this time focus in on the traits in the ordination space. I’ll color code the traits based on the predictor variable that they are most strongly correlated with. There is a lot of code to set this up, which you can mostly ignore.


sel <- cand$snp
cand[, 2] <- as.factor(cand[, 2])
levels(cand$snp)


env <- cand$predictor
env[env=="Bio3_T"] <- '#1f78b4'
env[env=="Bio4_T"] <- '#a6cee3'
env[env=="Bio8_T"] <- '#6a3d9a'
env[env=="Bio9_T"] <- '#e31a1c'
env[env=="Bio17_P"] <- '#33a02c'
env[env=="Bio19_P"] <- '#ffff33'



# color by predictor:
col.pred <- rownames(mp.rda$CCA$v) # pull the trait names

for (i in 1:length(sel)) {           # color code candidate traits
  foo <- match(sel[i],col.pred)
  col.pred[foo] <- env[i]
}


#col.pred[grep("dth.ar",col.pred)] <- '#f1eef6' # candidate traits
#col.pred[grep("fn",col.pred)] <- '#f1eef6' #candidate traits
#col.pred[grep("fl.n",col.pred)] <- '#f1eef6' # candidate traits


col.pred[grep("lw",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("hi",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("hgt",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("grn.n",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("sb.har",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("seed.area",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("seed.width",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("seed.length",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("seed.circ",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("seed.lwr",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("tgw",col.pred)] <- '#f1eef6' # candidate traits
col.pred[grep("fl.c",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("grn.cnr",col.pred)] <- '#f1eef6' # candidate traits
col.pred[grep("fl.cnr",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("grn.c",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("fla",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("ll",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("sla",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("spl",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("sb.dw",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("cd.base",col.pred)] <- '#f1eef6' # non-candidate traits
col.pred[grep("rb.har",col.pred)] <- '#f1eef6' # non-candidate traits


empty <- col.pred
empty[grep("#f1eef6",empty)] <- rgb(0,1,0, alpha=0) # transparent
empty.outline <- ifelse(empty=="#00FF0000","#00FF0000","gray32")
bg <- c('#1f78b4','#a6cee3','#6a3d9a','#e31a1c','#33a02c','#ffff33')


#Now I am ready to plot the traits:

# axes 1 & 2

#pdf(file = "2021-2023_RDA_trait_env_assoc_cond_10x8_1_2_new.pdf", width = 10, height = 8)
#plot(mp.rda, type="n", scaling=3, xlim=c(-10,10), ylim=c(-4,6))#chek x and y lim in order not to exclude traits in plot (first plot without limits)
plot(mp.rda, type="n", scaling=3)#chek x and y lim in order not to exclude traits in plot (first plot without limits)
points(mp.rda, display="species", pch=21, cex=1, col="gray32", bg=col.pred, scaling=3)
points(mp.rda, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3)
text(mp.rda, scaling=3, display="bp", col="#0868ac", cex=1)
legend("bottomright", legend=c("Bio3_T", "Bio4_T", "Bio8_T", "Bio9_T", "Bio17_P", "Bio19_P"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)
#dev.off()

# axes 1 & 3
#pdf(file = "2021-2023_RDA_trait_env_assoc_cond_10x8_1_3_new.pdf", width = 10, height = 8)
#plot(mp.rda, type="n", scaling=3, xlim=c(-10,8), ylim=c(-4,3), choices=c(1,3))
plot(mp.rda, type="n", scaling=3, choices=c(1,3))
points(mp.rda, display="species", pch=21, cex=1, col="gray32", bg=col.pred, scaling=3, choices=c(1,3))
points(mp.rda, display="species", pch=21, cex=1, col=empty.outline, bg=empty, scaling=3, choices=c(1,3))
text(mp.rda, scaling=3, display="bp", col="#0868ac", cex=1, choices=c(1,3))
legend("bottomright", legend=c("Bio3_T", "Bio4_T", "Bio8_T", "Bio9_T", "Bio17_P.", "Bio19_P"), bty="n", col="gray32", pch=21, cex=1, pt.bg=bg)
#dev.off()



#Identify candidate traits with unconditoned RDA

load.rda.unc <- vegan::scores(mp.rda.uncond.ld, choices=c(1:3), display="species")  # Species (traits) scores for the first three constrained axes
load.rda.unc <- vegan::scores(mp.rda.uncond.ld, choices=c(1:4), display="species")  # Species (traits) scores for the first four constrained axes
load.rda.unc

#use when needed
#load.rda.unc <- scores(mp.rda.uncond.ld, choices=c(1:4), display="bp")  # Predictors (environment) scores for the first four constrained axes
#load.rda.unc

#write.csv(load.rda.unc, file = "correlation_of_env_with_fitted_site_scores_uncon_4rda_axes_new.csv")

hist(load.rda.unc[,1], main="Loadings on RDA1")
hist(load.rda.unc[,2], main="Loadings on RDA2")
hist(load.rda.unc[,3], main="Loadings on RDA3")

cand1u <- outliers(load.rda.unc[,1],1.8) # 1 with 1.8sd in rda1 axes for unconditioned RDA
cand2u <- outliers(load.rda.unc[,2],1.8) # 1 with 1.8sd, 
cand3u <- outliers(load.rda.unc[,3],1.8) # 1 with 1.8sd


length(cand1u) #1
length(cand2u) #1
length(cand3u) #2

ncandu <- length(cand1u) + length(cand2u) + length(cand3u)

cand1u <- cbind.data.frame(rep(1,times=length(cand1u)), names(cand1u), unname(cand1u))
cand2u <- cbind.data.frame(rep(2,times=length(cand2u)), names(cand2u), unname(cand2u))
cand3u <- cbind.data.frame(rep(3,times=length(cand3u)), names(cand3u), unname(cand3u))


colnames(cand1u) <- colnames(cand2u) <- colnames(cand3u) <- c("axis","snp","loading")

candu <- rbind(cand1u, cand2u, cand3u)
candu$snp <- as.character(candu$snp)

#Let’s add in the correlations of each candidate trait with the eight environmental predictors:

foo <- matrix(nrow=(ncandu), ncol=6)  # 6 columns for 6 predictors
colnames(foo) <- c("Bio3_T", "Bio4_T", "Bio8_T", "Bio9_T", "Bio17_P", "Bio19_P")
for (i in 1:length(candu$snp)) {
  nam <- candu[i,2]
  snp.gen <- gen.imp[,nam]
  foo[i,] <- apply(pred,2,function(x) cor(x,snp.gen))
}


candu <- cbind.data.frame(candu,foo)  
head(candu)

length(candu$snp[duplicated(candu$snp)])  # 1 duplicate detection

candu <- candu[!duplicated(candu$snp),] # remove duplicate detections
candu

#write.csv(candu, "2021-2023_outliersRDAuncond_2sd_new_conditioned_on_phylogeny.csv")

for (i in 1:length(candu$snp)) {
  bar <- candu[i,]
  candu[i,10] <- names(which.max(abs(bar[4:9]))) # gives the variable #own
  candu[i,11] <- max(abs(bar[4:9]))              # gives the correlation
}

colnames(candu)[10] <- "predictor"
colnames(candu)[11] <- "correlation"

table(candu$predictor) 

#write.csv(candu, "2021-2023_outliersRDAuncond_2sd_cor_new_unconditioned.csv")

#locus_scores <- scores(mp.rda, choices=c(1:2), display="species", scaling="species") # vegan references "species", here these are the loci
locus_scores <- vegan::scores(mp.rda, choices=c(1:2), display="species", scaling="species") # vegan references "species", here these are the loci


head(locus_scores)
head(cand)


###############################################################################################################
###############################################################################################################
###############################################################################################################
###############################################################################################################
###############################################################################################################


# ALTERNATIVE APPROACH FOR RDA 

# ================================
# RDA + Trait–Environment Correlations (FDR-corrected)
# ================================

# Load required packages
library(vegan)
library(tidyverse)
library(reshape2)

# -------------------------------
# Load and preprocess data
# -------------------------------
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02b_blup_estimates_all_25_traits_with_pcoa.csv") %>% 
  dplyr::select(accession, life_form, 
                fla, ll, lw, hgt, sb.dw, cd.base, sb.har, 
                sla, fl.n, fl.c, fl.cnr, dth.ar, fn, spl, rb.har, 
                grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
                seed.area, tgw, seed.circ, hi,
                Bio3_T, Bio4_T, Bio8_T, Bio9_T, Bio17_P, Bio19_P,
                PC1, PC2, PC3)


trait_cols <- 3:27
env_cols   <- 28:33
pc_cols    <- 34:36

traits <- dtaPheno_raw[, trait_cols]
env    <- dtaPheno_raw[, env_cols]
phylo_pcs <- dtaPheno_raw[, pc_cols]

# Combine environmental data with phylogenetic PCs
env_with_pcs <- cbind(env, phylo_pcs)

# Standardize variables
traits_scaled <- scale(traits)
env_scaled    <- scale(env_with_pcs)

# -------------------------------
# RDA (controlling for phylogeny)
# -------------------------------
rda_full <- rda(traits_scaled ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P +
                  Condition(PC1 + PC2 + PC3),
                data = as.data.frame(env_scaled))

# Permutation test
anova_rda <- anova.cca(rda_full, permutations = 5000)
print(anova_rda)

# Final RDA (focus on key predictors if desired)
#rda_final <- rda(traits_scaled ~ Bio8_T + Bio9_T +
#                  Condition(PC1 + PC2 + PC3),
#               data = as.data.frame(env_scaled))


#all predictors
# Final RDA using ALL environmental predictors
rda_final <- rda(traits_scaled ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P +
                   Condition(PC1 + PC2 + PC3),
                 data = as.data.frame(env_scaled))

# -------------------------------
# Extract variance explained
# -------------------------------
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# -------------------------------
# Identify candidate traits (±1.8 SD on RDA1)#exactly 2 returns no candidate
# -------------------------------
trait_loadings <- vegan::scores(rda_final, display = "species")
trait_df <- as.data.frame(trait_loadings)
trait_df$Trait <- rownames(trait_df)

mean_rda1 <- mean(trait_df$RDA1)
sd_rda1   <- sd(trait_df$RDA1)

candidate_traits_rda1 <- trait_df %>%
  filter(RDA1 > mean_rda1 + 1.8 * sd_rda1 |
           RDA1 < mean_rda1 - 1.8 * sd_rda1)

cat("Candidate Traits:\n")
print(candidate_traits_rda1$Trait)

# -------------------------------
# Trait–environment correlations
# -------------------------------

# Function to compute p-values
cor_pval <- function(x, y) {
  result <- matrix(NA, nrow = ncol(x), ncol = ncol(y),
                   dimnames = list(colnames(x), colnames(y)))
  for (i in 1:ncol(x)) {
    for (j in 1:ncol(y)) {
      result[i, j] <- cor.test(x[, i], y[, j], method = "pearson")$p.value
    }
  }
  return(result)
}

# Extract candidate trait values
candidate_trait_names <- candidate_traits_rda1$Trait
candidate_trait_values <- as.matrix(traits_scaled[, candidate_trait_names, drop = FALSE])
storage.mode(candidate_trait_values) <- "numeric"

# Use ALL environmental variables (exclude PCs)
env_values <- as.matrix(env_scaled[, colnames(env), drop = FALSE])
storage.mode(env_values) <- "numeric"

# Correlations and p-values
cor_results <- cor(candidate_trait_values, env_values, method = "pearson")
p_values    <- cor_pval(candidate_trait_values, env_values)

# FDR correction
p_values_adj <- matrix(p.adjust(p_values, method = "fdr"),
                       nrow = nrow(p_values),
                       dimnames = dimnames(p_values))

# -------------------------------
# Output results
# -------------------------------
cat("\nCorrelation coefficients:\n")
print(round(cor_results, 3))

cat("\nSignificant associations (FDR < 0.05):\n")
sig_idx <- which(p_values_adj < 0.05, arr.ind = TRUE)

if (nrow(sig_idx) == 0) {
  cat("No significant associations found.\n")
} else {
  for (k in 1:nrow(sig_idx)) {
    i <- sig_idx[k, 1]
    j <- sig_idx[k, 2]
    cat(rownames(cor_results)[i], "-",
        colnames(cor_results)[j],
        ": r =", round(cor_results[i, j], 3),
        ", FDR p =", signif(p_values_adj[i, j], 3), "\n")
  }
}


# -------------------------------
# Output 
# -------------------------------

cat("\n=== Correlation coefficients (ALL traits × ALL env variables) ===\n")
print(round(cor_results, 3))

cat("\n=== Raw p-values ===\n")
print(round(p_values, 4))

cat("\n=== FDR-adjusted p-values ===\n")
print(round(p_values_adj, 4))



# -------------------------------
# HEATMAP (r + raw p + FDR stars)
# -------------------------------

cor_melt <- melt(cor_results)
colnames(cor_melt) <- c("Trait", "Environment", "r")

p_raw <- melt(p_values)
colnames(p_raw) <- c("Trait", "Environment", "p_raw")

p_adj <- melt(p_values_adj)
colnames(p_adj) <- c("Trait", "Environment", "p_adj")

heatmap_df <- cor_melt %>%
  left_join(p_raw, by = c("Trait", "Environment")) %>%
  left_join(p_adj, by = c("Trait", "Environment"))

# significance stars (FDR-based)
heatmap_df$sig <- case_when(
  heatmap_df$p_adj < 0.001 ~ "***",
  heatmap_df$p_adj < 0.01  ~ "**",
  heatmap_df$p_adj < 0.05  ~ "*",
  TRUE ~ ""
)

# nice formatting for p-values in plot

heatmap_df$p_adj_label <- paste0("p = ", signif(heatmap_df$p_adj, 3))

# -------------------------------
# PLOT
# -------------------------------

p <- ggplot(heatmap_df, aes(x = Environment, y = Trait, fill = r)) +
  
  geom_tile(color = "white", linewidth = 0.3) +
  
  # significance stars (FDR)
  geom_text(aes(label = sig),
            size = 4,
            color = "black",
            fontface = "bold") +
  
  # p-value labels (optional but kept as you requested)
  geom_text(aes(label = p_adj_label),
            size = 2.2,
            vjust = 1.8,
            color = "black") +
  
  scale_fill_gradient2(
    low = "#2C7BB6",
    mid = "white",
    high = "#D7191C",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Pearson r"
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                               size = 10, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(face = "bold"),
    
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9),
    
    panel.grid = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  labs(
    title = "Trait–Environment Correlations",
    subtitle = "Color = Pearson r; * FDR-adjusted significance; numbers = adjusted p-values"
  )


print(p)

#ggsave("trait_environment_heatmap.png", plot = p,
 #      width = 8, height = 6, dpi = 300) 

#ggsave("trait_environment_heatmap.pdf", plot = p, width = 15, height = 6, units = "cm")
ggsave("../dataset/FigS7.pdf", plot = p, width = 15, height = 6, units = "cm")


#-------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------#


#if you do not care about thresholds and just want to see the plot trait environment correlations, use this


# ================================
# RDA + Trait–Environment Correlations + Heatmap
# ================================
library(vegan)
library(tidyverse)
library(reshape2)

# -------------------------------
# Load data
# -------------------------------
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02b_blup_estimates_all_25_traits_with_pcoa.csv") %>% 
  dplyr::select(accession, life_form, 
                fla, ll, lw, hgt, sb.dw, cd.base, sb.har, 
                sla, fl.n, fl.c, fl.cnr, dth.ar, fn, spl, rb.har, 
                grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
                seed.area, tgw, seed.circ, hi,
                Bio3_T, Bio4_T, Bio8_T, Bio9_T, Bio17_P, Bio19_P,
                PC1, PC2, PC3)


trait_cols <- 3:27
env_cols   <- 28:33
pc_cols    <- 34:36

traits <- dtaPheno_raw[, trait_cols]
env    <- dtaPheno_raw[, env_cols]
phylo_pcs <- dtaPheno_raw[, pc_cols]

env_with_pcs <- cbind(env, phylo_pcs)

traits_scaled <- scale(traits)
env_scaled    <- scale(env_with_pcs)

# -------------------------------
# RDA
# -------------------------------
rda_final <- rda(traits_scaled ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T +
                   Bio17_P + Bio19_P +
                   Condition(PC1 + PC2 + PC3),
                 data = as.data.frame(env_scaled))

# -------------------------------
# Correlation function
# -------------------------------
cor_pval <- function(x, y) {
  result <- matrix(NA, nrow = ncol(x), ncol = ncol(y),
                   dimnames = list(colnames(x), colnames(y)))
  for (i in 1:ncol(x)) {
    for (j in 1:ncol(y)) {
      result[i, j] <- cor.test(x[, i], y[, j], method = "pearson")$p.value
    }
  }
  return(result)
}

# ALL traits × ALL environments
trait_values_all <- as.matrix(traits_scaled)
env_values <- as.matrix(env_scaled[, colnames(env), drop = FALSE])

cor_results <- cor(trait_values_all, env_values, method = "pearson")
p_values    <- cor_pval(trait_values_all, env_values)

# FDR correction
p_values_adj <- matrix(p.adjust(p_values, method = "fdr"),
                       nrow = nrow(p_values),
                       dimnames = dimnames(p_values))

# -------------------------------
# Heatmap preparation
# -------------------------------
cor_melt <- melt(cor_results)
colnames(cor_melt) <- c("Trait", "Environment", "r")

p_melt <- melt(p_values_adj)
colnames(p_melt) <- c("Trait", "Environment", "p_adj")

heatmap_df <- left_join(cor_melt, p_melt,
                        by = c("Trait", "Environment"))

# Significance label
heatmap_df$sig <- ifelse(heatmap_df$p_adj < 0.05, "*", "")

# -------------------------------
# Heatmap plot
# -------------------------------
library(ggplot2)

ggplot(heatmap_df, aes(x = Environment, y = Trait, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sig), size = 4) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 0, limits = c(-1, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(title = "Trait–Environment Associations",
       subtitle = "Pearson correlations (FDR-adjusted significance)",
       fill = "r")


#-------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------#

# Extract explained variance
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100  
rda1_exp <- round(rda_var_exp[1], 2)  # RDA1 %
rda2_exp <- round(rda_var_exp[2], 2)  # RDA2 %

# Extract sample scores
sample_scores <- vegan::scores(rda_final, display = "sites")  
sample_df <- as.data.frame(sample_scores)
sample_df$Accession <- dtaPheno_raw$accession  
sample_df$LifeForm <- as.factor(dtaPheno_raw$life_form)  
#sample_df$Genus <- as.factor(dtaPheno_raw$genus) 
#sample_df$Ecotype <- as.factor(dtaPheno_raw$ecotype)

# Define colors for Life Form (Annual = brown, Perennial = green)
color_palette <- c("Annual" = "brown", "Perennial" = "green")

# Define shapes for ecotype
#ecotype_levels <- levels(sample_df$Ecotype)
#shape_palette <- setNames(seq(15, 15 + length(ecotype_levels) - 1), ecotype_levels)

# ---- Create Publication-Ready RDA Plot -not using ggplot----
#png("RDA_Plot_Publication.png", width = 8, height = 6, units = "in", res = 300)  # Save as high-res PNG
#pdf("RDA_Plot_Publication.pdf", width = 8, height = 6)  # Save as PDF
par(mar = c(5, 5, 4, 2))  # Adjust margins for better spacing
plot(rda_final, scaling = 2, 
     xlab = paste0("RDA1 (", rda1_exp, "%)"),
     ylab = paste0("RDA2 (", rda2_exp, "%)"),
     cex.lab = 1.5, cex.axis = 1.2, cex.main = 1.8, cex.sub = 1.2)

# Add accessions as points with specified shapes and colors
#points(sample_scores[, "RDA1"], sample_scores[, "RDA2"], 
 #      pch = shape_palette[sample_df$Ecotype],  
  #     col = "black",  
   #    bg = color_palette[as.character(sample_df$LifeForm)], 
    #   cex = 1.5)  # Increased point size

# Add legends
legend("topright", legend = names(color_palette), 
       pch = 21, pt.bg = color_palette, col = "black", cex = 1.2, bty = "n", title = "Life Form")

#legend("bottomright", legend = names(shape_palette), 
 #      pch = shape_palette, col = "black", cex = 1.2, bty = "n", title = "Ecotype")

# Add trait vectors
trait_loadings <- vegan::scores(rda_final, display = "species")
arrows(0, 0, trait_loadings[, "RDA1"], trait_loadings[, "RDA2"], 
       col = "blue", length = 0.12, lwd = 2)  # Increased arrow thickness

# Add labels for traits with larger font size
text(trait_loadings[, "RDA1"], trait_loadings[, "RDA2"], 
     labels = rownames(trait_loadings), col = "blue", cex = 1.2, font = 2)

#dev.off()  # Close the plotting device

#-------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------#

# ----all coordinates together (environment, traits, and accessions) using ggplot---- #

library(ggrepel)
library(ggplot2)
library(ggpmisc)
library(ggpointdensity)
library(ggpubr)

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Sample Scores
sample_scores <- vegan::scores(rda_final, display = "sites")
sample_df <- as.data.frame(sample_scores)
sample_df$Accession <- dtaPheno_raw$accession
sample_df$LifeForm <- as.factor(dtaPheno_raw$life_form)
#sample_df$Genus <- as.factor(dtaPheno_raw$genus)
#sample_df$Ecotype <- as.factor(dtaPheno_raw$ecotype)

# Define colors and shapes
color_palette <- c("Annual" = "#d8b365", "Perennial" = "#5ab4ac")
#ecotype_levels <- levels(sample_df$Ecotype)
#shape_palette <- setNames(seq(15, 15 + length(ecotype_levels) - 1), ecotype_levels)

# Extract Trait Loadings
trait_loadings <- as.data.frame(vegan::scores(rda_final, display = "species"))
trait_loadings$varname <- rownames(trait_loadings)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Extract Plot Coordinates
plot_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))

# Create RDA Plot with ggplot2
RDA12 <- ggplot(data = plot_coordinates, mapping = aes(x = RDA1, y = RDA2)) + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_point(data = sample_df, aes(x = RDA1, y = RDA2,  fill = LifeForm, color = LifeForm), size = 4) +
  scale_fill_manual(values = color_palette) +
  scale_color_manual(values = color_palette) +
  #scale_shape_manual(values = shape_palette) +
  geom_segment(data = trait_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "royalblue3", linetype = 1) +
  geom_text_repel(data = trait_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "royalblue3") +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))

print(RDA12)

# Save plots
#ggsave("RDA_Plot_Publication.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4c.pdf", plot = RDA12, width = 8, height = 6)


#---remove accession corrdinates leaving only environmental and trait coordinates---#

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Trait Loadings
trait_loadings <- as.data.frame(vegan::scores(rda_final, display = "species"))
trait_loadings$varname <- rownames(trait_loadings)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Extract Plot Coordinates
plot_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))

# Create RDA Plot with ggplot2
RDA12 <- ggplot() + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_segment(data = trait_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "royalblue3", linetype = 1) +
  geom_text_repel(data = trait_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "royalblue3") +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))#+
#xlim(-2, 3) +
#ylim(-2,2)

print(RDA12)
# Save plots
#ggsave("RDA_Plot_Publication_trait_env.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4e.pdf", plot = RDA12, width = 8, height = 6)

#---add accession and environmental coordinates leaving trait coordinates---#

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Accession Coordinates
accession_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))
accession_coordinates$Accession <- dtaPheno_raw$accession
accession_coordinates$LifeForm <- as.factor(dtaPheno_raw$life_form)
#accession_coordinates$Ecotype <- as.factor(dtaPheno_raw$ecotype)

# Define shapes for Ecotype
#ecotype_levels <- levels(accession_coordinates$Ecotype)
#shape_palette <- setNames(seq(15, 15 + length(ecotype_levels) - 1), ecotype_levels)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Create RDA Plot with ggplot2
RDA12 <- ggplot() + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_point(data = accession_coordinates, aes(x = RDA1, y = RDA2, color = LifeForm), size = 4) +
  scale_color_manual(values = c("Annual" = "#d8b365", "Perennial" = "#5ab4ac")) +
  #scale_shape_manual(values = shape_palette) +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))

print(RDA12)
# Save plots
#ggsave("RDA_Plot_Publication_env_acc.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4c.pdf", plot = RDA12, width = 8, height = 6)

#-------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------#

#--- without correcting for phylogeny

# Load required packages
library(vegan)
library(tidyverse)

# Load and preprocess data
dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02b_blup_estimates_all_25_traits_with_pcoa.csv") %>%
  dplyr::select(accession, life_form, fla, ll, lw, hgt, sb.dw, cd.base, sb.har, 
                sla, fl.n, fl.c, fl.cnr, dth.ar, fn, spl, rb.har, 
                grn.n, grn.c, grn.cnr, seed.length, seed.width, seed.lwr,
                seed.area, tgw, seed.circ, hi, Bio3_T, Bio4_T, Bio8_T, 
                Bio9_T, Bio17_P, Bio19_P)



trait_cols <- 3:27   # Adjusted for new columns
env_cols <- 28:33    # Environmental variables

#ecotype <- dtaPheno_raw$ecotype
traits <- dtaPheno_raw[, trait_cols]
env <- dtaPheno_raw[, env_cols]

# Standardize traits and environmental variables
traits_scaled <- scale(traits)
env_scaled <- scale(env)

# Fit RDA model without phylogenetic correction
rda_final <- rda(traits_scaled ~ Bio3_T + Bio4_T + Bio8_T + Bio9_T + Bio17_P + Bio19_P, 
                 data = as.data.frame(env_scaled))

# Permutation test (5000 permutations)
anova_rda <- anova.cca(rda_final, permutations = 5000)
print(anova_rda)

# ---- Extract Percentage Variance Explained ----
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100  # Convert to percentage
rda1_exp <- round(rda_var_exp[1], 2)  # RDA1 %
rda2_exp <- round(rda_var_exp[2], 2)  # RDA2 %

# ---- Candidate Traits: Identify Traits Beyond ±2 SD on RDA1 Only ----
trait_loadings <- vegan::scores(rda_final, display = "species")  # Trait loadings
trait_df <- as.data.frame(trait_loadings)
trait_df$Trait <- rownames(trait_df)

# Compute mean and standard deviation for RDA1 loadings
mean_rda1 <- mean(trait_df$RDA1)
sd_rda1 <- sd(trait_df$RDA1)

# Filter candidate traits (beyond ±2 SD on RDA1 only)
candidate_traits_rda1 <- trait_df %>%
  filter(RDA1 > mean_rda1 + 1.8 * sd_rda1 | RDA1 < mean_rda1 - 1.8 * sd_rda1)

print("Candidate Traits Beyond ±2 SD on RDA1:")
print(candidate_traits_rda1$Trait)

# ---- Compute Correlation Between Candidate Traits and Environmental Variables ----
# Function to calculate correlation p-values
cor_pval <- function(x, y) {
  result <- matrix(NA, nrow = ncol(x), ncol = ncol(y))
  rownames(result) <- colnames(x)
  colnames(result) <- colnames(y)
  
  for (i in 1:ncol(x)) {
    for (j in 1:ncol(y)) {
      test <- cor.test(x[, i], y[, j], method = "pearson")
      result[i, j] <- test$p.value
    }
  }
  return(result)
}

# Extract candidate trait names
candidate_trait_names <- candidate_traits_rda1$Trait

# Extract corresponding trait values and ensure it's numeric
candidate_trait_values <- as.matrix(traits_scaled[, candidate_trait_names, drop = FALSE])
storage.mode(candidate_trait_values) <- "numeric"

# Extract environmental variable values
env_values <- as.matrix(env_scaled)
storage.mode(env_values) <- "numeric"

# Compute correlation matrix and p-values
cor_results <- cor(candidate_trait_values, env_values, method = "pearson")
p_values <- cor_pval(candidate_trait_values, env_values)

# Print correlation coefficients
print("Correlation Coefficients between Candidate Traits and Environmental Variables:")
print(cor_results)

# Print significant p-values
print("Significant p-values (p < 0.05) between Candidate Traits and Environmental Variables:")
print(p_values[p_values < 0.05])

# ---- Extract Sample (Accession) Scores ----
sample_scores <- vegan::scores(rda_final, display = "sites")  # Extract accessions
sample_df <- as.data.frame(sample_scores)
sample_df$Accession <- dtaPheno_raw$accession  # Add accession labels
#sample_df$Ecotype <- dtaPheno_raw$ecotype  # Add ecotype information
sample_df$Life_Form <- dtaPheno_raw$life_form  # Add life form information

# Assign shapes based on ecotype
#unique_ecotypes <- unique(sample_df$Ecotype)
#ecotype_shapes <- setNames(seq_along(unique_ecotypes), unique_ecotypes)

# ---- Visualization: RDA Biplot with Accessions Distinguished by Ecotype ----
plot(rda_final, scaling = 2, 
     xlab = paste0("RDA1 (", rda1_exp, "%)"),
     ylab = paste0("RDA2 (", rda2_exp, "%)"))

# Add accessions as points with different shapes for ecotype
#points(sample_scores[, "RDA1"], sample_scores[, "RDA2"], 
 #      pch = ecotype_shapes[sample_df$Ecotype], col = "black", bg = "gray", cex = 1)

# Add trait vectors
arrows(0, 0, trait_loadings[, "RDA1"], trait_loadings[, "RDA2"], col = "blue", length = 0.1)

# Add labels for traits
text(trait_loadings[, "RDA1"], trait_loadings[, "RDA2"], labels = rownames(trait_loadings), col = "blue", cex = 0.8)

#legend("topright", legend = unique_ecotypes, pch = ecotype_shapes, col = "black", title = "Ecotype")


#----------------------------------------------------------------------------------------#
#----------------------------------------------------------------------------------------#

# ----all coordinates together (environment, traits, and accessions) using ggplot---- #

library(ggrepel)
library(ggplot2)
library(ggpmisc)
library(ggpointdensity)
library(ggpubr)

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Sample Scores
sample_scores <- vegan::scores(rda_final, display = "sites")
sample_df <- as.data.frame(sample_scores)
sample_df$Accession <- dtaPheno_raw$accession
sample_df$LifeForm <- as.factor(dtaPheno_raw$life_form)
#sample_df$Genus <- as.factor(dtaPheno_raw$genus)
#sample_df$Ecotype <- as.factor(dtaPheno_raw$ecotype)

# Define colors and shapes
color_palette <- c("Annual" = "#d8b365", "Perennial" = "#5ab4ac")
#ecotype_levels <- levels(sample_df$Ecotype)
#shape_palette <- setNames(seq(15, 15 + length(ecotype_levels) - 1), ecotype_levels)

# Extract Trait Loadings
trait_loadings <- as.data.frame(vegan::scores(rda_final, display = "species"))
trait_loadings$varname <- rownames(trait_loadings)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Extract Plot Coordinates
plot_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))

# Create RDA Plot with ggplot2
RDA12 <- ggplot(data = plot_coordinates, mapping = aes(x = RDA1, y = RDA2)) + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_point(data = sample_df, aes(x = RDA1, y = RDA2,  fill = LifeForm, color = LifeForm), size = 4) + #shape = Ecotype,
  scale_fill_manual(values = color_palette) +
  scale_color_manual(values = color_palette) +
  #scale_shape_manual(values = shape_palette) +
  geom_segment(data = trait_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "royalblue3", linetype = 1) +
  geom_text_repel(data = trait_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "royalblue3") +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))


print(RDA12)
# Save plots
#ggsave("RDA_Plot_Publication_uncon.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4b.pdf", plot = RDA12, width = 8, height = 6)


#---remove accession corrdinates leaving only environmental and trait coordinates---#

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Trait Loadings
trait_loadings <- as.data.frame(vegan::scores(rda_final, display = "species"))
trait_loadings$varname <- rownames(trait_loadings)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Extract Plot Coordinates
plot_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))

# Create RDA Plot with ggplot2
RDA12 <- ggplot() + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_segment(data = trait_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "royalblue3", linetype = 1) +
  geom_text_repel(data = trait_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "royalblue3") +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))#+
#xlim(-2, 3) +
#ylim(-2,2)

print(RDA12)
# Save plots
#ggsave("RDA_Plot_Publication_trait_env_uncond.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4d.pdf", plot = RDA12, width = 8, height = 6)

#---add accession and environmental coordinates leaving trait coordinates---#

# Extract Percentage Variance Explained
rda_var_exp <- summary(rda_final)$cont$importance[2, ] * 100
rda1_exp <- round(rda_var_exp[1], 2)
rda2_exp <- round(rda_var_exp[2], 2)

# Extract Accession Coordinates
accession_coordinates <- as.data.frame(vegan::scores(rda_final, display = "sites"))
accession_coordinates$Accession <- dtaPheno_raw$accession
accession_coordinates$LifeForm <- as.factor(dtaPheno_raw$life_form)
#accession_coordinates$Ecotype <- as.factor(dtaPheno_raw$ecotype)

# Define shapes for Ecotype
#ecotype_levels <- levels(accession_coordinates$Ecotype)
#shape_palette <- setNames(seq(15, 15 + length(ecotype_levels) - 1), ecotype_levels)

# Extract Environmental Variable Loadings
env_loadings <- as.data.frame(vegan::scores(rda_final, display = "bp"))
env_loadings$varname <- rownames(env_loadings)

# Create RDA Plot with ggplot2
RDA12 <- ggplot() + 
  geom_hline(aes(yintercept = 0), colour="darkgray", linetype="dashed") + 
  geom_vline(aes(xintercept = 0), colour="darkgray", linetype="dashed") +
  geom_point(data = accession_coordinates, aes(x = RDA1, y = RDA2, color = LifeForm), size = 4) + #shape = Ecotype
  scale_color_manual(values = c("Annual" = "#d8b365", "Perennial" = "#5ab4ac")) +
  #scale_shape_manual(values = shape_palette) +
  geom_segment(data = env_loadings, aes(x = 0, y = 0, xend = 1.5 * RDA1, yend = 1.5 * RDA2),
               arrow = arrow(type = "closed", length = unit(0.01, "npc")),
               size = 0.5, color = "black", linetype = 1) +
  geom_text_repel(data = env_loadings, aes(x = 1.5 * RDA1, y = 1.5 * RDA2, label = varname),
                  parse = TRUE, size = 4.5, color = "black") +
  labs(x = paste0("RDA1 (", rda1_exp, "%)"), y = paste0("RDA2 (", rda2_exp, "%)"), title = "RDA Biplot") +
  theme_classic2() +
  theme(legend.position = "top", panel.border = element_rect(color = "black", fill = NA, size = 1))

print(RDA12)

# Save plots
#ggsave("RDA_Plot_Publication_env_acc_uncond.png", plot = RDA12, width = 8, height = 6, dpi = 300)
#ggsave("Fig4b.pdf", plot = RDA12, width = 8, height = 6)




