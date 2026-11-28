
# Title: Pre-treament of environmental data : identifying collinear groups in climatic variables

# Author: Michael Anokye
# Date: 29 December 2023

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd() 

# Introduction

# This file shows how the raw environmental data processed and generating the synthetic environmental variables. 
# The raw environmental data was extracted from `tif` files in advance according to the coordinates of collection 
# Files were extracted from accessions site by using the `raster` package. The `tif` files can be download from WorldClim (refer to 08_pipeline_get_environmental_variables.R). 
# The coordinate data is available in the 04_accesions_environmental_coordinates.xlsx/csv  file.

## Load raw environmental data
rm(list = ls())
#env <- read.delim("../dataset/09_data---Hordeum_envVars2.5m_thinned.tsv", header=T)# use this if you want to do it from scratch
#load("../dataset/08_env_clustering_SchmidStyle.RData")# using information from already performed analysis. 
load("../../../studies/EnvironmentalVariablesClusteringSchmidStyle/resources/08_env_clustering_SchmidStyle.RData")# using information from already performed analysis. 


## Generate synthetic environmental variables

# For those highly collinear environmental variables, I would like to combine them into a synthetic variable. 
# This synthetic environmental variable is defined as the first dimension of principal components (PCs) of highly collinear environmental variable. 

### About the customized index - here, I adopted the method from Chang et al., 2022

# To identify clusters of highly collinear variables, they designed a customized index based on the sum of squares (SS) by considering SS as "the amount of information". 
# The index is written as: 

# $$\frac{\Sigma SS_{PC1,n}}{SS_{Total}-\Sigma SS_{PC1,n}}$$
# In the equation, $SS_{PC1,n}$ is the SS of the first PCs of $n$ groups of standardized variables, and $SS_{Total}$ is the SS of all standardized variables. 
# If variables with little collinearity are grouped together, $\Sigma SS_{PC1,n}$ will decrease and $SS_{Total}-\Sigma SS_{PC1,n}$ will increase ,so the index will decrease. 
# In contrast, if highly collinear variables are grouped, the index will increase. Different grouping combinations are considered for calculation by cutting a 
# tree of hierarchical clustering based on $1-R^2$. Please note that if there is a group containing only one variable, then this group will be excluded from the calculation of $SS_{PC1,n}$ (so if we cut a tree at $1-R^2=0$ and there is not any pair of variables with $R^2=1$, we should have the index of 0).

## Define a function to carry out clustering with the customized index
collinear.clust <- function(X, res = 0.001, hc.method = 'complete', eigen.d = 1){
  require(dendextend)
  
  # 1. construct distance matrix
  R2.dist <- 1-(cor(X)^2)
  
  # 2. make a clustering tree
  hc <- hclust(as.dist(R2.dist), method = hc.method) 
  
  dd <- as.dendrogram(hc)
  
  thres = seq(0, 1, res)
  tmp.save <- list()
  
  for(i in 1:length(thres)){
    
    grpindx <- cutree(hc, h = thres[i])
    expvar <- sapply(unique(grpindx), function(x){
      if(sum(grpindx == x) > 1){                       # exlude the clusters having only one variable
        d <- svd(scale(env)[,names(grpindx)[grpindx == x]])$d^2
        return(d[1:eigen.d])
      }else{return(0)}
    })
    tmp.save <- c(tmp.save, list(expvar))
    
  }
  SST <- sum(svd(X)$d^2)
  SSr <- sapply(tmp.save, function(x){sum(x)})/(SST - sapply(tmp.save, function(x){sum(x)}))
  
  out <- 
    list("clusters" = cutree(hc, h = thres[which.max(SSr)]),
         "Cluster_Index" = data.frame("Threshold" = thres, "CI" = SSr))
  return(out)
  
} # 'collinear.clust' end

### Identify collinear groups

library(dendextend)

R2.dist <- 1-(cor(env)^2)
hc <- hclust(as.dist(R2.dist), method = "complete") 

grp <- collinear.clust(X = scale(env))


#### A plot showing the optimal split point of $1-R^2$

grp.indx.plot <- function(){plot(x = grp$Cluster_Index$Threshold, y = grp$Cluster_Index$CI, type = "l", xlab = "Cutoff",
                                 ylab = "Cluster Index",
                                 main = as.expression(bquote("Cluster Index ="~ Sigma~ italic(SS)[n][PC[1]]/(italic(SS)[T] - ~Sigma~ italic(SS)[n][PC[1]])     ))
)
  abline(v = grp$Cluster_Index$Threshold[which.max(grp$Cluster_Index$CI)], col = 2, lty = 2)
}

#pdf(file = paste("cluster.index.cutoff.more.acc_final.pdf"))
pdf(file = paste("../dataset/FigS6a.pdf"))
grp.indx.plot()
dev.off()


#### A dendrogram showing the clustering results

#pdf(file = paste("env.var.clustering.more.acc_final.pdf"))
#while (!is.null(dev.list())) dev.off()# force close

pdf(file = paste("../dataset/FigS6b.pdf"))
dend.cut.plot <- function(){
  R2.dist <- 1-(cor(env)^2)
  hc <- hclust(as.dist(R2.dist), method = "complete") 
  
  
  dd <- as.dendrogram(hc)
  vclass <- rep(NA, ncol(env)) # class of variables -> use to color variables on the dendrogram
  vclass[grepl(labels(dd), pattern = "bio|[1-11]")] <- "temp"
  vclass[grepl(labels(dd), pattern = "bio12|bio13|bio14|bio15|bio16|bio17|bio18|bio19")] <- "prec"
  
  labels_colors(dd) <- c("black", "red")[match(vclass, c("temp", "prec"))]#"gold", #"landscape",  
  labels_cex(dd) <- 0.8 
  
  
  library(scales)
  par(mar = c(4,4,6,8))
  plot(dd, main = as.expression(bquote("Hierarchical clustering with 'complete' linkage by using 1-"~R[ij]^2 )))
  rect.hclust(hc, h=grp$Cluster_Index[which.max(grp$Cluster_Index[,2]),1],
              border = alpha("red", alpha = 0.5))
  
  abline(h = grp$Cluster_Index[which.max(grp$Cluster_Index[,2]),1] + 0.01, lty = 2, col = 2, lwd = 2)
  
  par(xpd = T)
  l <- par("usr")
  legend(x = l[2] - (l[2]-l[1])*0.15, y = l[4] , pch = 16, col = c("black", "red"), #"gold", 
         legend = c("Related to temperature", "Related to precipitation"),#"Related to topography", 
         bty = 'n')
  
}

dend.cut.plot()
dev.off()

### Extract the first PCs

# After identifying the collinear groups, I extract their first PCs as the synthetic environmental variables. 
# For the convenience, I use some abbreviations to name the variables. 
# Later on, they would be replace with names as those used in my publication (under preparation).


lapply(1:max(grp$clusters), function(x){(names(grp$clusters)[grp$clusters == x])}) # check grouping result again


# name the new environmental variables (including synthetic variables)


new.var.name <- c("bio1_bio6_bio9_bio11", 
                  "bio2_bio3",
                  "bio4_bio7",
                  "bio5_bio8_bio10",
                  "bio12_bio13_bio16_bio19",
                  "bio14_bio15_bio17_bio18"
)

# generate synthetic variables
grpindx <- split(names(grp$clusters), f = grp$clusters) 
syn.env <- matrix(NA, ncol = length(grpindx), nrow = nrow(env))

for(i in 1:length(grpindx)){
  if(length(grpindx[[i]]) >1){
    pc <- prcomp((scale(env, center = T, scale = T)[,grpindx[[i]]]))
    syn.env[,i] <- pc$x[,1]
  }else{
    syn.env[,i] <- scale(env)[,grpindx[[i]]]
  }
} # for i loop end

# get the rotations and explained variation of the first PCs
syn.env.info <- 
  lapply(1:length(grpindx),function(i){
    
    if(length(grpindx[[i]]) >1){
      pc <- prcomp((scale(env, center = T, scale = T)[,grpindx[[i]]]))
      out <- list(rotation = pc$rotation[,"PC1"],
                  exp.var = pc$sdev[1]^2/sum(pc$sdev^2))
      return(out)
    }else{
      return(NULL)
    }
    
  })
colnames(syn.env) <- names(syn.env.info) <- new.var.name
rownames(syn.env) <- rownames(env)


## get PC1 rotations of synthetic environmental variables
library(tidyverse)
df=map_dfr(syn.env.info, ~ .x %>%
             as.list %>%
             as_tibble)
# write.csv(df, file = "Rotations_PC1_Env_data_5606accessions_6Env_variables.more.acc.final.csv")#more acc


## check the relationship of synthetic environmental variables
library(reshape2)
library(ggplot2)
r2 <- cor(syn.env)^2
r2[lower.tri(r2)] <- NA
melt.r2 <- reshape2::melt(r2)


#pdf(file = paste("r.ship_syn.env.var.more.acc.final.pdf"))
pdf(file = paste("../dataset/FigS6c.pdf"))
ggheatmap <- ggplot(melt.r2, aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(0,1), space = "Lab", 
                       name=as.expression(bquote(R^2))) +
  theme_minimal()+ # minimal theme
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 8, hjust = 1, face = "bold"))+
  theme(axis.text.y = element_text(angle = 0, vjust = 1, 
                                   size = 8, hjust = 1, face = "bold"))+
  coord_fixed()+
  geom_text(aes(Var2, Var1, label = round(value, digits = 2)), color = "black", size = 2.5) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank())

print(ggheatmap)

dev.off()


# other plot

r2 <- cor(syn.env)^2
r2[lower.tri(r2, diag = T)] <- NA
tmp <- which(r2 > 0.4, arr.ind = T)


hc2 <- hclust(as.dist(1-cor(syn.env)^2), method = 'average')

dd <- as.dendrogram(hc2)
labels_cex(dd) <- 0.8

plot(dd, main = as.expression(bquote("Hierarchical clustering with 'average' linkage by using 1-"~R[ij]^2 )))


## variable selection according to VIF

# In the last step, I conduct variable selection according to the variance inflation factor (VIF).

### Define a function to calculate VIF

# I define an R function `cal.VIF` to calculate VIF, which is written as $$ VIF=\frac{1}{1-R^2} $$
  
  
cal.VIF <- function(X){
  if(!is.data.frame(X)){stop("The input data format must be 'data.frame'.")}
  library(car)
  out <- 
    lapply( 1:ncol(X), function(i){
      overall.vif <- 1/(1-summary(lm(eval(parse(text = paste(colnames(X)[i], "~.", sep = ""))), data = X))$r.squared) # calculate the overall VIF -> 1/(1-R^2)
      vifout <- overall.vif
      return(vifout)
    }) # lapply end 
  names(out) <- colnames(X)
  return(out)
} # function 'cal.VIF' end


### Variable selection

# I carried out variable selection by removing the variable with the largest VIF in each iteration. 
# Because the precipitation and temperature are regarded as the most important selective gradients 
# ([Hubner et al. 2009](https://doi.org/10.1111/j.1365-294X.2009.04106.x)), I manually keep them in the selection process by putting them in a whitelist.

syn.env <- as.data.frame(syn.env)

## I want to use all environmental variables thus not dropping any
VIF <- unlist(cal.VIF(syn.env))

white.list <- c("bio1","bio6","bio9","bio11",
                "bio2","bio3",
                "bio4","bio7",
                "bio5","bio8","bio10",
                "bio12","bio13","bio16","bio19",
                "bio14","bio15","bio17","bio18") # I kept all environmental variables

todrop <- c()

while(any(VIF > 5)){
  tmp <- VIF[!names(VIF) %in% white.list]
  todrop <- c(todrop, names(tmp)[which.max(tmp)])
  VIF <- unlist(cal.VIF(syn.env[,-which(colnames(syn.env) %in% todrop)]))
}

### Check results of variable selection

# The variable selection removed one synthetic variable: 
# bio_1_bio_6_bio_9_bio_11 (VIF = 10.76) but still kept this variable. VIF 10 less or equal to 10 is considered high but still tolerated threshold in ecology 

todrop

"bio1_bio6_bio9_bio11" # still kept in the variables 

#sapply(cal.VIF(syn.env[,-which(colnames(syn.env) %in% todrop[-length(todrop)])]), function(x){x[length(x)]})


todrop_use <- if(length(todrop) > 1) todrop[-length(todrop)] else character(0)

vars_to_use <- syn.env[, !colnames(syn.env) %in% todrop_use]

sapply(cal.VIF(vars_to_use), function(x) tail(x, 1))


todrop <- gsub(todrop, pattern = " ", replacement = "")
sapply(cal.VIF(syn.env[,-which(colnames(syn.env) %in% todrop)]), function(x){x[length(x)]})


## Rename variables with intelligible names

# Lastly, I rename the selected environmental variables with intelligible names as the names used in our publication.

orig.lab <- c("bio1_bio6_bio9_bio11","bio2_bio3","bio4_bio7","bio5_bio8_bio10","bio12_bio13_bio16_bio19","bio14_bio15_bio17_bio18")
new.lab <- c("Bio1_T_Bio6_T_Bio9_T_Bio11_T", "Bio2_T_Bio3_T", "Bio4_T_Bio7_T", "Bio5_T_Bio8_T_Bio10_T", "Bio12_P_Bio13_P_Bio16_P_Bio19_P", "Bio14_P_Bio15_P_Bio17_P_Bio18_P")



#selected.env <- syn.env[,-which(colnames(syn.env) %in% todrop)]# use this if you dropped "bio1_bio6_bio9_bio11"
selected.env <- syn.env # to keep "bio1_bio6_bio9_bio11", use this
colnames(selected.env) <- new.lab[match(colnames(selected.env),orig.lab)]

#selected.env.info <- syn.env.info[-which(colnames(syn.env) %in% todrop)]
selected.env.info <- syn.env.info 
names(selected.env.info) <- new.lab[match(names(selected.env.info),orig.lab)]


## Summary of environmental data

### Number of synthetic variables

sum(!(sapply(selected.env.info, is.null)))

#6 synthetic variables 

### Percentage of variance explained by the first PCs

# Since we take the first PCs as synthetic environmental variables, it is necessary to know how many percentages of variation of a collinear group is captured by its first PC. 
# We can find that most of the synthetic variables explain between 70% and 90% of variation of the corresponding collinear group.

tmp <- unlist(sapply(selected.env.info, function(x){
  if(is.null(x)){return(NULL)}
  return(x$exp.var)
}))
tb <- data.frame("Env" = names(tmp), "Exp_Var" = tmp)
rownames(tb) <- NULL
knitr::kable(tb)

#write.csv(tb, file ="Percentage_variance_explained_by_first_PCs_synthetic_env_vars.more.acc.csv" )

### Rotations of the first PCs

# We also look at the rotations that used to generate the synthetic environmental variables.

sapply(selected.env.info, function(x){
  if(is.null(x)){return(NULL)}
  return(x$rotation)
})

# plot of correlation between environmental variables
r <- cor(selected.env)
r[lower.tri(r)] <- NA
melt.r <- reshape2::melt(r)

library(ggplot2)
#pdf(file = paste("corr.btn.env.var.more.acc.pdf"))
ggheatmap <- ggplot(melt.r, aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name="r") +
  theme_minimal()+ # minimal theme
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1, face = "bold"))+
  theme(axis.text.y = element_text(angle = 0, vjust = 1, 
                                   size = 10, hjust = 1, face = "bold"))+
  coord_fixed()+
  geom_text(aes(Var2, Var1, label = round(value, digits = 2)), color = "black", size = 2.5) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank())

### Correlation between environmental variables

#Finally, we look at the correlation between all selected environmental variables with a heatmap.

print(ggheatmap)

#dev.off()

#write.csv(r, file = "Rotations_PC1_Env_data_5676accessions_6Env_variables.more.acc.csv")


