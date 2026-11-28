
# Title: Trait variance partitioning between life history and phylogeny using linear models (standard least-squares method) and effect sizes estimates between life history groups

# Author: Michael Anokye
# Date: 27 September 2023 


# libraries
# install.packages("ape")
library(ape)
library(dplyr)
library(tidyr)
library(ggplot2)
library(emmeans)
# Load the required R package for computing the Cohen's d
# install.packages("rstatix")
# install.packages("effsize")
library(rstatix)
library(effsize)

# -------------------------------
# Set working dir to path of script
# -------------------------------
setwd(dirname(normalizePath(ifelse(grepl("^--file=", commandArgs()), sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())]), rstudioapi::getActiveDocumentContext()$path))))
getwd()

# Data preparation 
# read the genetic tree and mutate it into the correct format

#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")#new tree
genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")


# plot the tree with node labels to check the node number where the tree will be rooted
par(mar=c(0,0,0,0))
plot.phylo(genTree_raw); nodelabels(cex=.5)
# I will root the tree at node 92, which is the split between Psathyrostachys and Dasypyrum
genTree_rooted <- root.phylo(genTree_raw, node = 92)
# quick look at the rooted tree
plot.phylo(genTree_rooted)

# looks good

plot(genTree_raw)


# Load phenotypic data (blup-adjusted means across seasons - 2021 to 2023). Accessions not in the tree would be excluded (see below).

dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv")
 

# Filtering - drop accessions lacking leaf size and grain traits

missing.traits <- c("Hmut_6547", "Hcor_90056", "Hmur_6544","Hcom_1204")


dtaPheno_raw.clean <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits,]

dtaPheno_raw=dtaPheno_raw.clean 

# check the accession names in the phenotypic data
unique(dtaPheno_raw$accession)
# and in the genetic tree
genTree_rooted$tip.label

# the names have to have the same format, which requires some manual work.
# I created a data frame with phenotypic data in one column and the corresponding genetic data: pheno-gene_dictionary.csv_new and pheno-gene_dictionary_new.csv


#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")# without outgroups
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")


# remove NAs
accDict <- accDict[which(!is.na(accDict$gene.acc)),]

# remove accessions in phenotypic data that are not in genetic data
dtaPheno <- dtaPheno_raw[which(dtaPheno_raw$accession %in% accDict$pheno.acc),]
# rename pheno accession to have the same names as gen accession
for(n in 1:nrow(dtaPheno)){
  dtaPheno[n,1] <- accDict[which(dtaPheno[n,1] == accDict$pheno.acc),2]
}
# remove accessions in gen data that are not in pheno data
accs_to_keep <- genTree_rooted$tip.label[!genTree_rooted$tip.label %in% unique(dtaPheno$accession)]
genTree <- drop.tip(genTree_rooted, accs_to_keep)
# check the new tree
#pdf(file = "phylo.tree.accs.common.to.pheno.geno.with.barley.pdf", height = 12, width = 8)
plot.phylo(genTree)
#dev.off()


# looks good

#write.csv(dtaPheno, file = "dtapheno_clean.csv", row.names = FALSE)

#Calculate patristic distances (pairwise branch length distances) and transpose them into ordination space via PCoA: 

# Note: patristic distance is similar to cophenetic distance
pat_dist <- adephylo::distTips(genTree, tips = "all", method = c("patristic"), useC = TRUE)
# make PCoA from the pairwise patristic distances 
res_pcoa <- ape::pcoa(pat_dist)

#Check out the biplot:

biplot(res_pcoa, dir.axis1=-1, dir.axis2=-1)



#Check the explained variation (Relative_eig) of each PCo:

res_pcoa$values


# The first 3 PCos explain ~90% of the variation and moreover, after PCo3 there is a large drop in Relative_eig (from 0.12 to 0.04). Therefore, the first 3 PCos will be extracted to represent the phylogenetic component 

dta=dtaPheno 


# match the names in the dta table and the PCos
dta <- dta[match(names(res_pcoa$vectors[,1]),dta$accession),]
# add PCos to dta
dta$PCo1 <- res_pcoa$vectors[,1]
dta$PCo2 <- res_pcoa$vectors[,2]
dta$PCo3 <- res_pcoa$vectors[,3]

# convert lifeform to factor
dta$life_form <- as.factor(dta$life_form)
# check
head(dta)

#rename lifeform
names(dta)[5] <-"lifeform"

# write.csv(dta, file = "25_traits_blups_with_pcos.csv", row.names = FALSE)


# Looks good


# Fitting LMs

# DRY SHOOT BIOMASS

# run lm and check if residuals are normally distributed and homogeneous:

# Here, 4 models will be fitted:

#- m0: raw model fitting lifeform to shoot_drybiomass without correcting for phylogenetic relationships
#- m1: the same model but correct for phylogenetic relationships by including PCo1 in the model
#- m2: the same model but correct for phylogenetic relationships by including PCo1-2 in the model
#- m3: the same model but correct for phylogenetic relationships by including PCo1-3 in the model


res.lm0 <- lm(sb.dw ~ lifeform, data = dta)
res.lm1 <- lm(sb.dw ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(sb.dw ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(sb.dw ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


# Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)

# compare life history 
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

# There is no statistical way (not that I am aware) to compare AICs, but a common rule of thumb is the following (see [Burnham et al., 2004](https://journals.sagepub.com/doi/abs/10.1177/0049124104268644)):

# The 'best' model is the one with minimum AIC, however

#- if AICi - AICmin is < 2, the two models are hardly distinguishable, little support for AICmin over AICi. This is the case for res.lm3 vs res.lm2: 195.2985 - 193.4103 = 1.8882 
#- if AICi - AICmin is between 2 and 4, model AICmin is preferable, but model AICi is still strongly supported. 
#- if AICi - AICmin is between 4 and 7, model AICmin is clearly better
#- if AICi - AICmin is >10, model AICi is rubbish compared to model AICmin. This is the case for res.lm1 vs res.lm2: 206.3670 - 193.4103 = 12.9567 

# Following this rule of thumb I can say that not considering the genetic structure in the comparison of 
# dry shoot biomass between annuals and perennials leads to biased statistical results. Models m2 and m3 are similar. 
# I would argue that m2 is the preferred one, because (1) is still has the lowest AIC and (2) it is the simplest model (parsimony). 
# Therefore, let's have a look at the raw and the 'best' model:


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test

res.lm2 <- lm(sb.dw ~ lifeform + PCo1 + PCo2, data = dta)


#  note: this is the same as res.lm2 <- glm(sb.dw ~ lifeform + PCo1 + PCo2, data = dta) 
#  The difference is that glm is fitted via maximum-likehood and lm with the standard least-squares method.
#  Maximum-likehood fitted models do not estimate variation, hence, you will get a deviance table if you put it
#  into aov or anova. If your variables are normally distributed, you do not really need glm, lm works 
#  just as well in that case. The advantage is, that you get an estimator of variance from lm, i.e. sums of squares.
#  Then you can compare the variation of your explanatory variables to the overall variation in the experiment, or
#  in other words, you can estimate the explained variation of each of your independent variables. That is what I do here,
#  after I check for normality and heterogenity of residuals.
#  assumptions met?

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))

#write.csv(anova.tab, file = "sb_dw.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted

# Visualize plots of corrected and uncorrected for phylogeny
dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$sb.dw),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()


# It can be seen that the variation is reduced, when phylogenetic relationship is considered and the outlier (wild barley) disappears. Wild barley is still the species with the highest dry shoot biomass (check res.lm2$fitted.values), but not as extreme as before.

# The difference between the two models does not appear to be very large from the boxplots, but it is enough to render the model from clearly significant (p~.006; i.e. high confidence that the observed difference of dry shoot biomass between annuals and perennial is not random) to maybe less significant (p~0.030; with low confidence i.e. the difference of dry shoot biomass between annuals and perennials 
# appears to be a random result rather than a true effect from the life history).


# estimate effect sizes

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


################################################################################


#FLAG LEAF AREA 

res.lm0 <- lm(fla ~ lifeform, data = dta)
res.lm1 <- lm(fla ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(fla ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(fla ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)



#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)


# compare life history 
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(fla ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))

#write.csv(anova.tab, file = "fla.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted




#Plot fitted values to see how including genetic structure changes the fla values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$fla),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()


#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#LEAF LENGTH

res.lm0 <- lm(ll ~ lifeform, data = dta)
res.lm1 <- lm(ll ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(ll ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(ll ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)

# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(ll ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "ll.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the ll values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$ll),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#estimate effect sizes

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#LEAF WIDTH

res.lm0 <- lm(lw ~ lifeform, data = dta)
res.lm1 <- lm(lw ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(lw ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(lw ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)

# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(lw ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "lw.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the lw values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$lw),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()




#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#SPECIFIC LEAF AREA 

res.lm0 <- lm(sla ~ lifeform, data = dta)
res.lm1 <- lm(sla ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(sla ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(sla ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)
summary(res.lm3)#model selected

# compare life history
emmeans(res.lm3, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm3 <- lm(sla ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)
hist(res.lm3$residuals) #normally distributed
car::qqPlot(res.lm3)
plot(res.lm3, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm3, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "sla.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   PCo3
ss["PCo3"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"], ss["PCo3"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm3)$r.squared

summary(res.lm3)$adj.r.squared #use adjusted




#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$sla),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm3$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()




#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#PLANT HEIGHT

res.lm0 <- lm(hgt ~ lifeform, data = dta)
res.lm1 <- lm(hgt ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(hgt ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(hgt ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)

# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(hgt ~ lifeform + PCo1 + PCo2, data = dta)
hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))

#write.csv(anova.tab, file = "hgt.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the hgt values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$hgt),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()




#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#CULM DIAMETER @BASE (AT HARVEST)

res.lm0 <- lm(cd.base ~ lifeform, data = dta)
res.lm1 <- lm(cd.base ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(cd.base ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(cd.base ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)



#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(cd.base ~ lifeform + PCo1, data = dta)
hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "cd_base.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$cd.base),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()


#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#SHOOT BIOMASS AT HARVEST

res.lm0 <- lm(sb.har ~ lifeform, data = dta)
res.lm1 <- lm(sb.har ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(sb.har ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(sb.har ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)



#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(sb.har ~ lifeform + PCo1, data = dta)

hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "sb.har.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the sb.har values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$sb.har),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#THOUSAND GRAIN WEIGHT 

res.lm0 <- lm(tgw ~ lifeform, data = dta)
res.lm1 <- lm(tgw ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(tgw ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(tgw ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)


# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(tgw ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "tgw.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the tgw values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$tgw),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#SEED AREA 

res.lm0 <- lm(seed.area ~ lifeform, data = dta)
res.lm1 <- lm(seed.area ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(seed.area ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(seed.area ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)


emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(seed.area ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "seed.area.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the seed area values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$seed.area),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()




#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#SEED WIDTH

res.lm0 <- lm(seed.width ~ lifeform, data = dta)
res.lm1 <- lm(seed.width ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(seed.width ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(seed.width ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)


# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(seed.width ~ lifeform + PCo1 + PCo2, data = dta)

hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "seed.width.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$seed.width),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#SEED LENGTH

res.lm0 <- lm(seed.length ~ lifeform, data = dta)
res.lm1 <- lm(seed.length ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(seed.length ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(seed.length ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)
summary(res.lm2)#model selected
summary(res.lm3)


# compare life history
emmeans(res.lm2, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm2 <- lm(seed.length ~ lifeform + PCo1 + PCo2, data = dta)


hist(res.lm2$residuals) #normally distributed
car::qqPlot(res.lm2)
plot(res.lm2, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm2, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "seed.length.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm2)$r.squared

summary(res.lm2)$adj.r.squared #use adjusted




#Plot fitted values to see how including genetic structure changes the seed length values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$seed.length),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm2$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()




#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#SEED CIRCULARITY

res.lm0 <- lm(seed.circ ~ lifeform, data = dta)
res.lm1 <- lm(seed.circ ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(seed.circ ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(seed.circ ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(seed.circ ~ lifeform + PCo1, data = dta)

hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "seed.cir.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$seed.circ),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#SEED LENGTH WIDTH RATIO

res.lm0 <- lm(seed.lwr ~ lifeform, data = dta)
res.lm1 <- lm(seed.lwr ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(seed.lwr ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(seed.lwr ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(seed.lwr ~ lifeform + PCo1, data = dta)

hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "seed.lwr.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$seed.lwr),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#DAYS TO HEADING 

res.lm0 <- lm(dth.ar ~ lifeform, data = dta)
res.lm1 <- lm(dth.ar ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(dth.ar ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(dth.ar ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(dth.ar ~ lifeform + PCo1, data = dta)


hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "dth.ar.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the dth values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$dth.ar),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#SPIKE LENGTH

res.lm0 <- lm(spl ~ lifeform, data = dta)
res.lm1 <- lm(spl ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(spl ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(spl ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2) 
summary(res.lm3)

# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(spl ~ lifeform + PCo1, data = dta)

hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "spl.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the spl values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$spl),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()


#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#FLORET NUMBER

res.lm0 <- lm(fn ~ lifeform, data = dta)
res.lm1 <- lm(fn ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(fn ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(fn ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)

# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(fn ~ lifeform + PCo1, data = dta)

hist(res.lm3$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "fn.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted




#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$fn),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#REPRODUCTIVE BIOMASS AT HARVEST

res.lm0 <- lm(rb.har ~ lifeform, data = dta)
res.lm1 <- lm(rb.har ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(rb.har ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(rb.har ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)



#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)
summary(res.lm3)#model selected


# compare life history
emmeans(res.lm3, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm3 <- lm(rb.har ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)
hist(res.lm3$residuals) #normally distributed
car::qqPlot(res.lm3)
plot(res.lm3, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm3, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "rb_har.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo1
ss["PCo2"] / sum(ss)
#   PCo1
ss["PCo3"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"], ss["PCo3"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm3)$r.squared

summary(res.lm3)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$rb.har),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm3$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#HARVEST INDEX

res.lm0 <- lm(hi ~ lifeform, data = dta)
res.lm1 <- lm(hi ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(hi ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(hi ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni")
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(hi ~ lifeform + PCo1, data = dta)
hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "hi.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted





#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$hi),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()



#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#FLAG LEAF NITROGEN

res.lm0 <- lm(fl.n ~ lifeform, data = dta)
res.lm1 <- lm(fl.n ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(fl.n ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(fl.n ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(fl.n ~ lifeform + PCo1, data = dta)


hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "fl.n.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted



dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$fl.n),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
fl.n=ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+
  labs(title="",x="", y="Flag leaf nitrogen [%]")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("skyblue1","salmon1"))+
  theme_classic(13)

fl.n


#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#FLAG LEAF CARBON 

res.lm0 <- lm(fl.c ~ lifeform, data = dta)
res.lm1 <- lm(fl.c ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(fl.c ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(fl.c ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)
summary(res.lm2)
summary(res.lm3)#model selected


# compare life history
emmeans(res.lm3, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")



#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm3 <- lm(fl.c ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

hist(res.lm3$residuals) #normally distributed
car::qqPlot(res.lm3)
plot(res.lm3, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm3, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "fl.c.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   PCo2
ss["PCo2"] / sum(ss)
#   PCo3
ss["PCo3"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"], ss["PCo2"], ss["PCo3"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm3)$r.squared

summary(res.lm3)$adj.r.squared #use adjusted




#Plot fitted values to see how including genetic structure changes the fl.c values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$fl.c),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm3$fitted.values)
)
fl.c=ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+
  labs(title="",x="", y="Flag leaf carbon [%]")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("skyblue1","salmon1"))+
  theme_classic(13)
fl.c



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)



#FLAG LEAF C:N RATIO

res.lm0 <- lm(fl.cnr ~ lifeform, data = dta)
res.lm1 <- lm(fl.cnr ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(fl.cnr ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(fl.cnr ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(fl.cnr ~ lifeform + PCo1, data = dta)


hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "fl.cnr.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the fl.cnr values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$fl.cnr),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)#own
fl.cnr=ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+#own
  labs(title="",x="", y="Flag leaf C:N")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("skyblue1","salmon1"))+
  theme_classic(13)
fl.cnr


#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#GRAIN NITROGEN 

res.lm0 <- lm(grn.n ~ lifeform, data = dta)
res.lm1 <- lm(grn.n ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(grn.n ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(grn.n ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)# model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(grn.n ~ lifeform + PCo1, data = dta)


hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "grn.n.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted


#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$grn.n),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
grn.n= ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+#own
  labs(title="",x="", y="Grain nitrogen [%]")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("darkgray", "white"))+
  theme_classic(13)

grn.n



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#GRAIN CARBON

res.lm0 <- lm(grn.c ~ lifeform, data = dta)
res.lm1 <- lm(grn.c ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(grn.c ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(grn.c ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)

#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)


summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")


#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(grn.c ~ lifeform + PCo1, data = dta)

hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "grn.c.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted



#Plot fitted values to see how including genetic structure changes the shoot_drybiomass values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$grn.c),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
grn.c=ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+#own
  labs(title="",x="", y="Grain carbon [%]")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("skyblue1","salmon1"))+
  theme_classic(13)

grn.c



#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)


#GRAIN C:N RATIO

res.lm0 <- lm(grn.cnr ~ lifeform, data = dta)
res.lm1 <- lm(grn.cnr ~ lifeform + PCo1, data = dta)
res.lm2 <- lm(grn.cnr ~ lifeform + PCo1 + PCo2, data = dta)
res.lm3 <- lm(grn.cnr ~ lifeform + PCo1 + PCo2 + PCo3, data = dta)


#Compare the models' fit using Akaike's Information Criterion:

AIC(res.lm0, res.lm1, res.lm2, res.lm3)

summary(res.lm0)
summary(res.lm1)#model selected
summary(res.lm2)
summary(res.lm3)


# compare life history
emmeans(res.lm1, pairwise ~ lifeform, adjust = "bonferroni") 
emmeans(res.lm0, pairwise ~ lifeform, adjust = "bonferroni")

#check if residuals of the selected model is normally distributed and homogeneous 

# statistical test
res.lm1 <- lm(grn.cnr ~ lifeform + PCo1, data = dta)


hist(res.lm1$residuals) #normally distributed
car::qqPlot(res.lm1)
plot(res.lm1, which = 1)
#   --> fine, continue
(anova.tab <- car::Anova(res.lm1, type = "II"))   # creates the ANOVA table
# extract sums of squares and name them
(ss <- anova.tab$`Sum Sq`)
(names(ss) <- rownames(anova.tab))


#write.csv(anova.tab, file = "grn.cnr.csv")


# explained variation (marginal R² in mixed model lingo) of 
#   lifeform:
ss["lifeform"] / sum(ss)
#   PCo1
ss["PCo1"] / sum(ss)
#   residuals (unexplained)
ss["Residuals"] / sum(ss)


# total explained variation of the experimental factors
sum(ss["lifeform"], ss["PCo1"]) / sum(ss)
# which is equivalent to R² (with some, I guess, rounding difference)
summary(res.lm1)$r.squared

summary(res.lm1)$adj.r.squared #use adjusted

#Plot fitted values to see how including genetic structure changes the grn.cnr values:

dta_plot <- rbind(data.frame(acc = dta$accession,
                             Genetic_structure="uncorrected",
                             lifeform = dta$lifeform,
                             value = dta$grn.cnr),
                  data.frame(acc = dta$accession,
                             Genetic_structure="corrected",
                             lifeform = dta$lifeform,
                             value = res.lm1$fitted.values)
)
grn.cnr=ggplot(data=dta_plot, aes(x=lifeform, y=value, fill=Genetic_structure)) +
  geom_boxplot()+#own
  labs(title="",x="", y="Grain C:N")+ #x= Lifespan if required 
  scale_fill_manual(name = "Genetic structure",
                    labels = c("corrected"="Corrected", "uncorrected"="Uncorrected"),
                    values = c("skyblue1","salmon1"))+
  theme_classic(13)

grn.cnr


#effect size

#for corrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="corrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)

#for uncorrected
dta_plot.clean <- dta_plot %>% filter(Genetic_structure=="uncorrected")
dta_plot.clean %>% cohens_d(value ~ lifeform, var.equal = FALSE, hedges.correction = TRUE, 
                            ci=TRUE, conf.level = 0.95,
                            ci.type = "perc",
                            nboot = 1000)




# Alternative script but without the effect size estimates 

## simplified script - I personally prefer to first start with the above which allows me to manually investigate the models per trait step by step




library(ape)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(car)
library(adephylo)

############################################################
# 1. DATA + TREE
############################################################

#genTree_raw <- read.tree("../dataset/06_res---accession_based_ML_tree.newick")
genTree_raw <- read.tree("../../../studies/PhylogeneticTree/resources/06_res---accession_based_ML_tree.newick")

genTree_rooted <- root.phylo(genTree_raw, node = 92)

dtaPheno_raw <- read.csv("../../da-00_blup_estimates/dataset/02_blup_estimates_all_25_traits_processed.csv")

missing.traits <- c("Hmut_6547","Hcor_90056","Hmur_6544","Hcom_1204")
dtaPheno_raw <- dtaPheno_raw[!dtaPheno_raw$accession %in% missing.traits,]

#accDict <- read.csv("../dataset/03_pheno-gene_dictionary_new.csv")
accDict <- read.csv("../../../studies/PhenoGeneDictionary/resources/03_pheno-gene_dictionary_new.csv")

accDict <- accDict[!is.na(accDict$gene.acc),]

dtaPheno <- dtaPheno_raw[dtaPheno_raw$accession %in% accDict$pheno.acc,]

for(i in 1:nrow(dtaPheno)){
  dtaPheno[i,1] <- accDict[which(dtaPheno[i,1] == accDict$pheno.acc),2]
}

accs_drop <- genTree_rooted$tip.label[
  !genTree_rooted$tip.label %in% unique(dtaPheno$accession)
]

genTree <- drop.tip(genTree_rooted, accs_drop)

############################################################
# 2. PCoA PHYLOGENY
############################################################

pat_dist <- adephylo::distTips(genTree, tips="all", method="patristic", useC=TRUE)
res_pcoa <- ape::pcoa(pat_dist)

dta <- dtaPheno
dta <- dta[match(names(res_pcoa$vectors[,1]), dta$accession),]

dta$PCo1 <- res_pcoa$vectors[,1]
dta$PCo2 <- res_pcoa$vectors[,2]
dta$PCo3 <- res_pcoa$vectors[,3]

names(dta)[names(dta) == "life_form"] <- "lifeform"
dta$lifeform <- as.factor(dta$lifeform)

############################################################
# 3. TRAITS + ORDER + LABELS
############################################################

trait_order <- c(
  "fla","ll","lw","hgt","sb.dw","cd.base","sb.har","sla","fl.n","fl.c",
  "fl.cnr","dth.ar","fn","spl","rb.har","grn.n","grn.c","grn.cnr",
  "seed.length","seed.width","seed.lwr","seed.area","tgw","seed.circ","hi"
)

trait_labels <- c(
  fla="Flag leaf area",
  ll="Flag leaf length",
  lw="Flag leaf width",
  hgt="Plant height",
  sb.dw="Dry shoot biomass",
  cd.base="Stem diameter at base",
  sb.har="Shoot biomass at harvest",
  sla="Specific leaf area",
  fl.n="Flag leaf nitrogen",
  fl.c="Flag leaf carbon",
  fl.cnr="Flag leaf C:N ratio",
  dth.ar="Days to flowering",
  fn="Floret number",
  spl="Spike length",
  rb.har="Reproductive biomass at harvest",
  grn.n="Grain nitrogen",
  grn.c="Grain carbon",
  grn.cnr="Grain C:N ratio",
  seed.length="Grain length",
  seed.width="Grain width",
  seed.lwr="Grain L:W ratio",
  seed.area="Grain area",
  tgw="Thousand grain weight",
  seed.circ="Grain circularity",
  hi="Harvest index"
)

############################################################
# 4. STARS FUNCTION
############################################################

get_star <- function(p){
  if(is.na(p)) ""
  else if(p < 0.001) "***"
  else if(p < 0.01) "**"
  else if(p < 0.05) "*"
  else ""
}

############################################################
# 5. ANALYSIS (AIC + MODEL STORAGE + VARIANCE)
############################################################

results <- map_dfr(trait_order, function(tr){
  
  if(!tr %in% names(dta)) return(NULL)
  
  y <- suppressWarnings(as.numeric(dta[[tr]]))
  
  df <- dta %>%
    mutate(y = y) %>%
    filter(is.finite(y), !is.na(y))
  
  if(nrow(df) < 10) return(NULL)
  
  # ---------------- MODELS ----------------
  m0 <- lm(y ~ lifeform, data=df)
  m1 <- lm(y ~ lifeform + PCo1, data=df)
  m2 <- lm(y ~ lifeform + PCo1 + PCo2, data=df)
  m3 <- lm(y ~ lifeform + PCo1 + PCo2 + PCo3, data=df)
  
  models <- list(m0,m1,m2,m3)
  
  best_i <- which.min(sapply(models, AIC))
  best_model <- models[[best_i]]
  
  # ---------------- VARIANCE ----------------
  a <- car::Anova(best_model, type=2)
  
  ss <- a$`Sum Sq`
  names(ss) <- rownames(a)
  total <- sum(ss, na.rm=TRUE)
  
  life_var <- if("lifeform" %in% names(ss)) ss["lifeform"] else 0
  phy_var  <- sum(ss[grep("PCo", names(ss))], na.rm=TRUE)
  resid    <- ss["Residuals"]
  
  # ---------------- TESTS ----------------
  m_life_null <- update(best_model, . ~ . - lifeform)
  p_life <- anova(m_life_null, best_model)$`Pr(>F)`[2]
  
  m_phy_null <- lm(update(formula(best_model), . ~ lifeform), data=df)
  p_phy <- anova(m_phy_null, best_model)$`Pr(>F)`[2]
  
  data.frame(
    trait = tr,
    
    best_model = paste0("m", best_i - 1),
    model_formula = deparse(formula(best_model)),
    
    lifeform_var = life_var/total,
    phylogeny_var = phy_var/total,
    residual_var = resid/total,
    
    p_life = p_life,
    p_phy = p_phy
  )
})

############################################################
# 6. ORDER + LABELS FIX
############################################################

results$trait <- factor(results$trait, levels = trait_order)

results$trait_full <- factor(
  trait_labels[as.character(results$trait)],
  levels = trait_labels[trait_order]
)

results$star_life <- sapply(results$p_life, get_star)
results$star_phy  <- sapply(results$p_phy, get_star)

############################################################
# 7. PLOT DATA
############################################################

plot_df <- results %>%
  dplyr::select(trait_full, lifeform_var, phylogeny_var, residual_var) %>%
  pivot_longer(cols=c(lifeform_var, phylogeny_var, residual_var),
               names_to="source",
               values_to="variance") %>%
  mutate(source = case_when(
    source == "lifeform_var" ~ "Lifeform",
    source == "phylogeny_var" ~ "Phylogeny",
    source == "residual_var" ~ "Residual"
  ))

############################################################
# 8. FINAL PLOT
############################################################

p <- ggplot(plot_df, aes(x=trait_full, y=variance, fill=source)) +
  geom_bar(stat="identity", position="stack") +
  
  geom_text(
    data=results,
    aes(x=trait_full, y=0.95,
        label=paste0(star_life, "/", star_phy)),
    inherit.aes=FALSE,
    size=3
  ) +
  
  scale_fill_manual(values=c(
    "Lifeform"="skyblue",
    "Phylogeny"="lightyellow",
    "Residual"="grey80"
  )) +
  
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1),
    panel.grid.major.x = element_blank()
  ) +
  
  labs(
    x="Traits",
    y="Proportion of Variance Explained",
    fill="Component"
  )
 print(p)
 
 # save plot
 ggsave(
   filename = "../dataset/variance_part_lifehistory_phylogeny_dissert.pdf",
   plot = p,
   width = 14,
   height = 7
 )
 
 