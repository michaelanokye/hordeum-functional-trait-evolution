
## Selection of representative bioclimatic variable per collinear groups

To identify representative environmental predictors from these, we built climatic niche models using generalized linear models (GLMs) implemented in ENMTools (v.1.0; Warren et al., 2021). 


Each model included one variable per group, ensuring that no correlated predictors were used together. This resulted in 1,152 candidate models, representing all possible combinations of variables across groups. 

Model performance was evaluated using Akaike’s Information Criterion (AIC), and the best-fitting model was selected accordingly. 

Refer to the paper on Phylogeny, thermal seasonality, and life history shape trait variation in annual and perennial barley relatives (Anokye et al., 2026, doi: https://doi.org/10.64898/2026.06.02.729615 ), for more details on selecting representative bioclimatic variables. 


## References

Anokye M, Hellwig T, Haraldsson EB, Shüller R, Döring N, Westhoff P, Bucharova A, von Korff M. 2026. Phylogeny, thermal seasonality, and life history shape trait variation in annual and perennial barley relatives (under review).

Warren DL, Matzke NJ, Cardillo M, Baumgartner JB, Beaumont LJ, Turelli M, Glor RE, Huron NA, Simões M, Dinnage R et al. 2021. ENMTools 1.0: An R package for comparative ecological biogeography. Ecography 44: 504–511. 
