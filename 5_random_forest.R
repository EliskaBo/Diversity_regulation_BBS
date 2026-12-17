##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 5: random forest analyses                                                     #
#                                                                                        #
##########################################################################################


################################################################################
### LIBRARIES
################################################################################

library(tidyverse)
library(viridis)
library(randomForest)


################################################################################
### LOAD DATA
################################################################################

load("BBS_variables_averagedyears.RData")   


################################################################################
### DEFINE MARGINS OF PLOTS
################################################################################

par(mar = c(5.1, 11, 4.1, 4))


################################################################################
### 1. EXTINCTION PROBABILITY RAW DATA (SINGLETONS INCLUDED)
################################################################################

rf_extprob <- randomForest(
              ext_prob ~ ndvi + seasonality + tot_abun + mean_logabun + residuals_S_NDVI + sp_rich +          
                         rarity_singl + rarity_5 + dominance_rel + variability,
  data = na.omit(bbs_summed), 
  ntree = 50000,
  importance = TRUE)

importance_extprob <- importance(rf_extprob, type = 1)[, 1]  # %IncMSE; differ slightly for every run! 
rm(rf_extprob)

# results to dataframe for plotting
importance_summary_extprob <- data.frame(
  variable = c("NDVI", "NDVI seasonality",  "total abundance", "geom. mean pop. size", "residuals of S ~ NDVI", "species richness",
               "proportion of singletons","proportion of rare species", "relative dominance", "population variability"),
  importance = importance_extprob,
  category = c("environment", "environment",  "species abundance distribution", "species abundance distribution", "species richness relative to NDVI", "species abundance distribution", 
               "species abundance distribution" , "species abundance distribution", "species abundance distribution", "population dynamics")
)
print(importance_summary_extprob)



### PLOT 

# define colors
importance_summary_extprob <- importance_summary_extprob %>%
  mutate(color = case_when(category == "environment" ~ "#7570b3",
                           category == "species richness relative to NDVI" ~ "#1b9e77",
                           category == "species abundance distribution" ~ "lightsalmon",
                           category == "population dynamics" ~ "#e7298a"
  ))


barplot(sort(importance_summary_extprob$importance), horiz = T, border = NA,
        main = "(a) extinction probability", sub = "variable importance: decrease of out-of-bag MSE",
        cex.main = 1.4,
        xaxt = "n",
        names.arg = importance_summary_extprob$variable[order(importance_summary_extprob$importance)],
        las = 2,      # horizontal labels
        xlim = c(0,500))

axis(side = 1, at = c(0, 100, 200, 300, 400, 500), labels = c("0", "100", "200", "300", "400", "500"), pos = -0.3)

abline(v = 0, col = "grey")
abline(v = 100, col = "grey")
abline(v = 200, col = "grey")
abline(v = 300, col = "grey")
abline(v = 400, col = "grey")
abline(v = 500, col = "grey")

# add bars in colors
barplot(sort(importance_summary_extprob$importance),horiz = T,border = NA,
        col = importance_summary_extprob$color[order(importance_summary_extprob$importance)],
        xaxt = "n",
        las = 2, add = T)     # horizontal labels

legend(125, 2.7,
       legend = c( "species abundance distribution", "environment", "species richness relative to NDVI", "population dynamics" ),
       fill = c("lightsalmon","#7570b3","#1b9e77","#e7298a"),
       cex = 0.85, border = F)


################################################################################
### 2. EXTINCTION PROBABILITY SINGLETONS EXCLUDED
################################################################################

rf_extprob_nosingl <- randomForest(
                      ext_prob_nosingl ~ ndvi + seasonality + tot_abun + mean_logabun + residuals_S_NDVI + sp_rich +       
                                         rarity_5 + dominance_rel + variability,
  data = na.omit(bbs_summed), 
  ntree = 50000,
  importance = TRUE)

importance_extprob_nosingl <- importance(rf_extprob_nosingl, type = 1)[, 1]  # %IncMSE; differ slightly for every run! 
rm(rf_extprob_nosingl)

# results to dataframe for plotting
importance_summary_extprob_nosingl <- data.frame(
  variable = c("NDVI", "NDVI seasonality","total abundance", "geom. mean pop. size", "residuals of S ~ NDVI", "species richness", 
               "proportion of rare species", "relative dominance", "population variability"),
  importance = importance_extprob_nosingl,
  category = c("environment", "environment", "species abundance distribution", "species abundance distribution", "species richness relative to NDVI",  "species abundance distribution", 
               "species abundance distribution", "species abundance distribution", "population dynamics")
)
print(importance_summary_extprob_nosingl)


### PLOT 

# define colors
importance_summary_extprob_nosingl <- importance_summary_extprob_nosingl %>%
  mutate(color = case_when(category == "environment" ~ "#7570b3",
                           category == "species richness relative to NDVI" ~ "#1b9e77",
                           category == "species abundance distribution" ~ "lightsalmon",
                           category == "population dynamics" ~ "#e7298a"
  ))


barplot(sort(importance_summary_extprob_nosingl$importance), horiz = T, border = NA,
        main = "(b) extinction probability, singletons excluded", sub = "variable importance: decrease of out-of-bag MSE",
        cex.main = 1.4,
        xaxt = "n",
        names.arg = importance_summary_extprob_nosingl$variable[order(importance_summary_extprob_nosingl$importance)],
        las = 2,      # horizontal labels
        xlim = c(0,500))

axis(side = 1, at = c(0,100,200,300,400,500), labels = c("0","100","200","300","400","500"), pos = -0.3)

abline(v = 0, col = "grey")
abline(v = 100, col = "grey")
abline(v = 200, col = "grey")
abline(v = 300, col = "grey")
abline(v = 400, col = "grey")
abline(v = 500, col = "grey")

# add bars in colors
barplot(sort(importance_summary_extprob_nosingl$importance),horiz = T,border = NA,
        col = importance_summary_extprob_nosingl$color[order(importance_summary_extprob_nosingl$importance)],
        xaxt = "n",
        las = 2, add = T)     # horizontal labels

legend(125, 2.4,
       legend = c( "species abundance distribution", "environment", "species richness relative to NDVI", "population dynamics" ),
       fill = c("lightsalmon","#7570b3","#1b9e77","#e7298a"),
       cex = 0.85, border = F)

