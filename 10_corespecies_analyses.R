##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 10: supplementary analysis - core species - analyses                          #
#                                                                                        #
##########################################################################################

### supplementary analysis based on core species only
### part 2 - analyses

################################################################################
### LIBRARIES
################################################################################

library(tidyverse)
library(corrplot)
library(sf)
library(rnaturalearth)
library(viridis)
library(randomForest)
library(lavaan)

################################################################################
### LOAD DATA
################################################################################

#### data for core species analysis ###
load("BBS_cores_final_averagedyears.RData") 

# shorter name

bbs <- bbs_cores_summed
rm(bbs_cores_summed)

### original data (main analysis) ###
load("BBS_variables_averagedyears.RData")    

# rename

bbs_original <- bbs_summed
rm(bbs_summed)

################################################################################
### 1. COMPARE EXTINCTION FOR CORE SPECIES VS ORIGINAL (BETWEEN SINGLE YEARS)
################################################################################

par(mar = c(5.1, 4.3, 4.1, 2.1))

range(bbs$ext_prob)
range(bbs$col_prob)
range(bbs_original$ext_prob)
range(bbs_original$col_prob)

### EXTINCTION ###

plot(bbs_original$ext_prob, bbs$ext_prob, pch = 20, 
     xlab = "extinction probability original analysis",
     ylab = "extinction probability core species only", 
     xlim = c(0,0.30), ylim = c(0,0.30))
abline(0, 1, lwd = 3, col = "grey60", lty = 2)

cor.test(bbs_original$ext_prob, bbs$ext_prob) # 0.7013021
text(0.05, 0.27, "r = 0.70")

### COLONIZATION ###

plot(bbs_original$col_prob, bbs$col_prob, pch = 20, 
     xlab = "colonization probability original analysis",
     ylab = "colonization probability core species only", 
     xlim = c(0,0.32), ylim = c(0,0.32))
abline(0, 1, lwd = 3, col = "grey60", lty = 2)

cor.test(bbs_original$col_prob, bbs$col_prob) # 0.6943847 
text(0.05, 0.30, "r = 0.69")

################################################################################
### 2. MAPS
################################################################################

# Load world data and transform to Albers equal-area projection
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_transform(crs = "+proj=aea +lat_1=29.5 +lat_2=45.5 +lat_0=23 +lon_0=-96")

# Transform data to sf and apply the Albers equal-area projection
bbs_sf <- st_as_sf(bbs, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = st_crs(world))

#########################
## ext probability
#########################

summary(bbs$ext_prob)

# shifted scale for better visibility
ggplot(data = world) +
  geom_sf(fill = "grey50", color = "grey50") +
  geom_sf(data = bbs_sf, aes(color = ext_prob), size = 2) +
  scale_color_gradientn(
    colours = rev(inferno(30)),
    breaks = seq(0, 0.3, by = 0.1),
    name = " "
  ) +
  coord_sf(xlim = c(-4000000, 2800000), ylim = c(160000, 6000000), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "(a) extinction probability") +
  theme(text = element_text(size = 22),
        plot.title = element_text(size = 22, hjust = 0, face = "bold"),
        legend.position = c(0.1, 0.24))


# original scale 
ggplot(data = world) +
  geom_sf(fill = "grey50", color = "grey50") +
  geom_sf(data = bbs_sf, aes(color = ext_prob), size = 2) +
  scale_color_gradientn(
    colours = rev(inferno(30)),
    breaks = seq(0, 0.3, by = 0.1),
    limits = c(0, 0.30),                 # <- force full scale
    oob = scales::squish,                # <- keep values within limits
    name = " "
  ) +
  coord_sf(
    xlim = c(-4000000, 2800000),
    ylim = c(160000, 6000000),
    expand = FALSE
  ) +
  labs(x = NULL, y = NULL, title = "(a) extinction probability") +
  theme(
    text = element_text(size = 22),
    plot.title = element_text(size = 22, hjust = 0, face = "bold"),
    legend.position = c(0.1, 0.24)
  )


#########################
## sp. richness
#########################

summary(bbs$sp_rich)
summary(bbs_original$sp_rich)

### only original scale 
ggplot(data = world) +
  geom_sf(fill = "grey50", color = "grey50") +
  geom_sf(data = bbs_sf, aes(color = sp_rich), size = 2) +
  scale_color_gradientn(
    colours = rev(viridis(75)),
    breaks = seq(0, 75, by = 15),
    limits = c(0, 75),                 # <- force full scale
    oob = scales::squish,                # <- keep values within limits
    name = " "
  ) +
  coord_sf(xlim = c(-4000000, 2800000), ylim = c(160000, 6000000), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "(b) species richness") +
  theme(text = element_text(size = 22),
        plot.title = element_text(size = 22, hjust = 0, face = "bold"),
        legend.position = c(0.1, 0.24))



################################################################################
### 3. analogy of FIG. 4 in main text 
################################################################################

par(mar = c(5.1, 4.3, 4.1, 2.1))

################################################
### A
################################################

plot(bbs$sp_rich, bbs$ext_prob, 
     xlim = c(0,80), ylim =c (0,0.15), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     # xlab = "species richness", ylab = "extinction/colonization probability",
     xlab = "", ylab = "",
     cex.lab = 1.5,
     col = adjustcolor("red", alpha.f = 0.3))
axis(1, at = seq(0, 80, by = 20), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.15, by = 0.05), pos = 0, cex.axis = 1.5)

points(bbs$sp_rich, bbs$col_prob, 
       col = adjustcolor("blue", alpha.f = 0.3), 
       pch = 20)

cor.test(bbs$sp_rich, bbs$ext_prob) # -0.33
text(68, 0.14, "r = -0.33", cex = 1.5, col = "red")

cor.test(bbs$sp_rich, bbs$col_prob) # -0.36
text(68, 0.12, "r = -0.36", cex = 1.5, col = "blue")

### GLM ext ###
####################################
glm1 <- glm(ext_prob ~ sp_rich, family = quasibinomial(link = "logit"), data = bbs)   

summary(glm1)
1 - (glm1$deviance / glm1$null.deviance)  
anova(glm1, test = "F")

new_sp <- seq(min(bbs$sp_rich-2),
              max(bbs$sp_rich+2), length.out = 300)
pred <- predict(glm1, newdata = data.frame(sp_rich = new_sp), type = "response")
lines(new_sp, pred, col = "red", lwd = 2)
newdata <- data.frame(sp_rich = new_sp)
pred_link <- predict(glm1, newdata, type = "link", se.fit = TRUE)
pred_fit <- plogis(pred_link$fit)
pred_upper <- plogis(pred_link$fit + 1.96 * pred_link$se.fit)
pred_lower <- plogis(pred_link$fit - 1.96 * pred_link$se.fit)
polygon(c(new_sp, rev(new_sp)),
        c(pred_lower, rev(pred_upper)),
        col = adjustcolor("red", alpha.f = 0.25), 
        border = NA)

### GLM col ###
####################################
glm2 <- glm(col_prob ~ sp_rich, family = quasibinomial(link = "logit"), data = bbs)     

summary(glm2)
1 - (glm2$deviance / glm2$null.deviance)  
anova(glm2, test = "F")

new_sp <- seq(min(bbs$sp_rich-2),
              max(bbs$sp_rich+2), length.out = 300)
pred <- predict(glm2, newdata = data.frame(sp_rich = new_sp), type = "response")
lines(new_sp, pred, col = "blue", lwd = 2)
newdata <- data.frame(sp_rich = new_sp)
pred_link <- predict(glm2, newdata, type = "link", se.fit = TRUE)
pred_fit <- plogis(pred_link$fit)
pred_upper <- plogis(pred_link$fit + 1.96 * pred_link$se.fit)
pred_lower <- plogis(pred_link$fit - 1.96 * pred_link$se.fit)
polygon(c(new_sp, rev(new_sp)),
        c(pred_lower, rev(pred_upper)),
        col = adjustcolor("blue", alpha.f = 0.25), 
        border = NA)

################################################
### B
################################################

plot(bbs$SrelativeToPool, bbs$ext_prob, 
     xlim = c(0,1), ylim =c (0,0.15), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     # xlab = "S/S*", ylab = "extinction/colonization probability",
     xlab = "", ylab = "",
     cex.lab = 1.5,
     col = adjustcolor("red", alpha.f = 0.3))
axis(1, at = seq(0, 1, by = 0.25), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.15, by = 0.05), pos = 0, cex.axis = 1.5)

points(bbs$SrelativeToPool, bbs$col_prob, 
       col = adjustcolor("blue", alpha.f = 0.3), 
       pch = 20)

cor.test(bbs$SrelativeToPool, bbs$ext_prob) # -0.41
text(0.8, 0.15, "r = -0.41", cex = 1.5, col = "red")

cor.test(bbs$SrelativeToPool, bbs$col_prob) # -0.42
text(0.8, 0.135, "r = -0.42", cex = 1.5, col = "blue")


### GLM ext ### 
glm3 <- glm(ext_prob ~ SrelativeToPool, family = quasibinomial(link = "logit"), data = bbs)          

summary(glm3)
1 - (glm3$deviance / glm3$null.deviance)  
anova(glm3, test = "F")

new_srelative <- seq(min(bbs$SrelativeToPool) - 0.03,
                     max(bbs$SrelativeToPool) + 0.03, length.out = 300)
pred <- predict(glm3, newdata = data.frame(SrelativeToPool = new_srelative), type = "response")
lines(new_srelative, pred, col = "red", lwd = 2)
newdata <- data.frame(SrelativeToPool = new_srelative)
pred_link <- predict(glm3, newdata, type = "link", se.fit = TRUE)
pred_fit <- plogis(pred_link$fit)
pred_upper <- plogis(pred_link$fit + 1.96 * pred_link$se.fit)
pred_lower <- plogis(pred_link$fit - 1.96 * pred_link$se.fit)
polygon(c(new_srelative, rev(new_srelative)),
        c(pred_lower, rev(pred_upper)),
        col = adjustcolor("red", alpha.f = 0.25), 
        border = NA)

### GLM col ### 
glm4 <- glm(col_prob ~ SrelativeToPool, family = quasibinomial(link = "logit"), data = bbs) 

summary(glm4)
1 - (glm4$deviance / glm4$null.deviance)  
anova(glm4, test = "F")

new_srelative <- seq(min(bbs$SrelativeToPool) - 0.03,
                     max(bbs$SrelativeToPool) + 0.03, length.out = 300)
pred <- predict(glm4, newdata = data.frame(SrelativeToPool = new_srelative), type = "response")
lines(new_srelative, pred, col = "blue", lwd = 2)
newdata <- data.frame(SrelativeToPool = new_srelative)
pred_link <- predict(glm4, newdata, type = "link", se.fit = TRUE)
pred_fit <- plogis(pred_link$fit)
pred_upper <- plogis(pred_link$fit + 1.96 * pred_link$se.fit)
pred_lower <- plogis(pred_link$fit - 1.96 * pred_link$se.fit)
polygon(c(new_srelative, rev(new_srelative)),
        c(pred_lower, rev(pred_upper)),
        col = adjustcolor("blue", alpha.f = 0.25), 
        border = NA)

################################################
### C
################################################

plot(sp_rich ~ ndvi, data = bbs,
     pch = 19,
     xlim = c(0,1.05), ylim = c(0,72),
     xlab = "NDVI", ylab = "species richness", 
     cex.lab = 1.5, cex.axis = 1.5, main = "",
     xaxt = "n", yaxt = "n", bty = "n",
     col = rev(inferno(30))[bbs$ext_prob*100])
axis(1, at = seq(0, 1, by = 0.2), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 72, by = 10), pos = 0, cex.axis = 1.5)

m1 <- lm(log(sp_rich) ~ log(ndvi), data = bbs)
newdat <- data.frame(ndvi = seq(0, max(bbs$ndvi, na.rm = T) + 0.05, length.out = 200))   
newdat$fit <- exp(predict(m1, newdata = newdat))
lines(newdat$ndvi, newdat$fit, col = "grey", lwd = 5)

#### LEGEND ####

colors <- rev(inferno(100))
y_ticks <- seq(2, 22, length.out = length(colors))  # Define gradient y-axis positions
x_bar <- 0.8  # x position for the gradient bar
bar_width <- 0.05  # Width of the gradient bar
# Draw the gradient bar
for (i in 1:(length(y_ticks) - 1)) {
  rect(x_bar, y_ticks[i], x_bar + bar_width, y_ticks[i + 1], 
       col = colors[i], border = NA)  # Draw gradient rectangles
}

text(0.91, 8.66,"0.1", cex = 1.2)
text(0.91, 15.33,"0.2", cex = 1.2)
text(0.91, 22,"0.3", cex = 1.2)

text(0.95, 30,"extinction", cex = 1.2)
text(0.94, 26,"probability", cex = 1.2)

########################################
# GLM for C
########################################

# remove NAs and rescale predictors
bbs_models <- bbs %>% 
  na.omit() %>% 
  mutate(ndvi_sc = scale(ndvi),
         sp_rich_sc = scale(sp_rich))

glm5 <- glm(ext_prob ~ sp_rich_sc + ndvi_sc, family = quasibinomial(link = "logit"), data = bbs_models)          
summary(glm5)
1 - (glm5$deviance / glm5$null.deviance)  
anova (glm5, test = "F")

################################################################################
### 4. CORRPLOT 
################################################################################

par(mar=c(0,0,0,0))

names(bbs)

corr_matrix <- cor(bbs[,c("ext_prob", "col_prob",
                          "lat" ,"lon","ndvi", "seasonality", 
                          "sp_rich", "tot_abun", "mean_abun", "mean_logabun", 
                          "dominance_rel", "rarity_singl", "rarity_5", 
                          "variability","residuals_S_NDVI","SrelativeToPool" )], 
                   use = "na.or.complete", method = "spearman") 

colnames(corr_matrix) <- rownames(corr_matrix) <- c( "extinction probability core species","colonization probability core species",
                                                     "latitude" , "longitude","NDVI", "NDVI seasonality", 
                                                     "species richness", "total abundance", "arithmetic mean pop. size", "geometric mean pop. size", 
                                                     "relative dominance", "proportion of singletons", "proportion of rare species", 
                                                     "population variability","residuals of S ~ NDVI", "proportion of species pool")

corrplot(corr_matrix, method = 'circle', diag = T, tl.col = 'black',  
         type = "full", font = 1, tl.srt = 45)                        # type = "upper" - original type     


### add significance crosses ###

# function for significance calculation
fun.p.mat <- function(data, ...) {
  mat <- as.matrix(data)
  n <- ncol(data)
  p_mat<- matrix(NA, n, n)
  diag(p_mat) <- 0
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      tmp <- cor.test(data[, i], data[, j], na.rm = T, ...)
      p_mat[i, j] <- p_mat[j, i] <- tmp$p.value
    }
  }
  colnames(p_mat) <- rownames(p_mat) <- colnames(data)
  p_mat
}

data.corrplot <- as.matrix(bbs[,c("ext_prob", "col_prob",
                                  "lat" ,"lon","ndvi", "seasonality", 
                                  "sp_rich", "tot_abun", "mean_abun", "mean_logabun", 
                                  "dominance_rel", "rarity_singl", "rarity_5", 
                                  "variability","residuals_S_NDVI","SrelativeToPool" )])
data.corrplot[which(is.nan(data.corrplot))] <- NA
p.mat <- fun.p.mat(data.corrplot, method = "spearman")   
colnames(p.mat) <- rownames(p.mat) <- colnames(corr_matrix)

corrplot(corr_matrix, method = 'circle', diag = F, tl.col = 'black',  
         type = "full", font = 1, tl.srt = 90, mar = c(0,1,0,1),
         p.mat = p.mat, sig.level = 0.01,  cl.cex = 1.3, cl.align.text = "l") 


################################################################################
### 5. RANDOM FOREST 
################################################################################

#################################################
## a RANDOM FOREST CORES, SINGLETONS INCLUDED 
#################################################

par(mar = c(5.1, 11, 4.1, 4))

rf_extprob <- randomForest(
  ext_prob ~ ndvi + seasonality + tot_abun + mean_logabun + residuals_S_NDVI + sp_rich +          
    rarity_singl + rarity_5 + dominance_rel + variability,
  data = na.omit(bbs), 
  ntree = 50000,
  importance = TRUE)

importance_extprob <- importance(rf_extprob, type = 1)[, 1]  # %IncMSE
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

legend(100, 4,
       legend = c( "species abundance distribution", "environment", "species richness relative to NDVI", "population dynamics" ),
       fill = c("lightsalmon","#7570b3","#1b9e77","#e7298a"),
       cex = 0.9, border = F)


#################################################
## b - RANDOM FOREST CORES, SINGLETONS EXCLUDED  
#################################################

rf_extprob2 <- randomForest(
  ext_prob_nosingl ~ ndvi + seasonality + tot_abun + mean_logabun + residuals_S_NDVI + sp_rich +          
    rarity_5 + dominance_rel + variability,
  data = na.omit(bbs), 
  ntree = 50000,
  importance = TRUE)

importance_extprob2 <- importance(rf_extprob2, type = 1)[, 1]  # %IncMSE
rm(rf_extprob2)

# results to dataframe for plotting
importance_summary_extprob2 <- data.frame(
  variable = c("NDVI", "NDVI seasonality",  "total abundance", "geom. mean pop. size", "residuals of S ~ NDVI", "species richness",
               "proportion of rare species", "relative dominance", "population variability"),
  importance = importance_extprob2,
  category = c("environment", "environment",  "species abundance distribution", "species abundance distribution", "species richness relative to NDVI", "species abundance distribution", 
               "species abundance distribution", "species abundance distribution", "population dynamics")
)
print(importance_summary_extprob2)



### PLOT 

# define colors
importance_summary_extprob2 <- importance_summary_extprob2 %>%
  mutate(color = case_when(category == "environment" ~ "#7570b3",
                           category == "species richness relative to NDVI" ~ "#1b9e77",
                           category == "species abundance distribution" ~ "lightsalmon",
                           category == "population dynamics" ~ "#e7298a"
  ))


barplot(sort(importance_summary_extprob2$importance), horiz = T, border = NA,
        main = "(b) extinction prob., singletons excluded", sub = "variable importance: decrease of out-of-bag MSE",
        cex.main = 1.4,
        xaxt = "n",
        names.arg = importance_summary_extprob2$variable[order(importance_summary_extprob2$importance)],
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
barplot(sort(importance_summary_extprob2$importance),horiz = T,border = NA,
        col = importance_summary_extprob2$color[order(importance_summary_extprob2$importance)],
        xaxt = "n",
        las = 2, add = T)     # horizontal labels

legend(100, 4,
       legend = c( "species abundance distribution", "environment", "species richness relative to NDVI", "population dynamics" ),
       fill = c("lightsalmon","#7570b3","#1b9e77","#e7298a"),
       cex = 0.9, border = F)


################################################################################
### 6. SEMs
################################################################################

# prepare data

###################################################
### PREPAIR DATA
###################################################

bbs_sem <- bbs %>%
  dplyr::select(ndvi, ext_prob, ext_prob_nosingl, 
                mean_logabun, variability, sp_rich) %>%
  na.omit() %>% 
  mutate(
    sp_rich = scale(sp_rich),               
    ext_prob = scale(log(ext_prob)) ,                 
    ext_prob_nosingl = scale(log(ext_prob_nosingl)),
    ndvi = scale(ndvi),
    variability = scale(log(variability)),
    mean_logabun = scale(mean_logabun)
  )

###################################################
### FIT MODELS 
###################################################

###############################
# a. singletons included 
###############################

### 1. model 
sem_prob1 <- '
  ext_prob        ~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
  mean_logabun    ~ ndvi
'

fit_sem1 <- sem(sem_prob1, data = bbs_sem)

summary(fit_sem1, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 2. exclude ndvi -> mean_logabun
sem_prob2 <- '
  ext_prob        ~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
'

fit_sem2 <- sem(sem_prob2, data = bbs_sem)

summary(fit_sem2, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 3. exclude ndvi -> ext_prob
sem_prob3 <- '
  ext_prob        ~ mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
'

fit_sem3 <- sem(sem_prob3, data = bbs_sem)

summary(fit_sem3, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)

### modification indices 

modindices(fit_sem3, sort.=TRUE, minimum.value=10)


### 4. add covariance variability ~~ sp_rich

sem_prob4 <- '
  ext_prob        ~ mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
  variability ~~    sp_rich
'

fit_sem4 <- sem(sem_prob4, data = bbs_sem)

summary(fit_sem4, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)



###############################
# b. singletons excluded 
###############################

### one route 0 value of ext_prob_singlexclud
which(bbs$ext_prob_nosingl==0)

bbs_sem2 <- bbs[-560,] %>%
  dplyr::select(ndvi, ext_prob, ext_prob_nosingl, 
                mean_logabun, variability, sp_rich) %>%
  na.omit() %>% 
  mutate(
    sp_rich = scale(sp_rich),               
    ext_prob = scale(log(ext_prob)) ,                 
    ext_prob_nosingl = scale(log(ext_prob_nosingl)),
    ndvi = scale(ndvi),
    variability = scale(log(variability)),
    mean_logabun = scale(mean_logabun)
  )

### 1. model 
sem_prob_singlexcl1 <- '
  ext_prob_nosingl~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
  mean_logabun    ~ ndvi
'

fit_sem5 <- sem(sem_prob_singlexcl1, data = bbs_sem2)

summary(fit_sem5, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 2. exclude ndvi -> mean_logabun
sem_prob_singlexcl2 <- '
  ext_prob_nosingl        ~ ndvi + mean_logabun + variability + sp_rich
  variability             ~ ndvi
  sp_rich                 ~ ndvi
'

fit_sem6 <- sem(sem_prob_singlexcl2, data = bbs_sem2)

summary(fit_sem6, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 3. exclude ndvi -> ext_prob_nosingl
sem_prob_singlexcl3 <- '
  ext_prob_nosingl        ~ mean_logabun + variability + sp_rich
  variability             ~ ndvi
  sp_rich                 ~ ndvi
'

fit_sem7 <- sem(sem_prob_singlexcl3, data = bbs_sem2)

summary(fit_sem7, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### modification indices 

modindices(fit_sem7, sort.=TRUE, minimum.value=10)


### 4. add covariance variability ~~ sp_rich

sem_prob_singlexcl4 <- '
  ext_prob_nosingl        ~ mean_logabun + variability + sp_rich
  variability             ~ ndvi
  sp_rich                 ~ ndvi
  variability         ~~    sp_rich
'

fit_sem8 <- sem(sem_prob_singlexcl4, data = bbs_sem2)

summary(fit_sem8, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


