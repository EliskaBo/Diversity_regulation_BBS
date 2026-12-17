##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 3: scatterplots, correlation matrix, GLMs                                     #
#                                                                                        #
##########################################################################################

################################################################################
### LIBRARIES
################################################################################

library(dplyr)
library(corrplot)
library(viridis)

################################################################################
### LOAD DATA
################################################################################

# data for main analysis a singletons excluded 
load("BBS_variables_averagedyears.RData")    

# data for main analysis - not average across years 
load("BBS_variables_allyears.RData")

### 3-year bins
load("BBS_for_3yearsbins_supplement_analysis.RData")                            

### only core species 
load("BBS_cores_final_averagedyears.RData")                                


################################################################################
### FIGURE 3 - BALANCE OF COLONIZATION AND EXTINCTION
################################################################################

####################################
# B ext probability ~ col probability - raw data + exclud. singletons
####################################

plot(bbs_summed$ext_prob, bbs_summed$col_prob, cex = 1.5,
     xlim = c(0,0.3), ylim =c (0,0.32), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     #  xlab = "EXTINCTION PROBABILITY", ylab = "COLONIZATION PROBABILITY",
     xlab = "", ylab = "",
     cex.lab = 1.5, col = adjustcolor(viridis(6)[3], alpha.f = 0.3))
axis(1, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)

points(bbs_summed$ext_prob_nosingl, bbs_summed$col_prob_nosingl, 
       cex = 1.5, 
       pch = 18, 
       col = adjustcolor(viridis(6)[5], alpha.f = 0.3))

segments(0, 0, 0.30, 0.30, lwd = 3, col = "grey60", lty = 2)

legend(0.16, 0.06, 
       c("raw data", "sinletons excluded"),
       pch = c(20,18), 
       pt.cex = 1.5, 
       col = c(adjustcolor(viridis(6)[3], alpha.f = 0.5) , adjustcolor(viridis(6)[5], alpha.f = 0.5)),
       bty = "n")        # no box 

cor.test(bbs_summed$ext_prob, bbs_summed$col_prob) # 0.98
text(0.05, 0.30, "r = 0.98", cex = 1.5, col = adjustcolor(viridis(6)[3]))

cor.test(bbs_summed$ext_prob_nosingl, bbs_summed$col_prob_nosingl) # 0.96
text(0.05, 0.275, "r = 0.96", cex = 1.5, col = adjustcolor(viridis(6)[5]))


### corresponding insets - histograms
###################

# raw data
hist(bbs_summed$col_prob - bbs_summed$ext_prob, 
     main = "", xlab = "", ylab = "", 
     breaks = 14, 
     col = c(rep("red", times = 7), rep("blue", times = 7)), 
     border =c(rep("red", times = 7), rep("blue", times = 7)))

# singletons excluded 
hist(bbs_summed$col_prob_nosingl - bbs_summed$ext_prob_nosingl, 
     main = "", xlab = "", ylab = "", 
     breaks = 16, 
     col = c(rep("red", times = 8), rep("blue", times = 8)), 
     border =c(rep("red", times = 8), rep("blue", times = 8)))


####################################
# C ext probability singletons excluded ~ ext probability 
####################################

plot(bbs_summed$ext_prob, bbs_summed$ext_prob_nosingl, 
     xlim = c(0,0.3), ylim =c (0,0.32), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     #   xlab = "EXTINCTION PROBABILITY", ylab = "EXTINCTION PROBABILITY - singletons excluded",
     xlab = "", ylab = "",
     cex.lab = 1.5,
     col = adjustcolor(viridis(6)[1], alpha.f = 0.3),
     cex = 1.5)
axis(1, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)
segments(0, 0, 0.30, 0.30, lwd = 3, col = "grey60", lty = 2)
cor.test(bbs_summed$ext_prob, bbs_summed$ext_prob_nosingl) # 0.94
text(0.05, 0.27, "r = 0.94", cex = 1.5, col = viridis(6)[1])

####################################
# D ext probability ~ col probability - core species and 3-years bins             ZKONTROLOVAT JESTLI FUNGUJE AZ VYTVORIM PRISLUSNE DATASETY
####################################

plot(bbs_3ybins_summed$ext_prob, bbs_3ybins_summed$col_prob, 
     cex = 1.5,
     xlim = c(0,0.4), ylim =c (0,0.4), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     #  xlab = "EXTINCTION PROBABILITY", ylab = "COLONIZATION PROBABILITY",
     xlab = "", ylab = "",
     cex.lab = 1.5, col = adjustcolor(viridis(6)[2], alpha.f = 0.3))
axis(1, at = seq(0, 0.40, by = 0.10), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.40, by = 0.10), pos = 0, cex.axis = 1.5)

points( bbs_cores_summed$ext_prob, bbs_cores_summed$col_prob, 
        cex = 1.5, 
        pch = 18, 
        col = adjustcolor(viridis(6)[4], alpha.f = 0.3))

segments(0, 0, 0.40, 0.40, lwd = 3, col = "grey60", lty = 2)

legend(0.20, 0.07, 
       c("3-years time bins","only core species"),
       pch = c(20,18), 
       pt.cex = 1.5, 
       col = c(adjustcolor(viridis(6)[2], alpha.f = 0.5) , adjustcolor(viridis(6)[4], alpha.f = 0.5)),
       bty = "n")        # no box 


cor.test(bbs_3ybins_summed$ext_prob, bbs_3ybins_summed$col_prob) # 0.76
text(0.06, 0.40, "r = 0.76", cex = 1.5, col = adjustcolor(viridis(6)[2]))

cor.test(bbs_cores_summed$ext_prob, bbs_cores_summed$col_prob) # 0.96
text(0.06, 0.37, "r = 0.96", cex = 1.5, col = adjustcolor(viridis(6)[4]))


### corresponding insets - histograms
###################

# time bins
hist(bbs_3ybins_summed$col_prob - bbs_3ybins_summed$ext_prob, 
     main = "", xlab = "", ylab = "", 
     col = c(rep("red", times = 9), rep("blue", times = 9)), 
     border =c(rep("red", times = 9), rep("blue", times = 9)))

# cores 
hist(bbs_cores_summed$col_prob - bbs_cores_summed$ext_prob, 
     main = "", xlab = "", ylab = "", 
     col = c(rep("red", times = 4), rep("blue", times = 6)), 
     border =c(rep("red", times = 4), rep("blue", times = 6)))


####################################
### A. time series
####################################

routes_without_NA <- setdiff(unique(bbs$SpecificID),
                             unique(bbs$SpecificID[is.na(bbs$sp_rich)]))
routes_without_NA2 <- routes_without_NA[-149]  # out of range

plot(NA, xlim = c(1995, 2019), ylim = c(0, 70), 
     xaxt = "n", yaxt = "n", bty = "n", 
     #     xlab = "Year", ylab = "Species richness", cex.lab = 1.5
     xlab = "", ylab = "", cex.lab = 1.5
)

axis(1, at = seq(1995, 2019, by = 6), pos = 0, cex.axis = 1.5, xlab = "c")
axis(2, at = seq(0, 70, by = 10), pos = 1995, cex.axis = 1.5) 

cols <- rainbow(10, alpha = 0.3)  # alpha = 0.4 add transparency

for (i in seq_along(routes_without_NA2)) {
  dsub <- bbs[bbs$SpecificID == routes_without_NA2[i], ]
  lines(dsub$year, dsub$sp_rich,
        col = cols[(i %% length(cols)) + 1],
        lwd = 1.5)
}


################################################################################
### FIGURE 4 + CORRESPONDING GLMs
################################################################################

par(mar = c(5.1, 4.3, 4.1, 2.1))

###########################################
### 4A RATES vs S
###########################################

plot(bbs_summed$sp_rich, bbs_summed$ext_prob, 
     xlim = c(0,80), ylim =c (0,0.32), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     # xlab = "species richness", ylab = "extinction/colonization probability",
     xlab = "", ylab = "",
     cex.lab = 1.5,
     col = adjustcolor("red", alpha.f = 0.3))
axis(1, at = seq(0, 80, by = 20), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)

points(bbs_summed$sp_rich, bbs_summed$col_prob, 
       col = adjustcolor("blue", alpha.f = 0.3), 
       pch = 20)

cor.test(bbs_summed$sp_rich, bbs_summed$ext_prob) # -0.55
text(68, 0.27, "r = -0.55", cex = 1.5, col = "red")

cor.test(bbs_summed$sp_rich, bbs_summed$col_prob) # -0.57
text(68, 0.24, "r = -0.57", cex = 1.5, col = "blue")

### GLM extinction ###
####################################

glm1 <- glm(ext_prob ~ sp_rich, family = quasibinomial(link = "logit"), data = bbs_summed) 

summary(glm1)
1 - (glm1$deviance / glm1$null.deviance)  
anova(glm1, test = "F")

new_sp <- seq(min(bbs_summed$sp_rich-5),
              max(bbs_summed$sp_rich+5), length.out = 300)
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

### GLM colonization ###
####################################

glm2 <- glm(col_prob ~ sp_rich, family = quasibinomial(link = "logit"), data = bbs_summed)     

summary(glm2)
1 - (glm2$deviance / glm2$null.deviance)  
anova(glm2, test = "F")

new_sp <- seq(min(bbs_summed$sp_rich-5),
              max(bbs_summed$sp_rich+5), length.out = 300)
pred <- predict(glm2, newdata = data.frame(sp_rich = new_sp), type = "response")
lines(new_sp, pred, col = "blue", lwd = 2)
### add confidence interval ###
newdata <- data.frame(sp_rich = new_sp)
pred_link <- predict(glm2, newdata, type = "link", se.fit = TRUE)
pred_fit <- plogis(pred_link$fit)
pred_upper <- plogis(pred_link$fit + 1.96 * pred_link$se.fit)
pred_lower <- plogis(pred_link$fit - 1.96 * pred_link$se.fit)
polygon(c(new_sp, rev(new_sp)),
        c(pred_lower, rev(pred_upper)),
        col = adjustcolor("blue", alpha.f = 0.25), 
        border = NA)


###########################################
### 4B RATES vs PROPORTION OF SPECIES POOL
###########################################

plot(bbs_summed$SrelativeToPool, bbs_summed$ext_prob, 
     xlim = c(0,1), ylim =c (0,0.32), pch = 20, xaxt = "n", yaxt = "n", bty = "n",
     # xlab = "S/S*", ylab = "extinction/colonization probability",
     xlab = "", ylab = "",
     cex.lab = 1.5,
     col = adjustcolor("red", alpha.f = 0.3))
axis(1, at = seq(0, 1, by = 0.25), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 0.30, by = 0.10), pos = 0, cex.axis = 1.5)

points(bbs_summed$SrelativeToPool, bbs_summed$col_prob, 
       col = adjustcolor("blue", alpha.f = 0.3), 
       pch = 20)

cor.test(bbs_summed$SrelativeToPool, bbs_summed$ext_prob) # -0.68
text(0.8, 0.27, "r = -0.68", cex = 1.5, col = "red")

cor.test(bbs_summed$SrelativeToPool, bbs_summed$col_prob) # -0.70
text(0.8, 0.24, "r = -0.70", cex = 1.5, col = "blue")


### GLM extinction ###
####################################

glm3 <- glm(ext_prob ~ SrelativeToPool, family = quasibinomial(link = "logit"), data = bbs_summed)          

summary(glm3)
1 - (glm3$deviance / glm3$null.deviance)  
anova(glm3, test = "F")

new_srelative <- seq(min(bbs_summed$SrelativeToPool) - 0.03,
                     max(bbs_summed$SrelativeToPool) + 0.03, length.out = 300)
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


### GLM colonization ###
####################################

glm4 <- glm(col_prob ~ SrelativeToPool, family = quasibinomial(link = "logit"), data = bbs_summed)          

summary(glm4)
1 - (glm4$deviance / glm4$null.deviance)  
anova(glm4, test = "F")

new_srelative <- seq(min(bbs_summed$SrelativeToPool) - 0.03,
                     max(bbs_summed$SrelativeToPool) + 0.03, length.out = 300)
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


###########################################
### 4C EXTINCTION - S - NDVI 
###########################################

plot(sp_rich ~ ndvi, data = bbs_summed,
     pch = 19,
     xlim = c(0,1.05), ylim = c(0,72),
     xlab = "NDVI", ylab = "species richness", 
     cex.lab = 1.5, cex.axis = 1.5, main = "",
     xaxt = "n", yaxt = "n", bty = "n",
     col = rev(inferno(30))[bbs_summed$ext_prob*100])
axis(1, at = seq(0, 1, by = 0.2), pos = 0, cex.axis = 1.5)
axis(2, at = seq(0, 72, by = 10), pos = 0, cex.axis = 1.5)

m1 <- lm(log(sp_rich) ~ log(ndvi), data = bbs_summed)
newdat <- data.frame(ndvi = seq(0, max(bbs_summed$ndvi, na.rm = T) + 0.05, length.out = 200))    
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


### corresponding GLM  ###
####################################

# prepare data (NA omit and scale predictors)
bbs_models2 <- bbs_summed %>% 
  na.omit() %>% 
  mutate(ndvi_sc = scale(ndvi),
         sp_rich_sc = scale(sp_rich))

glm5 <- glm(ext_prob ~ sp_rich_sc + ndvi_sc, family = quasibinomial(link = "logit"), data = bbs_models2)          
summary(glm5)
1 - (glm5$deviance / glm5$null.deviance)  # 0.40
anova (glm5, test = "F")


################################################################################
### FIGURE 5 - CORRELATION MATRIX
################################################################################

par(mar=c(0,0,0,0))

names(bbs_summed)

corr_matrix <- cor(bbs_summed[,c("ext_prob", "ext_prob_nosingl" ,
                                       "lat" ,"lon","ndvi", "seasonality", 
                                       "sp_rich", "tot_abun", "mean_abun", "mean_logabun", 
                                       "dominance_rel", "rarity_singl", "rarity_5", 
                                       "variability","residuals_S_NDVI","SrelativeToPool" )], 
                   use = "na.or.complete", method = "spearman") 

colnames(corr_matrix) <- rownames(corr_matrix) <- c( "extinction probability","extinction probability (excl. singl.)",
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

data.corrplot <- as.matrix(bbs_summed[,c("ext_prob", "ext_prob_nosingl" ,  
                                               "lat" ,"lon","ndvi", "seasonality", 
                                               "sp_rich", "tot_abun", "mean_abun", "mean_logabun", 
                                               "dominance_rel", "rarity_singl", "rarity_5", 
                                               "variability","residuals_S_NDVI","SrelativeToPool" )])
data.corrplot[which(is.nan(data.corrplot))] <- NA
p.mat <- fun.p.mat(data.corrplot, method = "spearman")   
colnames(p.mat) <- rownames(p.mat) <- colnames(corr_matrix)

### whole matrix
corrplot(corr_matrix, method = 'circle', diag = F, tl.col = 'black',  
         type = "full", font = 1, tl.srt = 90, mar = c(0,0,0,0),
         p.mat = p.mat, sig.level = 0.01,  cl.cex = 1.3, cl.align.text = "l") 

### alternative - upper half
corrplot(corr_matrix, method = 'circle', diag = F, tl.col = 'black',  
         type = "upper", font = 1, tl.srt = 90, mar = c(0,0,0,0),
         p.mat = p.mat, sig.level = 0.01,  cl.cex = 1.3, cl.align.text = "l") 

### alternative - upper half, diagonal = T
corrplot(corr_matrix, method = 'circle', diag = T, tl.col = 'black',  
         type = "upper", font = 1, tl.srt = 90, mar = c(0,0,0,0),
         p.mat = p.mat, sig.level = 0.01,  cl.cex = 1.3, cl.align.text = "l") 
