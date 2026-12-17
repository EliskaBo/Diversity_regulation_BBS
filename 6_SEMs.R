##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 6: structural equation models                                                 #
#                                                                                        #
##########################################################################################

################################################################################
### LIBRARIES
################################################################################

library(tidyverse)
library(lavaan)


################################################################################
### LOAD DATA
################################################################################

load("BBS_variables_averagedyears.RData")   


################################################################################
### PREPAIR DATA
################################################################################

bbs <- bbs_summed %>%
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

################################################################################
### FIT MODELS 
################################################################################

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

fit_sem1 <- sem(sem_prob1, data = bbs)

summary(fit_sem1, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 2. exclude ndvi -> mean_logabun
sem_prob2 <- '
  ext_prob        ~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
'

fit_sem2 <- sem(sem_prob2, data = bbs)

summary(fit_sem2, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### modification indices 

modindices(fit_sem2, sort.=TRUE, minimum.value=10)


### 3. add covariance variability ~~ sp_rich

sem_prob3 <- '
  ext_prob        ~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
  variability ~~    sp_rich
'

fit_sem3 <- sem(sem_prob3, data = bbs)

summary(fit_sem3, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)



###############################
# b. singletons excluded 
###############################

### 1. model 
sem_prob_singlexcl1 <- '
  ext_prob_nosingl~ ndvi + mean_logabun + variability + sp_rich
  variability     ~ ndvi
  sp_rich         ~ ndvi
  mean_logabun    ~ ndvi
'

fit_sem4 <- sem(sem_prob_singlexcl1, data = bbs)

summary(fit_sem4, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### 2. exclude ndvi -> mean_logabun
sem_prob_singlexcl2 <- '
  ext_prob_nosingl        ~ ndvi + mean_logabun + variability + sp_rich
  variability             ~ ndvi
  sp_rich                 ~ ndvi
'

fit_sem5 <- sem(sem_prob_singlexcl2, data = bbs)

summary(fit_sem5, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


### modification indices 

modindices(fit_sem5, sort.=TRUE, minimum.value=10)


### 3. add covariance variability ~~ sp_rich

sem_prob_singlexcl3 <- '
  ext_prob_nosingl        ~ ndvi + mean_logabun + variability + sp_rich
  variability             ~ ndvi
  sp_rich                 ~ ndvi
  variability         ~~    sp_rich
'

fit_sem6 <- sem(sem_prob_singlexcl3, data = bbs)

summary(fit_sem6, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)


