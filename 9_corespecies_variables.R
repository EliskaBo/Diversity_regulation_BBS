##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 9: supplementary analysis - core species - variables calculation              #
#                                                                                        #
##########################################################################################

### supplementary analysis based on core species only
### part 1 - calculation of variables 

################################################################################
### LIBRARIES
################################################################################

library(dplyr)
library(tidyr)
library(tibble)


################################################################################
### LOAD DATA
################################################################################

load("BBS_subsampled.RData")      # subsampled species data, using original BBS 2022 release data processed  in script 1
load("routes_environment.RData")  # route data including environment (ndvi) data 

################################################################################
### routes x species table
################################################################################

unique_species <- unique(survey3$aou)
unique_routes <- unique(survey3$SpecificID)

routes_species <- survey3 %>%
  group_by(SpecificID, aou) %>%
  summarise(years_occuring = n(), .groups = "drop") %>%
  pivot_wider(names_from = aou, values_from = years_occuring, values_fill = 0) %>%
  as.data.frame()

# make rows and columns align with desired names
routes_species <- routes_species %>%
  rename(route = SpecificID) %>%
  column_to_rownames("route")

# Reorder to match your vectors
routes_species <- routes_species[unique_routes, as.character(unique_species)]

################################################################################
### add number of surveyed years 
################################################################################

years_surveyed_dataframe <- data.frame(Specific_ID = unique_routes, years_surveyed = numeric(length = 646))

for (route in unique_routes){
  my.data <- filter(survey3, SpecificID == route)
  years_surveyed <- length(unique(my.data$year))
  years_surveyed_dataframe[which(years_surveyed_dataframe[,1]==route),2] <- years_surveyed
}

summary(years_surveyed_dataframe)
summary(survey3)

identical(rownames(routes_species), years_surveyed_dataframe$Specific_ID ) # ok

routes_species<- cbind(years_surveyed_dataframe, routes_species)


################################################################################
### same table, in %
################################################################################

routes_species2 <- routes_species

for (column in 3:ncol(routes_species)) {
  routes_species2[ , column] <- routes_species2[ , column] / routes_species[ , 2]
}

# NAs instead of zeros
routes_species2[routes_species2 == 0] <- NA
# round values 
routes_species2[ , 3:ncol(routes_species2)] <- lapply(routes_species2[ , 3:ncol(routes_species2)], round, digits = 2)


################################################################################
### distribution of core-transient
################################################################################

proportion_values <- na.omit(unlist(routes_species2[,-c(1,2)]))  # all species across routes in one vector

# histogram
hist(proportion_values)   

length(proportion_values) 

# density as in Coyle, Hurlber and White 2013
hist(proportion_values, probability = TRUE, main = "Histogram + Density", breaks = 10, xlab = "Proportion of time present at site")
lines(density(proportion_values,na.rm = TRUE, from = 0, to = 1), col = "red", lwd = 5)


################################

### number of species in different categories

#### all
length(proportion_values) # 39131

#### core
length(proportion_values[proportion_values>=0.666]) # 22552
22552/39131    # 57.6 % 

#### transient
length(proportion_values[proportion_values < 0.333]) # 11027
11027/39131    # 28.2 %  

################################


################################################################################
### classify species 
################################################################################

routes_species3 <- routes_species2 %>%
  mutate(
    across(
      3:324,
      ~ case_when(
        is.na(.x)    ~ NA_character_,   # keep NA as NA
        .x >= 0.666 ~ "core",
        .x < 0.333  ~ "transient",
        TRUE        ~ "none"
      )
    )
  )


################################################################################
#### add the core/transient info to the survey table
################################################################################

# long format of routes_species
routes_species_long <- routes_species3 %>%
  pivot_longer(
    -c(Specific_ID,years_surveyed),                    
    names_to = "aou",               # species ID
    values_to = "classification"    # core/transient/none
  )

# unify names Specific_ID vs SpecificID 
names(routes_species_long)[1] <- "SpecificID"

# aou as numeric
routes_species_long$aou <- as.numeric(routes_species_long$aou)


################################################################################
# join with survey table - SURVEY 4 WITH THE TRANSIENT-CORE INFO
################################################################################

survey4 <- left_join(survey3, routes_species_long,
                     by = c("SpecificID", "aou"))

################################################################################
# SURVEY 5 - ONLY CORE SPECIES 
################################################################################

survey5 <- filter(survey4, classification == "core")


################################################################################
### CALCULATE VARIABLES FOR CORES SPECIES ONLY
################################################################################

##################################################
### 1. DEFINE FUNCTIONS
##################################################

calc.extinct.count <- function(identities_vector1,identities_vector2){
  extinct <- length(which((identities_vector1 %in% identities_vector2) == FALSE))
  return(extinct)
}

calc.extinct.probability <- function(identities_vector1,identities_vector2){
  extinct <- calc.extinct.count(identities_vector1,identities_vector2)
  sp_rich <- length(identities_vector1) 
  extinct_prob <- extinct/sp_rich
  extinct_prob <- round(extinct_prob,3)
  return(extinct_prob)
}

calc.extinct.count.excl.singl <- function(identities_vector1, abundances_vector1, identities_vector2){
  not_singletons <- which(abundances_vector1 != 1)
  identities_not_singletons <- identities_vector1[not_singletons]
  extinct_singl_excl <- length(which((identities_not_singletons %in% identities_vector2) == FALSE))  
  return(extinct_singl_excl)
}

calc.extinct.probability.excl.singl <- function(identities_vector1, abundances_vector1, identities_vector2){
  not_singletons <- which(abundances_vector1 != 1)
  identities_not_singletons <- identities_vector1[not_singletons]
  extinct_singl_excl <- length(which((identities_not_singletons %in% identities_vector2) == FALSE))  
  sp_rich_singl_excl <- length(identities_not_singletons) 
  extinct_prob_nosingl <- extinct_singl_excl/sp_rich_singl_excl
  extinct_prob_nosingl <- round(extinct_prob_nosingl,3)
  return(extinct_prob_nosingl)
}

calc.coloniz.count <- function(identities_vector1,identities_vector0){
  colonized <- length(which((identities_vector1 %in% identities_vector0) == FALSE))
  return(colonized)
}

calc.coloniz.probability <- function(identities_vector1,identities_vector0){
  colonized <- calc.coloniz.count(identities_vector1,identities_vector0)
  sp_rich <- length(identities_vector1) 
  coloniz_prob <- colonized/sp_rich
  coloniz_prob <- round(coloniz_prob,3)
  return(coloniz_prob)
}

calc.coloniz.count.excl.singl <- function(identities_vector1, abundances_vector1, identities_vector0){
  not_singletons <- which(abundances_vector1 != 1)
  identities_not_singletons <- identities_vector1[not_singletons]
  colonized_singl_excl <- length(which((identities_not_singletons %in% identities_vector0) == FALSE))  
  return(colonized_singl_excl)
}

calc.coloniz.probability.excl.singl <- function(identities_vector1, abundances_vector1, identities_vector0){
  not_singletons <- which(abundances_vector1 != 1)
  identities_not_singletons <- identities_vector1[not_singletons]
  colonized_singl_excl <- length(which((identities_not_singletons %in% identities_vector0) == FALSE))  
  sp_rich_singl_excl <- length(identities_not_singletons) 
  colonized_prob_nosingl <- colonized_singl_excl/sp_rich_singl_excl
  colonized_prob_nosingl <- round(colonized_prob_nosingl,3)
  return(colonized_prob_nosingl)
}

# relative dominance
calc.rel.dominance <- function(abundances_vector){
  rel.dominance <- max(abundances_vector) / sum(abundances_vector)
  return(rel.dominance)
}

# proportion of singletons
calc.rarity.singletons <- function(abundances_vector){
  no_singletons <- length(which(abundances_vector == 1))
  no_species <- length(abundances_vector)
  rarity_singletons <- no_singletons/no_species
  return(rarity_singletons)
}

# proportion of rare species 
calc.rarity.rare <- function(abundances_vector, rarity_threshold){  # rarity_threshold-personalized definition of rarity, should be 0-1
  total_abun <- sum(abundances_vector)
  threshold_abun <- total_abun * rarity_threshold
  no_rare <- length(which(abundances_vector < threshold_abun))
  no_species <- length(abundances_vector)
  rarity_rare <- no_rare/no_species
  return(rarity_rare)
}

##################################################
### 2. CALCULATE VARIABLES
##################################################

bbs <- survey5 %>%
  mutate(order_col = match(SpecificID, unique(SpecificID))) %>%  # assign original order
  group_by(SpecificID, year, order_col) %>%
  summarise(sp_rich = length(aou),
            tot_abun = sum(SpeciesTotal),
            mean_abun = mean(SpeciesTotal),
            mean_logabun = mean(log(SpeciesTotal)),
            dominance_rel = calc.rel.dominance(SpeciesTotal),
            rarity_singl = calc.rarity.singletons(SpeciesTotal),
            rarity_5 = calc.rarity.rare(SpeciesTotal, 0.05),        # rarity threshold used - 0.05 (5%)
            .groups = "drop") %>%
  arrange(order_col) %>%  # restore original order
  dplyr::select(-order_col)      # remove ordering column

##################################################
### 3. CALCULATE EXTINCTION
##################################################

routes <- unique(survey5$SpecificID)

extinction.dataframe <- data.frame(SpecificID = rep(routes, each = 25),
                                   year = rep(1995:2019, times = length(routes)),
                                   ext_count = NA,
                                   ext_prob = NA,
                                   ext_count_nosingl = NA,
                                   ext_prob_nosingl = NA)

for (route in routes) {
  subtable <- filter (survey5, SpecificID == route)
  for (year. in 1995:2019) {
    if (year. %in% unique(subtable$year)             # if given route was surveyed given year
        &   (year. + 1) %in% unique(subtable$year)   # and consecutive year
    )
    { 
      row <- which(extinction.dataframe$SpecificID == route & extinction.dataframe$year == year.)   # get index for given route and year
      
      identities_vector1 <- filter (subtable, year == year.)$aou                  # species present given year
      identities_vector2 <- filter (subtable, year == (year. + 1) )$aou           # species present consecutive year
      abundance_vector1 <- filter (subtable, year == year.)$SpeciesTotal          # abundances of present species 
      extinction.dataframe$ext_count[row] <- calc.extinct.count(identities_vector1,identities_vector2)
      extinction.dataframe$ext_prob[row] <- calc.extinct.probability(identities_vector1,identities_vector2)
      extinction.dataframe$ext_count_nosingl[row] <- calc.extinct.count.excl.singl(identities_vector1, abundance_vector1, identities_vector2)
      extinction.dataframe$ext_prob_nosingl [row] <- calc.extinct.probability.excl.singl(identities_vector1, abundance_vector1, identities_vector2)
    }
  }
  print(paste(which(routes == route), "out of 646"))
}


##################################################
### 4. CALCULATE COLONIZATION
##################################################

### calculate colonization ###

colonization.dataframe <- data.frame(SpecificID = rep(routes, each = 25),
                                     year = rep(1995:2019, times = length(routes)),
                                     col_count = NA,
                                     col_prob = NA,
                                     col_count_nosingl = NA,
                                     col_prob_nosingl = NA)

for (route in routes) {
  subtable <- filter (survey5, SpecificID == route)
  for (year. in 1995:2019) {
    if (year. %in% unique(subtable$year)                # if given route was surveyed given year 
        &   (year. - 1) %in% unique(subtable$year)      # and previous year
    )
    { 
      row <- which(colonization.dataframe$SpecificID == route & colonization.dataframe$year == year.)      # get index for given route and year
      
      identities_vector1 <- filter (subtable, year == year.)$aou                  # species present given year
      identities_vector0 <- filter (subtable, year == (year. - 1) )$aou           # species present previous year
      abundance_vector1 <- filter (subtable, year == year.)$SpeciesTotal          # abundances of present species 
      colonization.dataframe$col_count[row] <- calc.coloniz.count(identities_vector1,identities_vector0)
      colonization.dataframe$col_prob[row] <- calc.coloniz.probability(identities_vector1,identities_vector0)
      colonization.dataframe$col_count_nosingl[row] <- calc.coloniz.count.excl.singl(identities_vector1, abundance_vector1, identities_vector0)
      colonization.dataframe$col_prob_nosingl [row] <- calc.coloniz.probability.excl.singl(identities_vector1, abundance_vector1, identities_vector0)
    }
  }
  print(paste(which(routes == route), "out of 646"))
}

##################################################
### 5. MERGE RESULTING TABLES
##################################################

### merge colonization and extinction tables ###

ext_col_dataframe <- cbind(extinction.dataframe, colonization.dataframe[,3:6])

### merge extinction & colonization table with the other variables ("bbs" table) ###

ext_col_dataframe <- mutate(ext_col_dataframe, route_year_code = paste0(SpecificID, "_", as.character(year)))  # add route_year_code 
bbs <- mutate(bbs, route_year_code = paste0(SpecificID, "_", as.character(year)))                              # add route_year_code 

bbs <- left_join(ext_col_dataframe, bbs, by = "route_year_code") %>% 
  dplyr::select(SpecificID = SpecificID.x, 
                year = year.x,
                route_year_code,
                ext_count, ext_prob, ext_prob, ext_count_nosingl, ext_prob_nosingl, 
                col_count, col_prob, col_count_nosingl, col_prob_nosingl, 
                sp_rich, tot_abun, mean_abun, mean_logabun, dominance_rel, rarity_singl, rarity_5) 


##################################################
### 6. CALCULATE POPULATION VARIABILITY
##################################################

variability <- vector(mode = "numeric",length = 646*25)

for (route in routes){                                # for every BBS route
  
  subtable <- filter (survey5, SpecificID == route)                 # data only for given route
  uniq.species <- unique(subtable$aou)                              # species present on given route                                          
  speciesXyears <- matrix(nrow = 25, ncol = length(uniq.species))   # matrix with 25 rows (=years) and number of columns corresponding to # species present                                  
  speciesXyears <- as.data.frame(speciesXyears)                     
  colnames(speciesXyears) <- uniq.species                           
  
  for(species in as.character(uniq.species)){                       # fill the species x years dataframe 
    # (number of individuals of given species-column present given year-row)
    subtable2 <- subtable[which(subtable$aou == species),]
    years.surveyed <- unique(subtable$year)
    for(year. in years.surveyed){
      value.for.year <- subtable2[subtable2$year == year.,"SpeciesTotal"]
      if (identical(value.for.year,numeric(0))){                   # if species not present given year
        speciesXyears[year. - 1994 , species] <- 0                 # fill 0 abundance
      }
      else {speciesXyears[year. - 1994 , species] <- value.for.year}   # otherwise fill abundance
    }
  }
  
  for(row in 1:25){                                  # for every year
    year0abun <- as.numeric(speciesXyears[row-1,])   # species abundances previous year            
    year1abun <- as.numeric(speciesXyears[row,])     # species abundances given year
    vector.changes <- log(year1abun/year0abun)       # vector of population growth rates
    vector.changes <- vector.changes[is.finite(vector.changes)]   # filter only finite values (resulting from zero abundance in one of the years)             
    mean.for.year.abs <- mean(abs(vector.changes))                # average of absolute values of population growth rates
    index <- which(bbs$SpecificID == route & bbs$year == row + 1994)   # index of given route and year within the bbs table
    variability[index] <- mean.for.year.abs                            
  }
  print(paste(which(routes == route), "out of 646"))
}

### ADD VARIABILITY TO TABLE

bbs <- bbs %>% mutate(variability = variability)


##################################################
### 7. ADD ENVIRONMENTAL VARIABLES AND COORDINATES TO TABLE 
##################################################

bbs <- left_join(bbs, routes_environment[,c("lat", "lon", "ndvi", "seasonality", "SpecificID")], by = "SpecificID" )

# BCR
bcr.info <- survey3 %>%
  dplyr::select(SpecificID, bcr) %>%
  dplyr::distinct()

bbs <- left_join(bbs, bcr.info, by = "SpecificID" )

##################################################
### 8. MEAN VALUES OF VARIABLES FOR EACH BBS ROUTE - SUMMED TABLE
##################################################

# means over years for each route 
bbs_summed <- bbs %>%
  mutate(route_order = rep(1:length(unique(bbs$SpecificID)), each = 25)) %>%    # assign original order
  group_by(SpecificID) %>%                                                      # internal grouping for each route
  summarize(                                                 # assign:
    across(where(is.numeric), \(x) mean(x, na.rm = TRUE)),   # mean value for numeric columns
    across(where(is.character), first),                      # first value for character columns
    across(where(is.logical), first)                         # first value for logical columns, if needed
  ) %>%
  ungroup() %>%                                             # remove grouping
  arrange(route_order) %>%                                  # restore original order
  dplyr::select(-c(route_order, year))                      # remove the temporary ordering column and year column


##################################################
### 9. CALCULATE RESIDUALS OF S-NDVI
##################################################

plot(bbs_summed$ndvi, bbs_summed$sp_rich, xlim = c(0,1))
model <- lm(log(sp_rich) ~ log(ndvi), data = bbs_summed)
summary(model)
newdat <- data.frame(ndvi = seq(0, max(bbs_summed$ndvi, na.rm = T) + 0.05, length.out = 200))    # at to jde od ndvi=0
newdat$fit <- exp(predict(model, newdata = newdat))
lines(newdat$ndvi, newdat$fit, col = "grey", lwd = 5)

resids <- residuals(model)   # for 638 routes (8 routes NA ndvi)

whereNA <- which(is.na(bbs_summed$ndvi) == T)
bbs_summed$ndvi[whereNA]

# insert NAs on specific places 
residuals_S_NDVI <- rep(NA, 646)
fill_positions <- setdiff(seq_len(646), whereNA)
residuals_S_NDVI[fill_positions] <- resids

# check
summary(residuals_S_NDVI)
residuals_S_NDVI[whereNA]

### bind to the other variables 

bbs_summed <- cbind(bbs_summed, residuals_S_NDVI)


##################################################
### 10. CALCULATE PROPORTION OF SPECIES POOL 
##################################################

bcr.codes <- unique(survey3$bcr)
bcr.codes
sort(bcr.codes)
length(bcr.codes)

bcr.pool <- data.frame(bcr = bcr.codes, spool = numeric(length = length(bcr.codes)))

for (bcr. in bcr.codes) {
  subdata <- filter(survey5, bcr == bcr.)   # survey5 - only core species 
  spool <- length(unique(subdata$aou))
  bcr.pool$spool[which(bcr.pool$bcr == bcr.)] <- spool
  print(bcr.)
}

# add species pool inf to route-bcr (bcr.info)
bcr.info <- left_join(bcr.info, bcr.pool, by = "bcr")

###### add to summed table

bbs_summed <- left_join(bbs_summed, bcr.info, by = "SpecificID")
bbs_summed <- bbs_summed[,-25]
names(bbs_summed)[22] <- "bcr"

##### create variable S/Spool

bbs_summed <- mutate(bbs_summed, SrelativeToPool = sp_rich/spool)
hist(bbs_summed$SrelativeToPool)


################################################################################
### RENAME DATAFRAMES NOT TO BE CONFUSED WITH OTHERS 
################################################################################

bbs_cores <- bbs
bbs_cores_summed <- bbs_summed


##########################################
### SAVE DATA
##########################################

# save(bbs_cores,file = "BBS_cores_final_allyears.RData")
save(bbs_cores_summed,file = "BBS_cores_final_averagedyears.RData")
