##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 7: supplementary analysis - 3years bins - variables calculation               #
#                                                                                        #
##########################################################################################

# supplementary analysis - using 3 years time bins 

################################################################################
### LIBRARIES
################################################################################

library(dplyr)


################################################################################
### LOAD DATA
################################################################################

load("BBS_subsampled.RData")      # subsampled species data, using original BBS 2022 release data processed  in script 1
load("routes_environment.RData")  # route data including environment (ndvi) data 
load("BBS_variables_averagedyears.RData")  # summed data from main analysis - to get species pool data 

################################################################################
### EXPLORE NUMBER OF SURVEYED BINS 
################################################################################

routes <- unique(survey3$SpecificID)

# how many years surveyed? 
years.surveyed <- numeric(length = 646)
for (route in routes){
  subtable <- filter(survey3, SpecificID == route)
  years.surveyed[which(routes==route)] <- length(unique(subtable$year))
}

summary(as.factor(years.surveyed))

# 25 years, so 8 bins (3 years), only to 2018 (incl.)
# how many routes at least 6 such complete bins 

bins <- list(1995:1997, 1998:2000, 2001:2003, 2004:2006, 2007:2009, 2010:2012, 2013:2015, 2016:2018)

surveyed_bins <- data.frame(matrix(NA, nrow = 646, ncol = 8))

for (route in routes) {
  subtable <- filter(survey3, SpecificID == route)
  route_index <- which(routes == route)
  years_surveyed <- unique(subtable$year)
  for (bin in 1:8){
    bin_years <- bins[[bin]]
    if (bin_years[1] %in% years_surveyed & bin_years[2] %in% years_surveyed & bin_years[3] %in% years_surveyed) {
      surveyed_bins[route_index , bin] <- TRUE
    }
    else {surveyed_bins[route_index , bin] <- FALSE}
  }
}

surveyed_bins <- surveyed_bins %>% 
  mutate(n_true = rowSums(across(1:8)))

summary(as.factor(surveyed_bins$n_true))

# 6   7   8 
# 167 249 230 

# all routes at least 6 surveyed bins


################################################################################
### CALCULATE VARIABLES
################################################################################

######################################
### DEFINE FUNCTION TO CALCUTATE VARIABLES
######################################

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


######################################
### CALCULATE VARIABLES
######################################

bbs <- survey3 %>%
  filter(year != 2019) %>%    # remove year 2019
  mutate(order_col = match(SpecificID, unique(SpecificID))) %>%  # assign original order
  group_by(SpecificID, year, order_col) %>%
  summarise(tot_abun = sum(SpeciesTotal),
            mean_abun = mean(SpeciesTotal),
            mean_logabun = mean(log(SpeciesTotal)),
            dominance_rel = calc.rel.dominance(SpeciesTotal),
            rarity_singl = calc.rarity.singletons(SpeciesTotal),
            rarity_5 = calc.rarity.rare(SpeciesTotal, 0.05),
            .groups = "drop") %>%
  arrange(order_col) %>%  # restore original order
  dplyr::select(-order_col)      # remove ordering column


######################################
### CALCULATE POPULATION VARIABILITY
######################################

variability <- data.frame(SpecificID = rep(routes, each = 24),
                          year = rep(1995:2018, times = length(routes)),
                          variability = NA)

for (route in routes){
  
  subtable <- filter (survey3, SpecificID == route, year != 2019)
  uniq.species <- unique(subtable$aou)                                                             
  speciesXyears <- matrix(nrow = 24, ncol=length(uniq.species))                                     
  speciesXyears <- as.data.frame(speciesXyears)
  colnames(speciesXyears) <- uniq.species
  
  for(species in as.character(uniq.species)){
    subtable2 <- subtable[which(subtable$aou == species),]
    years.surveyed <- unique(subtable$year)
    for(year. in years.surveyed){
      value.for.year <- subtable2[subtable2$year == year.,"SpeciesTotal"]
      if (identical(value.for.year,numeric(0))){
        speciesXyears[year. - 1994 , species] <- 0
      }
      else {speciesXyears[year. - 1994 , species] <- value.for.year}
    }
  }
  
  for(row in 1:24){
    year0abun <- as.numeric(speciesXyears[row-1,])              
    year1abun <- as.numeric(speciesXyears[row,])
    vector.changes <- log(year1abun/year0abun)
    vector.changes <- vector.changes[is.finite(vector.changes)]                
    variability. <- mean(abs(vector.changes))
    index <- which(variability$SpecificID == route & variability$year == row + 1994)
    variability$variability[index] <- variability.
  }
  print(paste(which(routes == route), "out of 646"))
}

######################################
### MERGE RESULTING TABLES
######################################

# tables bbs and variability

variability <- mutate(variability, route_year_code = paste0(SpecificID, "_", as.character(year)))  # add route_year_code 
bbs <- mutate(bbs, route_year_code = paste0(SpecificID, "_", as.character(year)))              # add route_year_code 

bbs_joined <- left_join(variability, bbs, by = "route_year_code") %>% 
  dplyr::select(SpecificID = SpecificID.x, 
                year = year.x,
                route_year_code,
                tot_abun, mean_abun, mean_logabun, dominance_rel, rarity_singl, rarity_5, variability) 


######################################
### CALCULATE EXTINCTION, COLONIZATION, S
######################################

# extinction, colonization and species richness for 3-years bins 

bbs_3ybins <- data.frame(SpecificID = rep(routes, each = 8),
                         year = rep(c(1995,1998,2001,2004,2007,2010,2013,2016), times = length(routes)),
                         sp_rich_cummul = NA,
                         ext_count = NA,
                         col_count = NA, 
                         ext_prob = NA, 
                         col_prob = NA
)

for (route in routes) {
  subtable <- filter (survey3, SpecificID == route)
  for (year. in c(1995,1998,2001,2004,2007,2010,2013,2016)) {
    
    focus3year <- seq(year., year.+2)
    following3year <- seq(year.+3, year.+5)
    previous3year <- seq(year.-3, year.-1)
    
    # species present
    aou_vector <- filter (subtable, year %in% focus3year)$aou                 # species present in focus period
    aou_vector2 <- filter (subtable, year  %in% following3year)$aou           # species present consecutive period
    aou_vector3 <- filter (subtable, year  %in% previous3year)$aou            # species present previous period
    
    # extinction
    extinct <- length(which((aou_vector %in% aou_vector2) == FALSE))          # no species extinct to next year
    
    # colonization 
    colonized <- length(which((aou_vector %in% aou_vector3) == FALSE))        # no species colonized from previous year 
    
    row <- which(bbs_3ybins$SpecificID == route & bbs_3ybins$year == year.)
    
    bbs_3ybins$sp_rich_cummul[row] <- length(unique(aou_vector))
    # if it is not the last bin and both bins were surveyed
    if (identical(focus3year, seq(2016,2018)) != T  & length(aou_vector) != 0 & length(aou_vector2) != 0 ) {    
      bbs_3ybins$ext_count[row] <- extinct
      bbs_3ybins$ext_prob[row] <- extinct/length(unique(aou_vector))
    }
    # if it is not the first bin and both bins were surveyed   
    if (identical(focus3year, seq(1995,1997)) != T & length(aou_vector) != 0 & length(aou_vector3) != 0 ) {     
      bbs_3ybins$col_count[row] <- colonized
      bbs_3ybins$col_prob[row] <- colonized/length(unique(aou_vector))
    }
  }
  print(paste(which(routes == route), "out of 646"))
}

######################################
### CALCULATE MEAN FOR ROUTES AND MERGE TABLES
######################################

# tables  bbs_3ybins - extinction, colonization and species richness, 
#         bbs_joined - rest of the variables

# means over years for each route 
# bbs_3ybins
bbs_3ybins_summed <- bbs_3ybins %>%
  mutate(route_order = rep(1:length(routes), each = 8)) %>%    # assign original order
  group_by(SpecificID) %>%                                     # internal grouping for each route
  summarize(                                                 # assign:
    across(where(is.numeric), \(x) mean(x, na.rm = TRUE)),   # mean value for numeric columns
    across(where(is.character), first),                      # first value for character columns
    across(where(is.logical), first)                         # first value for logical columns, if needed
  ) %>%
  ungroup() %>%                                             # remove grouping
  arrange(route_order) %>%                                  # restore original order
  dplyr::select(-c(route_order, year))                      # remove the temporary ordering column and year column


# means over years for each route 
# bbs_joined
bbs_joined_summed <- bbs_joined %>%
  mutate(route_order = rep(1:length(routes), each = 24)) %>%    # assign original order
  group_by(SpecificID) %>%                                     # internal grouping for each route
  summarize(                                                 # assign:
    across(where(is.numeric), \(x) mean(x, na.rm = TRUE)),   # mean value for numeric columns
    across(where(is.character), first),                      # first value for character columns
    across(where(is.logical), first)                         # first value for logical columns, if needed
  ) %>%
  ungroup() %>%                                             # remove grouping
  arrange(route_order) %>%                                  # restore original order
  dplyr::select(-c(route_order, year))                      # remove the temporary ordering column and year column


### MERGE RESULTING TABLES ### 


identical(bbs_3ybins_summed$SpecificID, bbs_joined_summed$SpecificID)

bbs_3ybins_summed <- cbind(bbs_3ybins_summed, bbs_joined_summed[,-1])    # excluding redundat SpecificID column


######################################
### ADD NDVI DATA AND COORDINATES
######################################

names(routes_environment)

bbs_3ybins_summed <- left_join(bbs_3ybins_summed, routes_environment[,c("SpecificID","lat","lon","ndvi","seasonality")], by = "SpecificID")


######################################
### CALCULATE RESIDUALS FOR S~NDVI
######################################

# for summed data 

names(bbs_3ybins_summed)

model <- lm(log(sp_rich_cummul) ~ log(ndvi), data = bbs_3ybins_summed)
summary(model)

resids <- residuals(model)   # for 638 routes (8 routes NA ndvi)

whereNA <- which(is.na(bbs_3ybins_summed$ndvi) == T)
bbs_3ybins_summed$ndvi[whereNA]

# insert NAs on specific places 
residuals_S_NDVI <- rep(NA, 646)
fill_positions <- setdiff(seq_len(646), whereNA)
residuals_S_NDVI[fill_positions] <- resids

# check
summary(residuals_S_NDVI)
residuals_S_NDVI[whereNA]

### bind to the other variables 

bbs_3ybins_summed <- cbind(bbs_3ybins_summed, residuals_S_NDVI)

######################################
### ADD PROPORTION OF SPECIES POOL DATA
######################################

names(bbs_summed)

bbs_3ybins_summed <- left_join(bbs_3ybins_summed, bbs_summed[,c("SpecificID","SrelativeToPool")], by = "SpecificID")


################################################################################
### SAVE DATA
################################################################################

save(bbs_3ybins_summed,file = "BBS_for_3yearsbins_supplement_analysis.RData")
