##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 1: loading and subsampling bbs data                                           #
#                                                                                        #
##########################################################################################

# BBS
# https://www.pwrc.usgs.gov/bbs/

# script uses data from BBS 2022 RELEASE

# Ziolkowski Jr., D.J., Lutmerding, M., Aponte, V.I., and Hudson, M-A.R., 2022, 
# North American Breeding Bird Survey Dataset 1966 - 2021: U.S. Geological Survey data release, 
# https://doi.org/10.5066/P97WAZE5

# bbs metadata: 
# https://www.sciencebase.gov/catalog/item/625f151ed34e85fa62b7f926 



################################################################################
### LIBRARIES
################################################################################

library(dplyr)
library(sf)
library(raster)


################################################################################
### LOAD DATA
################################################################################

# save project working directory
project_wd <- getwd()


###########################################
### UPLOAD SURVEY DATA by states = all history 
###########################################

# all downloaded data in original file "2022BBSrelease" should be inside project working directory

# names of all files in States folder 
states.file.names <- list.files("2022BBSrelease/States")

# set working directory inside the folder with species data 
setwd("2022BBSrelease/States")

frames.list <- list()                                    # empty list to save data frames
for (a in 1:62) {                                        # reading all files and save them into the list
  frames.list[[a]] <- read.csv(states.file.names[a])
}
survey <- bind_rows(frames.list)                         # binding all data frames into one object

# set working directory (wd) back to project wd
setwd(project_wd)

# remove unnecessary object
rm(frames.list)


#################
### check data
#################

summary(survey)     
head(survey)
unique(survey$CountryNum)
unique(survey$StateNum)
length(unique(survey$StateNum))


###########################################
### UPLOAD ROUTE DATA
###########################################

routes <- read.csv("2022BBSrelease/Routes/routes.csv")
head(routes)
summary(routes)


###########################################
### UPLOAD WEATHER DATA
###########################################

# data quality information
# only RunType 1 meets official BBS criteria

weather <- read.csv("2022BBSrelease/Weather/weather.csv")
head(weather)
summary(weather)
length(which(weather$RunType == 1)) # 119709
length(which(weather$RunType == 0)) # 12826 ... ca 10.7% runs does not meet criteria 


###########################################
### UPLOAD SPECIES DATA
###########################################

species <- read.fwf(file = "2022BBSrelease//SpeciesList_modified.txt",
                    widths = c(7, 5, 50, 50, 50, 50, 50, 50, 50),
                    skip = 1,
                    col.names = c("Seq", "aou", "English",
                                  "French", "Spanish",
                                  "Order", "Family", "Genus", "Species"),
                    strip.white = T)

head(species)
summary(species)

# aou codes in survey data 
length(unique(survey$AOU))  # 746 
length(unique(species$aou)) # 761
length(intersect(unique(survey$AOU),unique(species$aou)))   # AOU in survey data complete subset of aou in species data
setdiff(unique(species$aou),unique(survey$AOU))             # aou codes in species data missing in survey data


################################################################################
### create variable specificID (unique code of a route) in survey, routes and weather data frames 
################################################################################

survey$SpecificID <- paste0(survey$CountryNum, "_", survey$StateNum, "_", survey$Route)
routes$SpecificID <- paste0(routes$CountryNum, "_", routes$StateNum, "_", routes$Route)
weather$SpecificID <- paste0(weather$CountryNum, "_", weather$StateNum, "_", weather$Route)


################################################################################
### FILTER RunType 1 = surveys meeting official BBS criteria 
################################################################################

# add RunType from weather to survey
runtype <- weather[, c("RouteDataID","RunType")]  # RouteDataID specific for route, year and survey run 
survey <- left_join(survey, runtype, by = "RouteDataID")
rm(runtype)

summary(as.factor(survey$RunType))  # 91 % runs meets official criteria 

survey <- filter(survey, RunType == 1)


################################################################################
### FILTER Passerines only
################################################################################

passerine_codes <- species$aou[which(species$Order == "Passeriformes")]
survey <- filter(survey, AOU %in% passerine_codes)


################################################################################
### MUTATE SURVEY DATA
################################################################################

# add coordinates and bcr from routes dataframe
routes_chunk <- routes[,c("SpecificID","BCR","Latitude","Longitude")]
survey <- left_join(survey, routes_chunk, by = "SpecificID")
rm(routes_chunk)

# select only variables needed, change variable names and order  
survey <- survey %>%
  dplyr::select(SpecificID, lat = Latitude, lon = Longitude, bcr = BCR, RouteDataID, year = Year, 
                aou = AOU, SpeciesTotal)


################################################################################
### FILTER ROUTES 
################################################################################

################################################################################
### 1. temporal filter
################################################################################

# only routes having at least 20 pairs of consecutive years from 1995 to 2019 

pair_years_df <- survey %>%
  filter(year >= 1995) %>%
  group_by(SpecificID) %>%
  summarise(
    pair_years = {
      yrs <- unique(year)
      sum((yrs + 1) %in% yrs)
    },
    .groups = "drop"
  ) %>%
  mutate(order = match(SpecificID, unique(survey$SpecificID))) %>%
  arrange(order) %>%
  dplyr::select(-order)


# number of routes for each threshold number of pair years
for (a in 0:max(pair_years_df$pair_years)){
  ab <- length(which(pair_years_df$pair_years > a))
  print(paste(a,":",ab))
}

survey <- left_join(survey, pair_years_df, by = "SpecificID")

survey2 <- filter(survey, pair_years >= 20,              #######################
                  year >= 1995 & year <= 2019)           ### FILTERED BY TIME 
                                                         #######################

length(unique(survey2$SpecificID))  # filtered by time - 977 routes 


################################################################################
### 2. spatial filter
################################################################################

######################################
### route distances 
######################################

survey2_unique <- survey2 %>% 
  distinct(SpecificID, .keep_all = TRUE)

distances_matrix <- pointDistance(p1 = survey2_unique[,c("lon", "lat")], lonlat = TRUE)
distances_matrix <- distances_matrix/1000   # convert to km
# fill the second half of matrix
for (row in 1:nrow(survey2_unique)) {
  for (column in 1:nrow(survey2_unique)) {
    if ( is.na(distances_matrix[ row , column ]) ) {
      distances_matrix[ row , column ] <- distances_matrix[ column , row ]
    }
  }
}

# visual check
range(distances_matrix[,50])  
palette <- colorRampPalette(c("white","orange","red"))(6500)
plot(survey2_unique$lon,survey2_unique$lat, pch=20, col = palette[ round(distances_matrix[,50]+1) ]) 
points(survey2_unique$lon[50], survey2_unique$lat[50], col = "green", cex = 2, pch = 20)


#####################
### explore distances
#####################

second.lowest <- function (vector) {   # the lowest is the route itself 
  sort(vector)[2]
}

# distance to the nearest route
min_dist <- apply(distances_matrix, 1, second.lowest)
hist(min_dist)

# how many routes closer than 100 km 
how.many.under <- function (vector, threshold) {
  length(which(vector < threshold))-1   # minus 1 because there is also the route itself
}
neighbors_under100 <- apply(distances_matrix, 1, how.many.under, threshold = 100)
hist(neighbors_under100, breaks = seq(0,35,by=1))
length(which(neighbors_under100 == 0)) # 69 routes out of 977 have no neighbors under 100 km 

no_neighbors <- which(neighbors_under100 == 0)
plot(survey2_unique$lon[-no_neighbors], survey2_unique$lat[-no_neighbors])
points(survey2_unique$lon[no_neighbors], survey2_unique$lat[no_neighbors], col = "red")


######################################
### spatial filter using BCR 
######################################

# how many (already time-filtered routes) are within each BCR region
bcr.summary <- survey2 %>% 
  distinct(SpecificID, .keep_all = TRUE) %>% 
  group_by(bcr) %>% 
  tally()

# exclude routes from BCRs with more than 30 routes, 
# the routes with the nearest neighbor routes 

routes_space_filtered <- dplyr::select(survey2_unique, SpecificID, lat, lon, bcr)
for (a in routes_space_filtered$bcr) {
  if (length(which(routes_space_filtered$bcr == a)) > 30) {
    while (length(which(routes_space_filtered$bcr == a)) > 30) {
      subtable <- filter(routes_space_filtered, bcr == a)
      proximities <- vector()
      for (row in 1:nrow(subtable)) {
        distances <-  pointDistance(p1 = subtable[row,c("lon", "lat")], 
                                    p2 = subtable[-row,c("lon", "lat")],
                                    lonlat = TRUE)
        nearest <- min(distances)
        proximities[row] <- nearest 
      }
      minimum <- which(proximities == min(proximities))
      minimum_routeID <- subtable$SpecificID[first(minimum)]
      routes_space_filtered <- filter(routes_space_filtered,SpecificID != minimum_routeID)
    }
  }
}

plot(survey2_unique$lon, survey2_unique$lat, pch = 20)               # original data (time filtered)
plot(routes_space_filtered$lon, routes_space_filtered$lat, pch = 20) # data after spatial filtering

final_filtered_IDs <- routes_space_filtered$SpecificID
                                                                     ###############################
survey3 <- filter(survey2, SpecificID %in% final_filtered_IDs)       ### FILTERED BY TIME AND SPACE 
                                                                     ###############################
length(unique(survey3$SpecificID))  # filtered by time and space - 646 routes 


################################################################################
### save final filtered data 
################################################################################

save(survey3,file = "BBS_subsampled.RData")

