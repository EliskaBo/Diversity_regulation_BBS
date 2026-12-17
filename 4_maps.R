##########################################################################################
#                                                                                        #
#   30.11.2025                                                                           #
#   Eliska Bohdalkova                                                                    #
#                                                                                        #
#   Diversity regulation at local communities:                                           #
#   Colonization and extinction dynamics in North American birds                         #
#                                                                                        # 
#   script 4: maps - fig. 2                                                              #
#                                                                                        #
##########################################################################################

################################################################################
### LIBRARIES
################################################################################

library(ggplot2)
library(sf)
library(rnaturalearth)
library(viridis)


################################################################################
### LOAD DATA
################################################################################

load("BBS_variables_averagedyears.RData")      


################################################################################
### MAPS... figure 2
################################################################################

# Load world data and transform to Albers equal-area projection
world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_transform(crs = "+proj=aea +lat_1=29.5 +lat_2=45.5 +lat_0=23 +lon_0=-96")

# Transform data to sf and apply the Albers equal-area projection
bbs_sf <- st_as_sf(bbs_summed, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs = st_crs(world))

###########################
### extinction probab.  ###
###########################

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

###########################
### species richness    ###
###########################

ggplot(data = world) +
  geom_sf(fill = "grey50", color = "grey50") +
  geom_sf(data = bbs_sf, aes(color = sp_rich), size = 2) +
  scale_color_gradientn(
    colours = rev(viridis(75)),
    breaks = seq(0, 75, by = 15),
    name = " "
  ) +
  coord_sf(xlim = c(-4000000, 2800000), ylim = c(160000, 6000000), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "(b) species richness") +
  theme(text = element_text(size = 22),
        plot.title = element_text(size = 22, hjust = 0, face = "bold"),
        legend.position = c(0.1, 0.24))
