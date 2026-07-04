
##############################################                                             
#### ALS-BASED FOREST INVENTORY WITH LIDR ####
##############################################


#==================================
# Initialize R
#==================================

# Clear memory from old stuff
rm(list = ls())

# Only run the following four installations when starting an a new computer
# Comment when not needed

# install.packages("sf")
# install.packages("lidR")
# install.packages("terra")
# install.packages("microbenchmark")

# Load installed libraries into active use
require(sf)
require(terra)
require(lidR)
require(microbenchmark)

# Check if the help page of the following command shows up. 
# If yes, the installation is ok.
?polygon_metrics

# Set working directory path - all your files should be here
# setwd("W:/ope/kkjk/2024/harkat24/lidR") # Edit your own folder path here

setwd('C:\\Users\\Harkat24\\lidR')


# Load a set of custom functions
source("lidr_functions.r")

#==================================
# Read data sets into R
#==================================

# Read background and plot aerial image
ortho <- rast("kiihtelys_ortho.tif")
plotRGB(ortho)

# Read field plot shapefile from the working directory
field <- st_read("ars_plots.shp")

# Show field plot locations over the aerial image
plot(field, add=TRUE, col="red")

# View the attributes of the field plots
# View(field)

# Read laser data file into R's LAS object
las <- lidR::readLAS("kiihtelys.laz")

# View a summary of the LAS object
summary(las)

# Show the records of the laser file
tail(las@data)

# View the a table of classifications of the las object
table(las$Classification)

# Add echo type to User Data, overwrite the previous las object
las <- add_echo_type(las)

# View the updated User Data field in tabular form
table(las$UserData)

# Check laser data integrity
las_check(las)


#========================================
# Visualization 
#========================================

# Clip a smaller portion of the las file for a better view
subarea <- clip_rectangle(las, 665000, 6934700, 665300, 6935000)

# Plot the smaller area in different ways
plot(subarea, color = "Z",  legend = T)                 # Elevation
plot(subarea, color = "UserData", legend=T)             # UserData
plot(subarea, color = "Classification", legend = T, pal=c("red","blue"))
     
     #pal = heat.colors(2))     # Classification

# Re-plot Intensity with rescaled colors
plot(subarea, color="Intensity", breaks = "quantile", nbreaks = 50)

# Clip point clouds of plots
plotclouds <- clip_roi(las, field)

# View point clouds of plots
plot(plotclouds[[1]],color="UserData")


#=================================================
# Height normalization and removal of outliers
#=================================================

# Construct a Digital Terrain Model
# Set output file, input file, spatial resolution, and interpolation method
dtm <- rasterize_terrain(las, 1, tin())

# View the DTM in 2D and 3D hillshade
plot(dtm)
plot_dtm3d(dtm)

# Height normalize LAS object by subtracting the DTM
dzlas <- las - dtm

# Remove the non-normalized LAS object and the DTM to free memory
rm(las)
rm(dtm)

# Reset graphical parameters
dev.off()

# View normalized Z and intensity histograms
hist(dzlas$Z)
hist(dzlas$Intensity)

# Remove noise echoes
dzlas <- classify_noise(dzlas, ivf(res = 5, n = 2))
dzlas <- filter_poi(dzlas, Classification != LASNOISE)

# Remove echoes with unrealistic intensities
dzlas <- filter_poi(dzlas, Intensity < 300)

# Review echo histograms and repeat previous step if needed
hist(dzlas$Z)
hist(dzlas$Intensity)

# Set negative elevations as zero
dzlas$Z[dzlas$Z < 0] <- 0

max(dzlas$Z)         # View Z maximum
min(dzlas$Z)         # View Z minimum

max(dzlas$Intensity) # View Intensity maximum
min(dzlas$Intensity) # View Intensity minimum

#============================================
# Computation of predictor variables
#============================================

# Compute preditor variables for each plot into data frame d
# Inputs: LAS file, function that computes the variables, plot polygons
d <- polygon_metrics(dzlas, ~uef_metrics(Z, Intensity, UserData), field)

tail(d)      # View structure of the predictor file
class(d)     # Note that it can be treated as a georeferenced data frame

# Merge with field plots using column bind
d <- cbind(field, d)

# Convert into a normal data frame 
d <- st_set_geometry(d, NULL)

tail(d)      # View structure of the predictor file
class(d)     # Note that it can be treated as a georeferenced data frame

# Make a scatter plot of max echo height (f_hmax) and dominant height (hdom)
# If the predictors are OK, there should be a high correlation
plot(d$f_hmax, d$hdom, xlim=c(0,30), ylim=c(0,30)); abline(0,1)
cor(d$f_hmax, d$hdom)


#=================================================
# Construct a regression model for plot volume
#=================================================

# Run exhaustive variable search for 2 and 3 variables
exh_var_search(d, 3, "v", 12, 71)
exh_var_search(d, 2, "v", 12, 71)

# Compare the best 3 and 2 predictor models
summary(m <- lm(v ~ f_hmean + l_p80 + l_p40, data = d))
summary(m <- lm(v ~ f_h30 + f_p95, data = d))

# 3-predictor model is more accurate, but in map comparison (skipped here) 
# the simpler 2-predictor model was more consistent. So this model solution
# proceeds with the 2-predictor model.

# Residual plot
plot(fitted(m),resid(m), xlab="Fitted value", ylab="Residual", abline(h=0))

# Scatter plot
plot(fitted(m), d$v,xlim=c(0,400), ylim=c(0,400), xlab = "Fitted volume, m3/ha", 
     ylab="Measured volume, m3/ha", abline(0,1))

# Compute RMSEs
rmse(d$v,fitted(m))
relrmse(d$v,fitted(m))
bias(d$v,fitted(m))
relbias(d$v,fitted(m))

#==================================================
# Wall-to-wall prediction
#==================================================

# Compute a raster stack of ALS metrics for the whole area
# Parameters: LAS object, function to compute, resolution
abagrid <- pixel_metrics(dzlas, ~uef_metrics(Z, Intensity, UserData), res = 15)

# Plot the f_hmean from the raster stack
plot(abagrid$f_hmean)

# Predict volume using the raster stack and your model object
# Save as v_pred
v_pred <- predict(abagrid, m)

# Force areas where top echo is height is < 2 m as 0
v_pred[abagrid$f_hmax < 2] <- 0

# Force also areas where the predicted volume is negative as 0
v_pred[v_pred < 0] <- 0


# Reset graphics and plot volume grid
dev.off()
plot(v_pred, main="Volume m3/ha")

# Save volume grid as a .tif file and view it in a GIS
terra::writeRaster(v_pred, "modelsolution_2_predictors.tif", overwrite=T)

rm(abagrid) # Free memory

#============================================
# Construction of a canopy height model
#============================================

# Interpolate a CHM
# Parameters: LAS object, spatial resolution, interpolation algorithm
chm <- rasterize_canopy(dzlas, res = 0.5, algorithm = pitfree(thresholds = c(0,5,10,15,20,25)))

# Plot CHM
plot(chm)

# Add field plot polygons 
plot(field, add=T, col="black")

# Crop a smaller area from the CHM for closer inspection and plot it
subchm <-crop(chm, ext(664030, 664090, 6935380, 6935440))
plot(subchm)


#============================================
# Individual tree detection
#============================================

# Define a function for computing a height-dependent moving window size
window_size <- function(height){ 1.2 + 0.003*height^2 } 

# Compute a georeferenced data frame with tree top coordinates and heights
tops <- locate_trees(chm, lmf(window_size))

tail(tops) # View output

# Visualize tree locations
plot(subchm) # Re-plot the small-area CHM

plot(field, add=T, lwd=2, col=rgb(0,0,0,0)) # Re-add plot polygons as transparent

plot(tops, add=T) # Add detected tree locations on top


# Apply height correction model with the tree top data frame
tops$h <- 1.01*tops$Z + 1.2

tail(tops) # View the result

#============================================
# Construction of a tree level volume model
#============================================

dev.off() # Reset graphics

# Read in tree file

trees <-read.csv("ars_trees.csv", header=T, sep=",", dec=".")

# Make your own tree level volume model 
# Compute log transformations of both volume and height
trees$log_v <- log(trees$v)
trees$log_h <- log(trees$h)

# Fit a model with log-transformed variables
summary(m<-lm(log_v~log_h, data=trees))

# View residual plot
plot(fitted(m), resid(m), xlab= "Fitted value", ylab = "Residual"); abline(h=0)
plot(trees$v, exp(fitted(m)+0.4447^2/2), abline(0,1),ylim=c(0,2),xlim=c(0,2))

# View scatter plot with fit line
plot(trees$h,trees$v, xlab="Height, m", ylab="Volume, m3")
x <- seq(0,30,.1)
y <- exp(-11.56894 + 3.52736*log(x)+0.4447^2/2)
lines(x,y,col="red")


# Compute RMSEs
rmse(trees$v,exp(-11.56894 + 3.52736*log(trees$h)+0.4447^2/2))
relrmse(trees$v,exp(-11.56894 + 3.52736*log(trees$h)+0.4447^2/2))
bias(trees$v,exp(-11.56894 + 3.52736*log(trees$h)+0.4447^2/2))
relbias(trees$v,exp(-11.56894 + 3.52736*log(trees$h)+0.4447^2/2))

# Apply volume model to predict a new column in the tree top file
tops$v_itd <- exp(-11.56894 + 3.52736*log(tops$h) + 0.4447^2/2) 


#============================================
# Plot level accuracy assessment for ITD
#============================================

# Make a spatial overlay of field plots and detected trees 
plot_tops <- st_join(field, tops) 

# View the last rows of the new object with plot-labeled ITD trees
head(plot_tops)

# Compute a new column called v_itd in your FIELD PLOT TABLE using function 
# tapply with your plot-labeled itd trees. Tapply applies a function (here sum())
# to the values of a given column (v_itd) using a given grouping variable (plot).
field$v_itd <- tapply(plot_tops$v_itd, plot_tops$plot_id, sum)

# Repeat, but now compute the plot level stem number by using the length() function
# instead of sum() and save it as n_itd
field$n_itd <- tapply(plot_tops$v_itd, plot_tops$plot_id, length)

# Scale v_itd and n_itd to per hectare using plot radius
field$v_itd <- field$v_itd * 10000 / (pi*10^2)
field$n_itd <- field$n_itd * 10000 / (pi*10^2)

# View the last rows of the field plot table
tail(field)

# Make scatter plots of plot level predicted vs observed volume and stem number
plot(field$v_itd,field$v, xlim=c(0,500), ylim=c(0,500), xlab="ITD volume", 
     ylab="Field volume"); abline(0,1)
plot(field$n_itd,field$n, xlim=c(0,3000), ylim=c(0,3000), xlab="ITD stem number",
     ylab="Field stem number"); abline(0,1)

# Compute plot level RMSEs and biases of both volume and stem number
rmse(field$v, field$v_itd)
relrmse(field$v, field$v_itd)
bias(field$v, field$v_itd)
relbias(field$v, field$v_itd)

rmse(field$n, field$n_itd)
relrmse(field$n, field$n_itd)
bias(field$n, field$n_itd)
relbias(field$n, field$n_itd)
