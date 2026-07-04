# Airborne Laser Scanning Based Forest Inventory

## Project Overview

This project applies airborne laser scanning (ALS) to small-scale forest inventory using both the area-based approach (ABA) and individual tree detection (ITD). The workflow includes point-cloud preprocessing, 3D visualization, height normalization, outlier removal, plot-level predictor extraction, regression modelling for growing stock volume, wall-to-wall prediction, and tree-level modelling. The lab is explicitly designed to compare ABA and ITD for forest inventory use. 

## Objectives

- Preprocess ALS data in LAZ format for forest inventory use.
- Visualize ALS point clouds in 3D.
- Construct forest attribute maps using the area-based approach.
- Estimate model accuracy using regression diagnostics.
- Detect individual trees at field plots and estimate their volumes.
- Compare ABA and ITD at plot level. 

## Data

- `kiihtelys_ortho.tif` — aerial image orthomosaic
- `kiihtelys.laz` — ALS point-cloud data
- `ars_plots.shp` — field plot polygons with measured attributes
- `ars_trees.csv` — tree-level field measurements
- `lidr_functions.r` — custom helper functions used in the workflow 

## Methodology

### ALS Preprocessing
- Loaded the orthophoto and field plot polygons.
- Imported the ALS point cloud into R as a LAS object.
- Checked the LAS structure and classifications.
- Added a simplified echo-type classification.
- Validated the LAS object for data integrity issues. 

### Visualization
- Generated 3D visualizations of the full ALS point cloud and clipped subareas.
- Colored echoes by elevation, user-defined echo type, classification, and intensity.
- Visualized plot-specific point clouds for interpretation. 

### Height Normalization and Cleaning
- Built a DTM from ground-classified echoes.
- Height-normalized the point cloud by subtracting terrain elevation.
- Removed noise echoes and unrealistic intensity outliers.
- Set negative normalized heights to zero. 

### Area-Based Approach
- Computed plot-level ALS predictors using polygon-based metrics.
- Merged ALS predictors with field-measured plot attributes.
- Fitted a regression model for growing stock volume.
- Evaluated model performance with residual plots, predicted-vs-observed plots, RMSE, and bias.
- Generated a wall-to-wall volume map for the study area. 

### Individual Tree Detection
- Interpolated a canopy height model.
- Detected tree tops using a local maxima filter.
- Built a tree-level height–volume model using log-transformed variables with bias correction.
- Evaluated the model using RMSE and bias. 

## Main Outputs

- 3D ALS visualizations
- Height-normalized point cloud
- DTM and canopy height model
- Plot-level predictor table
- Area-based volume regression model
- Wall-to-wall volume raster
- Tree-top detection output
- Tree-level height–volume model
- Residual diagnostics and performance metrics 

## Skills Demonstrated

- ALS / LiDAR preprocessing
- LAS/LAZ handling in R and lidR
- 3D point-cloud visualization
- DTM generation and height normalization
- Noise and outlier filtering
- Area-based forest inventory modelling
- Regression diagnostics
- Raster prediction and mapping
- Individual tree detection and tree-level modelling 
