# This script analyses beetle community structure across Scotland.
# The workflow examines environmental drivers of species richness
# and community composition using spatial, statistical and ordination methods.

##############################################################
# SECTION 1 – LOAD DATA AND PREPARE COMMUNITY STRUCTURE
##############################################################

# Set working directory
setwd("~/RStudio/Working_Directories/Spatial_Ecology/Assignment2/Beetles")

##############################################################
# INSTALL REQUIRED PACKAGES
##############################################################

# install.packages(c(
#  "sf",
#  "terra",
#  "dplyr",
#  "vegan",
#  "ggplot2"
# ))

##############################################################
# LOAD LIBRARIES
##############################################################

library(sf)
library(terra)
library(dplyr)
library(vegan)
library(ggplot2)

##############################################################
# LOAD DATA
##############################################################

# community data
comm <- read.csv("scot_beetle_community.csv")

# environmental data
env <- read.csv("scot_beetle_env.csv")

# inspect
head(comm)
head(env)

##############################################################
# CREATE SPECIES MATRIX
##############################################################

# Remove non-species columns to create site × species matrix
species_matrix <- comm[, 3:ncol(comm)]

# inspect
head(species_matrix)

##############################################################
# CHECK SPECIES PREVALENCE
##############################################################

# Calculate species occurrence frequencies across sampling sites
# (number of sites in which each species is present)

prevalence <- colSums(species_matrix > 0)

# inspect prevalence
prevalence

# Exploratory check for rare species occurrence
# Retain species present at one or more sites

species_matrix <- species_matrix[, prevalence > 0]

# inspect updated matrix
head(species_matrix)

##############################################################
# COORDINATES
##############################################################

coords <- env[, c("X","Y")]

head(coords)

##############################################################
# SECTION 2 – SPATIAL DATA AND ENVIRONMENTAL EXTRACTION
##############################################################

##############################################################
# CREATE SPATIAL POINT OBJECT
##############################################################

coords_df <- data.frame(x = env$X, y = env$Y)

sites_vect <- vect(coords_df, geom = c("x","y"))

crs(sites_vect) <- "EPSG:27700"

plot(sites_vect)

##############################################################
# LOAD LCMUK RASTER
##############################################################

LCM_raster <- rast("LCMUK_2000.tif")

# Reproject sampling sites to match raster CRS
sites_proj <- project(sites_vect, crs(LCM_raster))

# Plot land cover map with points
plot(LCM_raster, col = hcl.colors(100, "viridis"), main = "Land Cover and Sampling Sites (Scotland)")

points(sites_proj,
       pch = 21,
       bg = "firebrick1",
       col = "black",
       cex = 1.2)

legend("topright",
       inset = c(0.22, 0.01),
       legend = "Sampling sites",
       pch = 21,
       pt.bg = "firebrick1",
       pt.cex = 1.2,
       bty = "o",
       bg = "white")

##############################################################
# Extract land cover values at each sampling location
##############################################################

LCM_extract <- terra::extract(LCM_raster, sites_proj)

head(LCM_extract)

##############################################################
# BUILD ENVIRONMENTAL DATAFRAME
##############################################################

# remove ID column
LCM_extract <- LCM_extract[,-1]

# combine with environmental data
env_data <- cbind(env, LCM_extract)

# rename extracted column
colnames(env_data)[ncol(env_data)] <- "LCM"

# inspect
head(env_data)

##############################################################
# RELABEL LAND COVER CLASSES
##############################################################

# inspect observed classes
table(env_data$LCM)

# convert to factor
env_data$LCM <- factor(env_data$LCM)

# assign labels to observed classes
levels(env_data$LCM) <- c(
  "Broadleaf",
  "Conifer",
  "Arable",
  "Grassland",
  "Wetland",
  "Inland Water"
)

# inspect
table(env_data$LCM)

##############################################################
# SECTION 3 – DATA TRANSFORMATION AND DIVERSITY SETUP
##############################################################

##############################################################
# APPLY HELLINGER TRANSFORMATION
##############################################################

# Hellinger transformation standardises species abundances
# while reducing the influence of highly abundant species

spe_hellinger <- decostand(species_matrix,
                           method = "hellinger")

# inspect
head(spe_hellinger)

##############################################################
# ALPHA DIVERSITY (SPECIES RICHNESS)
##############################################################

# Convert abundance data to presence–absence
species_pa <- species_matrix
species_pa[species_pa > 0] <- 1

# Calculate species richness as number of species present per site
richness <- rowSums(species_pa)

# inspect richness distribution
summary(richness)

# add richness to environmental data
env_data$richness <- richness

head(env_data)

##############################################################
# STANDARDISE ENVIRONMENTAL VARIABLES
##############################################################

# Select continuous environmental predictors
env_scaled <- env_data %>%
  select(
    Org, pH, AvailP, AvailK, Moist,
    Litter, Bryophyte, Plants_m2,
    CanopyHeight, Stem.density,
    Biom0_5, Repro.biom,
    Elevation, Management
  ) %>%
  scale() %>%
  as.data.frame()

# Add richness and land cover back to dataset
env_scaled$richness <- env_data$richness
env_scaled$LCM <- env_data$LCM

# inspect
head(env_scaled)

##############################################################
# PLOT SPECIES RICHNESS DISTRIBUTION
##############################################################

hist(richness,
     breaks = 8,
     col = "grey80",
     border = "grey35",
     bty = "l",
     main = "Distribution of Beetle Species Richness",
     xlab = "Species richness",
     ylab = "Frequency")

# Mean richness line
abline(v = mean(richness),
       col = "firebrick1",
       lwd = 2,
       lty = 2)

##############################################################
# RICHNESS ACROSS LAND COVER TYPES
##############################################################

boxplot(richness ~ LCM,
        data = env_data,
        col = adjustcolor("steelblue", alpha.f = 0.75),
        border = "grey30",
        las = 1,
        bty = "l",
        main = "Species Richness Across Land Cover Types",
        ylab = "Species richness",
        xlab = "Land cover")

##############################################################
# SPATIAL DISTRIBUTION OF SPECIES RICHNESS
##############################################################

# Plot land cover background
plot(LCM_raster,
     col = grey.colors(100, start = 0.95, end = 0.75),
     legend = FALSE,
     main = "Spatial Variation in Beetle Species Richness")

# Create richness colour palette
rich_cols <- colorRampPalette(
  c("lightyellow", "orange", "firebrick1")
)(max(richness))

# Plot richness points using true coordinates
points(sites_proj,
       pch = 21,
       bg = adjustcolor(rich_cols[richness], alpha.f = 0.8),
       col = adjustcolor("black", alpha.f = 0.35),
       cex = richness / 5 + 0.4,
       lwd = 0.4)

# Legend
legend("topright",
       inset = c(0.25, 0.01),
       legend = c("Low richness", "High richness"),
       pch = 21,
       pt.bg = c("lightyellow", "firebrick1"),
       pt.cex = c(1.4, 2.4),
       pt.lwd = 0.4,
       bty = "o",
       bg = "white")

##############################################################
# SECTION 4 – GLM (SPECIES RICHNESS MODELLING)
##############################################################

##############################################################
# BUILD FULL GLM
##############################################################

# Model species richness as a function of environmental variables

glm_full <- glm(
  richness ~ Org + pH + AvailP + AvailK + Moist +
    Litter + Bryophyte + Plants_m2 + CanopyHeight +
    Stem.density + Biom0_5 + Repro.biom +
    Elevation + Management + LCM,
  
  family = poisson(link = "log"),
  data = env_scaled
)

##############################################################
# INSPECT FULL MODEL
##############################################################

summary(glm_full)

##############################################################
# MODEL SELECTION USING AIC
##############################################################

glm_selected <- step(glm_full)

# inspect final model
summary(glm_selected)

##############################################################
# GENERATE PREDICTED VALUES
##############################################################

# Generate predicted richness values from the final GLM
# Used for exploratory assessment of model performance

glm_pred <- predict(glm_selected,
                    type = "response")

# inspect predictions
head(glm_pred)

##############################################################
# OBSERVED VS PREDICTED RICHNESS
##############################################################

# Exploratory diagnostic plot (not included in final report)
# Compares observed richness with model predictions

plot(env_scaled$richness,
     glm_pred,
     xlab = "Observed species richness",
     ylab = "Predicted species richness",
     main = "Observed vs Predicted Species Richness",
     pch = 21,
     bg = adjustcolor("steelblue", alpha.f = 0.6),
     col = adjustcolor("black", alpha.f = 0.35),
     cex = 1.1)

# 1:1 reference line
abline(0, 1,
       col = "firebrick1",
       lwd = 2,
       lty = 2)

# Grid
grid(col = "lightgrey",
     lty = "dotted")

##############################################################
# CHECK POISSON OVERDISPERSION
##############################################################

overdispersion_ratio <- deviance(glm_selected) /
  df.residual(glm_selected)

overdispersion_ratio

##############################################################
# MODEL DIAGNOSTICS
##############################################################

par(mfrow = c(2,2))
plot(glm_selected)
par(mfrow = c(1,1))
        
summary(glm_selected)

##############################################################
# GLM RESPONSE CURVES
##############################################################

# Create two-panel layout
par(mfrow = c(1,2))

##############################################################
# RESPONSE CURVE – ORGANIC MATTER
##############################################################

# Sequence of organic matter values
Org_seq <- seq(min(env_scaled$Org),
               max(env_scaled$Org),
               length.out = 100)

# Prediction dataframe
pred_data_org <- data.frame(
  Org = Org_seq,
  Management = 0
)

# Generate predictions with standard errors
pred_org <- predict(glm_selected,
                    newdata = pred_data_org,
                    type = "link",
                    se.fit = TRUE)

# Back-transform predictions to response scale
org_fit <- exp(pred_org$fit)

org_upper <- exp(pred_org$fit + 1.96 * pred_org$se.fit)
org_lower <- exp(pred_org$fit - 1.96 * pred_org$se.fit)

# Plot observed richness values
plot(env_scaled$Org,
     env_scaled$richness,
     pch = 21,
     bg = adjustcolor("grey50", alpha.f = 0.35),
     col = adjustcolor("black", alpha.f = 0.4),
     cex = 1,
     bty = "l",
     ylim = c(3,14),
     xlab = "Standardised organic matter",
     ylab = "Species richness",
     main = "(a) Organic Matter")

# Confidence interval ribbon
polygon(c(Org_seq, rev(Org_seq)),
        c(org_upper, rev(org_lower)),
        col = adjustcolor("steelblue", alpha.f = 0.18),
        border = NA)

# Fitted response curve
lines(Org_seq,
      org_fit,
      col = "steelblue",
      lwd = 2.5)

##############################################################
# RESPONSE CURVE – MANAGEMENT
##############################################################

# Sequence of management values
Mgmt_seq <- seq(min(env_scaled$Management),
                max(env_scaled$Management),
                length.out = 100)

# Prediction dataframe
pred_data_mgmt <- data.frame(
  Org = 0,
  Management = Mgmt_seq
)

# Generate predictions with standard errors
pred_mgmt <- predict(glm_selected,
                     newdata = pred_data_mgmt,
                     type = "link",
                     se.fit = TRUE)

# Back-transform predictions to response scale
mgmt_fit <- exp(pred_mgmt$fit)

mgmt_upper <- exp(pred_mgmt$fit + 1.96 * pred_mgmt$se.fit)
mgmt_lower <- exp(pred_mgmt$fit - 1.96 * pred_mgmt$se.fit)

# Plot observed richness values
plot(env_scaled$Management,
     env_scaled$richness,
     pch = 21,
     bg = adjustcolor("grey50", alpha.f = 0.35),
     col = adjustcolor("black", alpha.f = 0.4),
     cex = 1,
     bty = "l",
     ylim = c(3,14),
     xlab = "Standardised management intensity",
     ylab = "Species richness",
     main = "(b) Management Intensity")

# Confidence interval ribbon
polygon(c(Mgmt_seq, rev(Mgmt_seq)),
        c(mgmt_upper, rev(mgmt_lower)),
        col = adjustcolor("darkgreen", alpha.f = 0.18),
        border = NA)

# Fitted response curve
lines(Mgmt_seq,
      mgmt_fit,
      col = "darkgreen",
      lwd = 2.5)

# Reset plotting layout
par(mfrow = c(1,1))

##############################################################
# SECTION 5 – NMDS (COMMUNITY COMPOSITION)
##############################################################

##############################################################
# RUN NMDS
##############################################################

# Set seed for reproducibility
set.seed(123)

# Perform NMDS ordination to analyse variation in community composition (beta diversity)
# (non-parametric method suitable for ecological distance data)

# run NMDS using Hellinger-transformed data
beetle_NMDS <- metaMDS(spe_hellinger,
                       k = 2,
                       trymax = 100,
                       distance = "bray")

##############################################################
# NMDS STRESS DIAGNOSTIC
##############################################################

# Stress values below 0.2 generally indicate an acceptable
# representation of ecological dissimilarities

beetle_NMDS$stress

# Exploratory stress diagnostic plot
# Assesses correspondence between ordination distances
# and observed Bray–Curtis dissimilarities

stressplot(beetle_NMDS,
           main = "NMDS Stress Diagnostic")

##############################################################
# EXPLORATORY NMDS PLOT
##############################################################

# Basic ordination plot used for exploratory inspection
# prior to producing publication-style figures

plot(beetle_NMDS)

##############################################################
# EXTRACT NMDS SCORES
##############################################################

# extract site scores
data_scores <- as.data.frame(scores(beetle_NMDS)$sites)

# add site identifiers
data_scores$Site <- comm$Sites

##############################################################
# NMDS PLOT BY LAND COVER
##############################################################

# Add land cover classes to NMDS scores
data_scores$LCM <- env_data$LCM

# Create filtered dataset for ellipse calculation
# (requires sufficient observations per group)
ellipse_data <- data_scores %>%
  group_by(LCM) %>%
  filter(n() >= 4)

# NMDS plot
nmdsPlot <- ggplot(data_scores,
                   aes(x = NMDS1,
                       y = NMDS2,
                       fill = LCM)) +
  
  # Group ellipses
  stat_ellipse(data = ellipse_data,
               aes(colour = LCM),
               linewidth = 0.7,
               alpha = 0.5,
               show.legend = FALSE) +
  
  # Site points
  geom_point(size = 3.5,
             shape = 21,
             alpha = 0.85,
             colour = "black",
             stroke = 0.3) +
  
  # Reference lines
  geom_hline(yintercept = 0,
             linetype = "dashed",
             colour = "grey65",
             linewidth = 0.4) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             colour = "grey65",
             linewidth = 0.4) +
  
  # Colour palette
  scale_fill_manual(values = c(
    "Broadleaf" = "#F4A582",
    "Conifer" = "#B8A200",
    "Arable" = "#4DAF4A",
    "Grassland" = "#00BFC4",
    "Wetland" = "#619CFF",
    "Inland Water" = "#C77CFF"
  )) +
  
  scale_colour_manual(values = c(
    "Broadleaf" = "#F4A582",
    "Conifer" = "#B8A200",
    "Arable" = "#4DAF4A",
    "Grassland" = "#00BFC4",
    "Wetland" = "#619CFF",
    "Inland Water" = "#C77CFF"
  )) +
  
  # Labels
  labs(
    title = "NMDS Ordination of Beetle Community Composition",
    subtitle = "Sites coloured by land cover type",
    x = "NMDS1",
    y = "NMDS2",
    caption = "Stress = 0.20"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10),
    legend.title = element_text(face = "bold"),
    legend.position = c(0.90, 0.24),
    legend.background = element_blank()
  )

nmdsPlot

##############################################################
# SECTION 6 – ENVIRONMENTAL FITTING (envfit)
##############################################################

##############################################################
# FIT ENVIRONMENTAL VARIABLES TO NMDS
##############################################################

# fit environmental variables
env_fit <- envfit(beetle_NMDS,
                  env_data[,c("Org","pH","AvailP","AvailK","Moist",
                              "Litter","Bryophyte","Plants_m2",
                              "CanopyHeight","Stem.density",
                              "Biom0_5","Repro.biom",
                              "Elevation","Management",
                              "LCM")],
                  perm = 999)

##############################################################
# INSPECT RESULTS
##############################################################

env_fit

##############################################################
# PLOT WITH ENVIRONMENTAL VECTORS
##############################################################

# Base NMDS ordination
plot(beetle_NMDS,
     type = "n",
     main = "Environmental Drivers of Beetle Community Composition")

# Axis reference lines
abline(h = 0,
       v = 0,
       lty = 2,
       col = "grey65")

# Site points
points(beetle_NMDS,
       pch = 21,
       bg = adjustcolor("steelblue", alpha.f = 0.75),
       col = adjustcolor("black", alpha.f = 0.4),
       cex = 1.2,
       lwd = 0.4)

# Plot significant environmental vectors only
plot(env_fit,
     p.max = 0.05,
     col = adjustcolor("firebrick1", alpha.f = 0.85),
     cex = 0.8,
     font = 2)


# Stress annotation
mtext("Stress = 0.20",
      side = 1,
      adj = 1,
      line = 4,
      cex = 0.8)

##############################################################
# SECTION 7 – REDUNDANCY ANALYSIS (RDA)
##############################################################

##############################################################
# BUILD RDA MODEL
##############################################################

# RDA is a constrained ordination method that explicitly
# models relationships between community composition and
# environmental predictors

beetle_rda <- rda(
  spe_hellinger ~ Org + pH + AvailP + AvailK +
    Moist + Litter + Bryophyte + Plants_m2 +
    CanopyHeight + Stem.density + Biom0_5 +
    Repro.biom + Elevation + Management,
  
  data = env_scaled
)

##############################################################
# INSPECT RDA SUMMARY
##############################################################

summary(beetle_rda)

##############################################################
# EXTRACT EXPLAINED VARIANCE
##############################################################

# Overall explanatory power
RsquareAdj(beetle_rda)

##############################################################
# PERMUTATION TESTS
##############################################################

# Test significance of full constrained model
anova_rda <- anova.cca(beetle_rda,
                       permutations = 999)

anova_rda

##############################################################
# TEST INDIVIDUAL CANONICAL AXES
##############################################################

anova_axes <- anova.cca(beetle_rda,
                        by = "axis",
                        permutations = 999)

anova_axes

##############################################################
# EXTRACT AXIS EXPLANATORY POWER
##############################################################

rda_summary <- summary(beetle_rda)

# Percentage variance explained by first two axes
rda_summary$cont$importance[2,1:2]

##############################################################
# RDA PLOT
##############################################################

# Define colours for land cover groups
landcols <- c(
  "Broadleaf" = "#F4A582",
  "Conifer" = "#B8A200",
  "Arable" = "#4DAF4A",
  "Grassland" = "#00BFC4",
  "Wetland" = "#619CFF",
  "Inland Water" = "#C77CFF"
)

# Open ordination space
plot(beetle_rda,
     type = "n",
     scaling = 3,
     main = "RDA of Beetle Community Composition")

# Reference lines
abline(h = 0,
       v = 0,
       lty = 2,
       col = "grey70")

##############################################################
# ADD SAMPLING SITES
##############################################################

points(beetle_rda,
       display = "sites",
       scaling = 3,
       pch = 21,
       cex = 1.3,
       bg = landcols[env_data$LCM],
       col = adjustcolor("black", alpha.f = 0.4),
       lwd = 0.4)

##############################################################
# ADD SPECIES SCORES
##############################################################

points(beetle_rda,
       display = "species",
       scaling = 3,
       pch = 3,
       cex = 1.2,
       col = "black")

text(beetle_rda,
     display = "species",
     scaling = 3,
     col = "black",
     cex = 0.55,
     pos = 3)

##############################################################
# FIT ENVIRONMENTAL VECTORS
##############################################################

rda_fit <- envfit(
  beetle_rda,
  env_scaled[,c(
    "Org","pH","AvailP","AvailK","Moist",
    "Litter","Bryophyte","Plants_m2",
    "CanopyHeight","Stem.density",
    "Biom0_5","Repro.biom",
    "Elevation","Management"
  )],
  permutations = 999
)

##############################################################
# PLOT SIGNIFICANT ENVIRONMENTAL VECTORS
##############################################################

plot(rda_fit,
     p.max = 0.05,
     col = adjustcolor("firebrick1", alpha.f = 0.85),
     cex = 0.8,
     font = 2)

# Legend
legend("bottomright",
       inset = c(0.015, 0.02),
       legend = names(landcols),
       pch = 21,
       pt.bg = landcols,
       pt.cex = 1.1,
       bty = "o",
       bg = "white",
       cex = 0.75)

##############################################################
# SUPPLEMENTARY EXPLORATORY ANALYSES
##############################################################

##############################################################
# LOCAL CONTRIBUTION TO BETA DIVERSITY (LCBD)
##############################################################

# Exploratory assessment of site-level contributions
# to overall beta diversity
# Larger LCBD values indicate compositionally unique sites
# Included as supplementary analysis and not used in the final report

function_lcbd <- function(x){
  
  # Apply Hellinger transformation
  spe_hell <- decostand(x, method = "hellinger")
  
  # Empty matrix to store squared deviations
  ss_mat <- spe_hell
  ss_mat[] <- 0
  
  # Calculate squared deviation from species means
  for(i in 1:ncol(spe_hell)){
    
    sp_i <- spe_hell[,i]
    mean_i <- mean(sp_i)
    
    ss_mat[,i] <- (sp_i - mean_i)^2
  }
  
  # Total sum of squares
  ss_total <- sum(ss_mat)
  
  # Compute LCBD values
  lcbd <- rowSums(ss_mat) / ss_total
  
  return(lcbd)
}

##############################################################
# RUN LCBD ANALYSIS
##############################################################

site_lcbd <- function_lcbd(species_matrix)

# inspect
head(site_lcbd)

##############################################################
# SPATIAL VISUALISATION OF LCBD
##############################################################

# Point size scaled according to contribution to beta diversity

scaled_lcbd <- site_lcbd / max(site_lcbd)

plot(coords,
     pch = 21,
     bg = "firebrick1",
     col = "black",
     cex = scaled_lcbd * 6,
     main = "Local Contribution to Beta Diversity (LCBD)",
     xlab = "X coordinate",
     ylab = "Y coordinate")

