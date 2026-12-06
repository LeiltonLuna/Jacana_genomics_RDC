library(tcltk)
library(pavo)
library(stringr)
library(dplyr)
library(ggspatial)
library(ggmap)
library(ggplot2)
library(raster)
library(maptools)
library(sp)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

# path of directories in your computer
specs <- getspec(where="FMNH Spec Data/", ext="txt", 
                 lim=c(300, 700))

# Fix negative values
specs <- procspec(specs, fixneg ="addmin")


# Extract metadata from names
meta <- str_match(names(specs), "(FMNH_[A-Z0-9]+)_Relative_(//d+)")
meta <- as.data.frame(meta)
names(meta) <- c('orig', 'birdID', 'specID')

# Find birds that have more/less than 18 measurements (not sure why)
picks <- names(which(table(meta$birdID)!=18))
picks
drops <- which(meta$birdID %in% picks)

# Clean up specs and metadata
meta_clean <- meta[-drops, ]
specs_clean <- specs[, -drops]
dim(meta_clean)
dim(specs_clean)

# Define patches
# NOTE: change names here to something more meaningful (i.e., not 'patch1')
specID_unique <- str_pad(1:18, pad="0", width=5)
lookup <- setNames(rep(c('crown','mantle','back','breast','belly','primary'), each=3), specID_unique)
meta_clean$patch <- lookup[meta_clean$specID]


# Create a birdID-patch ID to average by
meta_clean$ID <- paste0(meta_clean$birdID, ".", meta_clean$patch)

# Average specs by ID
specs_clean_avg <- aggspec(specs_clean, by=meta_clean$ID[-1], FUN=mean)


## Subset patch
back.avg <- subset(specs_clean_avg, "back")

## Plot spectra colored by how humans perceive the colors
plot(back.avg, col=spec2rgb(back.avg))

## Plot in PCA space
pca <- prcomp(t(back.avg[,-1]))
plot(pca$x[,1:2], bg=spec2rgb(back.avg), pch=21)


## Plot in tetrahedral colorspace
vm <- vismodel(back.avg)
tcs <- colspace(vm)
par(mfrow=c(1,3), mar=c(3,3,1,1), mgp=c(1.5,.5,0), ps=8, mex=.75)
plot(y~x, data=tcs, bg=spec2rgb(back.avg), pch=21)
plot(z~x, data=tcs, bg=spec2rgb(back.avg), pch=21)
plot(z~y, data=tcs, bg=spec2rgb(back.avg), pch=21)
# X seems like best tcs

plot(tcs, pch = 21, bg = spec2rgb(back.avg), perspective = TRUE, range = c(1, 2), cex = 0.5)

# Run visual models to see about how birds would see these differences, phylo analysis, etc...


#write.csv(tcs, file = "spec.back.csv")


## Added taxonomic names, Import values, and Lat, Lon
setwd("C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map") # specify path of directories in your computer
spec.back <- read.csv(file = "spec.back.names.csv", header = TRUE, sep = ",")


#----------------

# Pre-processing plumage color data to create a map

# converting spectral data to rgb (but in hex codes)
# spec2rgb() from pavo package
spec2rgb_jacana <- spec2rgb(back.avg)

# converting hex codes to RGB channels
# col2rgb() from grDevices package
col2rgb_jacana <- data.frame(t(col2rgb(spec2rgb_jacana)))
