

library(pavo)
library(stringr)
library(tidyr)
library(dplyr)
library(car)


# using the same code as provided by Chad Eliason to obtain spectral curves taken at each plumage patch
# because I don't know the details of plumage patch IDs, sample IDs, etc.

# path of directories in your computer
specs <- getspec(where="FMNH Spec Data/", ext="txt", 
                 lim=c(300, 700))

# Fix negative values
specs <- procspec(specs, fixneg ="addmin")


# Extract metadata from names
meta <- str_match(names(specs), "(FMNH_[A-Z0-9]+)_Relative_(\\d+)")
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
specID_unique <- str_pad(1:18, pad="0", width=5)
lookup <- setNames(rep(c('crown','mantle','back','breast','belly','primary'), each=3), specID_unique)
meta_clean$patch <- lookup[meta_clean$specID]


# Create a birdID-patch ID to average by
meta_clean$ID <- paste0(meta_clean$birdID, ".", meta_clean$patch)

# Average specs by ID
specs_clean_avg <- aggspec(specs_clean, by=meta_clean$ID[-1], FUN=mean)


## Subset patch
back.avg <- subset(specs_clean_avg, "back")


#----------------------
# Calculating brightness, which approximates the eumelanin content of feathers.
# lower values correlate with higher eumelanin content.
# from the pavo package:
help(summary.rspec)
# B2 (Mean brightness): Mean relative reflectance over the entire spectral range. 
# This is preferred to B1 since values are easier to compare across studies. REF 4, 12
#4- Delhey, K., A. Johnsen, A. Peters, S. Andersson, and B. Kempenaers. 2003. Paternity analysis reveals opposing selection pressures on crown coloration in the blue tit (Parus caeruleus). Proceedings of the Royal Society B 270:2057-2063.
#12- Siefferman, L. and G. Hill. 2005. UV-blue structural coloration and competition for nestboxes in male eastern bluebirds. Animal Behaviour 69:67-72.

# using back.avg
back.avg.summary <- summary(back.avg)
back.avg.summary$B2

bright.df <- data.frame(sample_ID = rownames(back.avg.summary), 
                        brightness = back.avg.summary$B2)

#----------------------

# Calculating redness, which estimates the melanin (eumelanin and phaeomelanin) composition of feathers
# method by Galvan & Wakamatsu 2016 (https://doi.org/10.1039/C6RA17463A)

# Redness is calculated as the slope of the simple linear regression of  
# percent of light reflectance (%) as the response variable 
# and wavelength (300 to 700 nm) as the explanatory variable.
# low to high values of redness correspond to the colors: 
# black, grey, dark brown, dark orange, light brown and light orange (Galvan & Wakamatsu, 2016).

# Brightness and redness are correlated because they are calculated from the same spectral curves, 
# and reddish, phaeomelanic colors tend to be brighter than eumelanic colors. 




# using back.avg

# converting to data frame
back.avg.df <- as.data.frame(back.avg)


# running a for() loop to calculate a linear regression across all samples
# what this loop does is: 
# from the first to the last sample, 
# run a lm(reflectance ~ wavelength) and retrieve the summary() and slope

# assign number of samples to an object
n.samples <- length(back.avg.df)-1 # n-1 because the first column is the wavelength, not a sample

results.lm <- list() # empty list to store results of summary()
slope.lm <- list() # empty list to store results of slopes (redness)
for (i in 1:n.samples){    #for every "i" in n.samples, do lm(); 
  # back.avg.df[,i+1] to skip the first column, because it is the wavelength:
  model.lm <- lm(back.avg.df[,i+1] ~ wl, data=back.avg.df) # the model formula
  results.lm[[i]] <- summary(model.lm) # summary(), in case you want to see other outputs from the model
  slope.lm[[i]] <- coef(model.lm)[2] # redness, which is the slope
}
# examples of the stored summaries
results.lm[[1]] 
results.lm[[125]]


# preparing a data frame with redness values
# transposing rows to columns
red.df <- t(data.frame(slope.lm))
# adding sample IDs
rownames(red.df) <- colnames(back.avg.df)[-1] # removing first colname ("wl" wavelength)
red.df <- as.data.frame(red.df)
colnames(red.df) <- "redness" # renaming
red.df$sample_ID <- rownames(red.df) # sample_ID as a column

# changing order of columns
red.df <- 
  red.df |> 
  relocate(sample_ID, redness)


# joining brightness and redness into a single data frame
bright.red <- left_join(bright.df,red.df,by="sample_ID")

# saving 
#setwd("~")
#write.table(bright.red, "jacana_back_brightness_redness.txt", 
#            col.names = T, row.names = F, sep=" ", dec=".")


#--------------------------
# plotting


plot(back.avg, col=spec2rgb(back.avg))


## Added taxonomic names, Import values, and Lat, Lon
setwd("~") # specify path of directories in your computer
spec.back <- read.csv(file = "spec.back.names.csv", header = TRUE, sep = ",")



# converting spectral data to rgb (but in hex codes)
# spec2rgb() from pavo package
spec2rgb_jacana <- spec2rgb(back.avg)

# converting hex codes to RGB channels
# col2rgb() from grDevices package
col2rgb_jacana <- data.frame(t(col2rgb(spec2rgb_jacana)))

# checking name correspondence; OK
symdiff(rownames(col2rgb_jacana),spec.back$Sample)
identical(rownames(col2rgb_jacana),spec.back$Sample)

# joining the data sets
spec.back.rgb <- data.frame(spec.back,col2rgb_jacana,bright.red)



library(ggplot2)
library(ggrepel)
plot1 <- 
ggplot(spec.back.rgb,aes(x = redness, y = brightness ))+ 
  geom_point(pch=21,size=4,fill=rgb(spec.back.rgb$red,
                                    spec.back.rgb$green,
                                    spec.back.rgb$blue, maxColorValue = 160)) +
  #geom_text_repel(aes(label=Species),size=2,hjust=0.5, vjust=3)+
  #ggrepel::geom_text_repel(aes(label=Species),
                           #box.padding= 0.2,  
                           #point.padding = 0.2,
                           #col="black",
                           #force = 1,
                           #size=2,
                           #segment.color = 'black',
                           #max.overlaps = 500) +
  labs(x="Redness",y="Brightness") +
  theme_classic()
plot1

# illustrating the correlation between brightness and redness
# care must be taken when interpreting these variables in isolation
# for example, in multiple regression models, both brightness and redness should be added as 
# predictors to account for this correlation 


# To save as a .png file:
setwd("~") # specify path of directories in your computer
png("jacana_brightness_redness.png", 
    units = "in", width = 10, height = 9, res = 600)
plot1
dev.off()


# To save as a .svg vectorized file
library(svglite)
setwd("~") # specify path of directories in your computer
plot1
ggsave(file="jacana_brightness_redness.svg", width = 10, height = 9, dpi = 600)
dev.off()
