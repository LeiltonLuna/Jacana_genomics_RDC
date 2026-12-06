



### Worldclim data
### tips from: https://gis.stackexchange.com/questions/227585/how-to-use-r-to-extract-data-from-worldclim
library(raster)
library(sp)
library(geodata)
library(dplyr)
library(stringr)
library(brms)
library(bayestestR)
library(pavo)
library(ggplot2)

packageVersion("geodata")

# path in your computer
setwd("C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map")
jacana.df <- read.csv(file = "spec.back.names.csv", header = TRUE, sep = ",")

#removing coordinates with NA
ID.NAs <- jacana.df |> dplyr::select(Lat) |> is.na() |> which()
jacana.df[ID.NAs,]
jacana.df <- jacana.df[-ID.NAs,]

#--------
#getting bioclimatic variables with 2.5 resolution
# path to store zipped bioclim data in your computer
geodata_path()
path1 <- c("C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map")

bioclim <-  worldclim_global(var="bio",res=2.5, 
                             lon=jacana.coord.df$Long,
                             lat=jacana.coord.df$Lat,
                             path=path1)

# dataframe with longitude first e latitude second
coords <-  data.frame(Long=jacana.df$Long,
                      Lat=jacana.df$Lat)

# reference for the meaning of bioclim variables: https://www.worldclim.org/data/bioclim.html
bioclim.values <-  extract(bioclim, coords)

jacana.df2 <- data.frame(jacana.df,bioclim.values)


setwd("C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map")
#write.csv(jacana.df2,  file= "spec.back.names.bioclim.csv")
#write.table(jacana.df2,  file= "spec.back.names.bioclim.txt", append = F, sep = " ", dec = ".", row.names = TRUE, col.names = TRUE)


#----------------
# loading color data that was previously calculated (see jacana_brightness_redness_script.R)
setwd("C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map")
jacana.back.color <- read.csv("jacana_back_brightness_redness.csv")
# rename sample column
jacana.back.color <- jacana.back.color |> rename(Sample=sample_ID)

# left-joining
jacana.df3 <- left_join(jacana.df2,jacana.back.color,by="Sample")



range(jacana.df3$brightness)
range(jacana.df3$redness)
hist(log(jacana.df3$brightness))
# transformations
names(jacana.df3)
jacana.df3 <- jacana.df3 |> mutate(
  brightness.logit = car::logit(brightness),
  redness.logit = car::logit(redness),
  brightness.log = log(brightness),
  redness.log = log(redness),
  temp.log = log(wc2.1_2.5m_bio_1),
  precip.log = log(wc2.1_2.5m_bio_12),
  
  brightness.scale = scale(brightness)[,1],
  redness.scale = scale(redness)[,1],
  temp.scale = scale(wc2.1_2.5m_bio_1)[,1],
  precip.scale = scale(wc2.1_2.5m_bio_12)[,1],
  Lat.scale = scale(Lat)[,1],
  Long.scale = scale(Long)[,1],
)

hist(jacana.df3$brightness.scale)
hist(jacana.df3$brightness.logit)
hist(jacana.df3$redness.scale)
hist(jacana.df3$redness.logit)
hist(jacana.df3$temp.log)
hist(jacana.df3$temp.scale)

jacana.df3 |> count(Species)
#----------------

# lm() models
fit.lm.1 <- lm(brightness.logit ~ 
                 Lat.scale + 
                 Long.scale +
                 temp.log * 
                 precip.log, 
               data=jacana.df3)
summary(fit.lm.1)
plot(jacana.df3$temp.log,jacana.df3$brightness.logit)


fit.lm.2 <- lm(brightness.scale ~ 
                 Lat.scale + 
                 Long.scale +
                 temp.scale * 
                 precip.scale, 
               data=jacana.df3)
summary(fit.lm.2)


fit.lm.3 <- lm(redness.logit  ~ 
                 Lat.scale + 
                 Long.scale +
                 temp.scale * 
                 precip.scale, 
               data=jacana.df3)
summary(fit.lm.3)

fit.lm.4 <- lm(redness.scale  ~ 
                 Lat.scale + 
                 Long.scale +
                 temp.scale * 
                 precip.scale, 
               data=jacana.df3)
summary(fit.lm.4)
#----------------
# Bayesian models
library(brms)


# brightness and redness together

# scale

prior.mv.1 <- c(set_prior("normal(0,1)", class = "b", resp="brightnessscale"),
                set_prior("normal(0,1)", class = "b", resp="rednessscale"))

formula.mv.1 <- brms::bf(mvbind(brightness.scale,
                                redness.scale) ~   
                           Lat.scale +
                           Long.scale +
                           temp.log *
                           precip.log) 


fit.bright.red.1 <- brm(formula.mv.1 + set_rescor(T),
                        data=jacana.df3,
                        prior = prior.mv.1,
                        family = gaussian(),
                        thin = 1,
                        init = 0,
                        iter = 10000, 
                        chains = 4,
                        cores = 4,
                        seed = 5022026.1)
summary(fit.bright.red.1)
pd_to_p(p_direction(fit.bright.red.1))
bayes_R2(fit.bright.red.1,resp="brightnessscale")
bayes_R2(fit.bright.red.1,resp="rednessscale")
pp_check(fit.bright.red.1,ndraws=50, resp="brightnessscale")
pp_check(fit.bright.red.1,ndraws=50, resp="rednessscale")
plot(conditional_effects(fit.bright.red.1),points=T, ask=F)

mcmc_plot(fit.bright.red.1, type="acf")


#-------------------
# preparing the scatterplot of brms model with RGB colors
# fetching Jacana back spec data to prepare RGB data
# path of directories in your computer
specs <- getspec(where="C:/Users/gmace/Dropbox/Universidades/01 Duke/Data_&_Scripts/Jacanas Plumage Color and Map/FMNH Spec Data/FMNH Spec Data", ext="txt", 
                 lim=c(300, 700))

# Fix negative values
specs <- procspec(specs, fixneg ="addmin")


## Extract metadata from names
# meta <- stringr::str_match(names(specs), "(FMNH_[A-Z0-9]+)_Relative_(//d+)") ##not working anymore
# meta <- as.data.frame(meta)
# names(meta) <- c('orig', 'birdID', 'specID')

# update Feb.2026: using str_split_fixed instead of str_match:
meta <- stringr::str_split_fixed(names(specs),"_", 4)
meta <- as.data.frame(meta)
names(meta) <- c('orig', 'birdID','Relative', 'specID')
meta$Relative=NULL
# removing first row with empty values
meta <- meta[-1,]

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
#specs_clean_avg <- aggspec(specs_clean, by=meta_clean$ID[-1], FUN=mean) #ID[-1] no longer used; see meta <- meta[-1,] above
# update Feb.2026: 
specs_clean_avg <- aggspec(specs_clean, by=meta_clean$ID, FUN=mean)

## Subset patch
back.avg <- subset(specs_clean_avg, "back")


## Plot spectra colored by how humans perceive the colors
plot(back.avg, col=spec2rgb(back.avg))

# hex colors
HEX.colors <- spec2rgb(back.avg)
# converting to RGB colors
col_rgb_jacana <- data.frame(t(col2rgb(HEX.colors)))


#-----

#removing individuals with no geographical coordinates in col_rgb_jacana too
jacana.df3$Sample2 <- str_replace(jacana.df3$Sample,"FMNH_","")
ID.match <- which(rownames(col_rgb_jacana) %in% jacana.df3$Sample2)
col_rgb_jacana2 <- col_rgb_jacana[ID.match,]
jacana.df4 <- data.frame(jacana.df3,col_rgb_jacana2)

#-----------------------
# scatterplot of brms model with RGB colors


plot(jacana.df4$brightness,jacana.df4$redness)


# check if fit.bright.red.1 or fit.bright.red.2
cond.eff.fit.bright.red.1 <- conditional_effects(fit.bright.red.2,plot=F)
names(cond.eff.fit.bright.red.1)


plot.fit.bright.red.1.2 <- 
  plot(cond.eff.fit.bright.red.1, theme=theme_classic(),
       plot=F,
       ask=F,
       points=T, 
       point_args=list(size=5, 
                       alpha=.5,
                       pch=21, 
                       fill="transparent", 
                       colour="transparent", stroke=1), # height=0.05, width = 0.05
       line_args = list(fill="gray50", 
                        colour="black",
                        size=1.5,alpha=0.70))[[1]] 
plot.fit.bright.red.1.2



plot.fit.bright.red.1.3 <-  
  plot.fit.bright.red.1.2  +
  geom_point(
    aes(x = Lat.scale, y = brightness.scale),
    data=jacana.df4,
    inherit.aes = F,
    pch=21,
    size = 7,
    alpha=0.8, 
    color="black",
    fill=rgb(jacana.df4$red,
             jacana.df4$green,
             jacana.df4$blue, maxColorValue = 255),
    show.legend = F
  ) +
  ylab("Brightness (Scaled)") +
  xlab("Latitude (Scaled)") +
  #ylim(0,100) + 
  #RcmdrPlugin.KMggplot2::theme_simple(base_size = 14, base_family = "sans") +
  theme_classic() +
  theme(axis.text.x = element_text(face = "plain", color = "black", size = 27),
        axis.text.y = element_text(face = "plain", color = "black", size = 27),
        axis.title.x = element_text(face = "plain", color = "black", size = 27), 
        axis.title.y = element_text(face = "plain", color = "black", size = 27), 
        #axis.ticks = element_blank(),
        axis.ticks.length=unit(0.4, "cm"),
        legend.text = element_text(face = "plain", color = "black", size = 9),
        legend.position = 'bottom',
        legend.direction = "horizontal",
        legend.title = element_blank()) 
plot.fit.bright.red.1.3

setwd("C:/Users/gmace/Desktop")
# ggsave("brightness vs. latitude (scaled).png",width = 10,height = 9,dpi = 600)
# plot.fit.bright.red.1.3
# dev.off()



#-------------------
names(cond.eff.fit.bright.red.1)

plot.fit.bright.red.1.4 <- 
  plot(cond.eff.fit.bright.red.1, theme=theme_classic(),
       plot=F,
       ask=F,
       points=T, 
       point_args=list(size=5, 
                       alpha=.5,
                       pch=21, 
                       fill="transparent", 
                       colour="transparent", stroke=1), # height=0.05, width = 0.05
       line_args = list(fill="gray50", 
                        colour="black",
                        size=1.5,alpha=0.70))[[1]] 
plot.fit.bright.red.1.4



plot.fit.bright.red.1.5 <-  
  plot.fit.bright.red.1.4  +
  geom_point(
    aes(x = Lat.scale, y = redness.scale),
    data=jacana.df4,
    inherit.aes = F,
    pch=21,
    size = 7,
    alpha=0.8, 
    color="black",
    fill=rgb(jacana.df4$red,
             jacana.df4$green,
             jacana.df4$blue, maxColorValue = 255),
    show.legend = F
  ) +
  ylab("Redness (Scaled)") +
  xlab("Latitude (Scaled)") +
  #ylim(0,100) + 
  #RcmdrPlugin.KMggplot2::theme_simple(base_size = 14, base_family = "sans") +
  theme_classic() +
  theme(axis.text.x = element_text(face = "plain", color = "black", size = 27),
        axis.text.y = element_text(face = "plain", color = "black", size = 27),
        axis.title.x = element_text(face = "plain", color = "black", size = 27), 
        axis.title.y = element_text(face = "plain", color = "black", size = 27), 
        #axis.ticks = element_blank(),
        axis.ticks.length=unit(0.4, "cm"),
        legend.text = element_text(face = "plain", color = "black", size = 9),
        legend.position = 'bottom',
        legend.direction = "horizontal",
        legend.title = element_blank()) 
plot.fit.bright.red.1.5

setwd("C:/Users/gmace/Desktop")
# ggsave("redness vs. latitude (scaled).png",width = 10,height = 9,dpi = 600)
# plot.fit.bright.red.1.5
# dev.off()



library(patchwork)
plot.bright.red.1 <- 
  plot.fit.bright.red.1.3 + plot.fit.bright.red.1.5 +
  plot_layout(ncol=2, nrow=1) &
  plot_annotation(tag_levels=c("a","b"),
                  tag_prefix="(",
                  tag_suffix=")") &
  theme(plot.tag = element_text(size = 30))
plot.bright.red.1


setwd("C:/Users/gmace/Desktop")
ggsave("brightness & redness vs. latitude (scaled).png",width = 20,height = 10,dpi = 600)
plot.bright.red.1
dev.off()
