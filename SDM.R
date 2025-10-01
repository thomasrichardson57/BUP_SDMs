#packages

library(geodata)
library(terra)

#----1. Conceptualisation----

#Q. 1: What distribution family for pres/abs data?

#Binomial

#----2. Data Preparation----

avi_dat <- read.table('data/Data_SwissBreedingBirds.csv', header = T, 
                       sep = ',')
head(avi_dat)
class(avi_dat)#dataframe

#subset the data to select columns we want to work with

ouzel_cols <- c('Turdus_torquatus', 'bio_5','bio_2', 'bio_14', 'blockCV_tile')
#bio_2 = mean diurnal range, bio_5 = max temp of warmest month, bio_ precip of direst month

ouzel_df <- data.frame(avi_dat)[ouzel_cols]
head(ouzel_df)
summary(ouzel_df)

boxplot(ouzel_df)

#import climate data from WORLDCLIM and clip it to ouzel_df

output_dir <- 'practical1_climdata'

bio_curr <- worldclim_country('Switzerland', version = '2.1', var = 'bio',
                              res = 10, lon = 5.5, lat = 45.5, 
                              path = output_dir)[[c(2,5,14)]]

bio_fut <- cmip6_world(var = 'bio', model = 'CNRM-CM6-1-HR', ssp = '245',
                       res = 10, time = '2041-2060', lon = c(5.96, 47.81),
                       path = output_dir)[[c(2,5,14)]]

###project  the raster data onto a map of switzerland

#spatial mask of switzerland in swiss coords:
bg <- rast("data/CH_mask.tif")

bio_curr <- terra::project(bio_curr, bg)
bio_fut <- terra::project(bio_fut, bg)

#change the project of climate data to match that of bg file
bio_curr <- terra::resample(bio_curr, bg)
bio_fut <- terra::resample(bio_fut, bg)

#make the resolution equivalent to bg
bio_curr <- terra::mask(bio_curr, bg)
bio_fut <- terra::mask(bio_fut, bg)

#clip the extent to match the outline of switz
names(bio_curr) <- c('bio_2', 'bio_5', 'bio_14')
names(bio_fut) <- c('bio_2', 'bio_5', 'bio_14')

plot(bio_curr)

plot(bio_fut)

#questions we should ask about climate data

#probably...

#altitude/toporgraphy mostly

#bio_2 and bio_14 changing more, bio_5 not so much

#possibly the current, but future looks liek it misses the mountains

#----3. Model Fitting----

#fit a binomial glm with all three predictors fitted as linear and square terms
ouzel_df$bio_14 <- as.integer(ouzel_df$bio_14)

mod1 <- glm(Turdus_torquatus ~ bio_5 + I(bio_5^2) + bio_2 + I(bio_2^2) +
              bio_14 + I(bio_14^2), ouzel_df, 
            family = 'binomial')
summary(mod1)

#q2. are they having an important affect?

#everything but bio2 and bio2^2 are sig...
#but effects of bio5^2 and bio_14^2 are quite weak

#----4. Testing and Critiquing our Model----

####4.1 Partial Effects####
#visualising bio 2
bio_2 <- seq(min(ouzel_df$bio_2), max(ouzel_df$bio_2), 0.1)

newdata_bio_2 <- expand.grid(bio_2, mean(ouzel_df$bio_5), 
                             mean(ouzel_df$bio_14))
names(newdata_bio_2) <- c('bio_2', 'bio_5', 'bio_14')
head(newdata_bio_2)

response <- predict(mod1, newdata = newdata_bio_2, type = 'response')
head(response)

plot(newdata_bio_2$bio_2, response, type = 'l',
     xlab = 'bio 2', ylab = 'pr(Ouzel pres)')

#visualisng bio 5
bio_5 <- seq(min(ouzel_df$bio_5), max(ouzel_df$bio_5), 0.1)

newdata_bio_5 <- expand.grid(bio_5, mean(ouzel_df$bio_2), 
                             mean(ouzel_df$bio_14))
names(newdata_bio_5) <- c('bio_5', 'bio_2', 'bio_14')
head(newdata_bio_5)

response <- predict(mod1, newdata = newdata_bio_5, type = 'response')
head(response)

plot(newdata_bio_5$bio_5, response, type = 'l',
     xlab = 'bio 5', ylab = 'pr(Ouzel pres)')

#visualing bio_14
bio_14 <- seq(min(ouzel_df$bio_14), max(ouzel_df$bio_14), 0.1)

newdata_bio_14 <- expand.grid(bio_14, mean(ouzel_df$bio_5), 
                             mean(ouzel_df$bio_2))
names(newdata_bio_14) <- c('bio_14', 'bio_5', 'bio_2')
head(newdata_bio_14)

response <- predict(mod1, newdata = newdata_bio_14, type = 'response')
head(response)

plot(newdata_bio_14$bio_14, response, type = 'l',
     xlab = 'bio 14', ylab = 'pr(Ouzel pres)')

####4.2 Spatial Cross Validation####

#create a training dataset by excluding data from 1 of the 5 blocks that switz 
#has been divided into

#exclude block 1
training1 <- subset(ouzel_df, blockCV_tile!=1) 

#re run the glm
mod2 <- glm(Turdus_torquatus ~ bio_5 + I(bio_5^2) + bio_2 + I(bio_2^2) +
             bio_14 + I(bio_14^2), training1, 
           family = 'binomial')
summary(mod2)

#create a testing dataset. see how the fitted data fits

testing <- subset(ouzel_df, blockCV_tile == 1)
predicted <- predict(mod2, testing, type = 'response') #predicted as a proportion

#take different threshold values (i.e. probability values at which we count a species
#as present or absent)

thresholds <- seq(0,1, 0.001)
tpr <- c() #true positve rate
fpr <- c() #false positive rate

#write a for loop to consider the true positive and the false positive rate
# at each threshold value

for (x in 1: length(thresholds)){
  predicted.pres <- as.numeric(predicted > thresholds[x])
  
  present_correct <- length(which(predicted.pres * testing$Turdus_torquatus == 1))
  present_incorrect <- length(which(testing$Turdus_torquatus - predicted.pres == 1))
  tpr[x] <- present_correct/(present_correct+present_incorrect)
  
  absent_correct <- length(which(predicted.pres + testing$Turdus_torquatus == 0))
  absent_incorrect <- length(which(testing$Turdus_torquatus - predicted.pres == -1))
  fpr[x] <- absent_incorrect/(absent_incorrect + absent_correct)
}

#we can now plot the ROC (receiver operating characteristic) curve

plot(fpr, tpr, xlab = 'False positive rate, 1 - sensitivity', 
     ylab = 'true positive rate, specificity', 
     type = 'l')
abline(0, 1, lty = 2)

#finally, calculate the AUC (area under curve)

sortedvals <- cbind(fpr, tpr)[order(fpr),]
head(sortedvals)

AUC <- 0
for (x in 2:length(sortedvals[,1])){
  AUC <- AUC + (sortedvals[x, 1] - sortedvals[x-1, 1]) * sortedvals[x-1, 2]
}

AUC# = 0.9477... quite high which suggests good model performance

#we also want to decide an optimum probability threshold for mapping:

bestthreshold <- thresholds[which.max(tpr + (1-fpr))]
bestthreshold

#----5. Prediction----

#final step is to predict where might be suitable for ring ouzels in the future...

#start by plotting current data
bio_curr_df <- as.data.frame(bio_curr, xy = T, na.rm = F)
head(bio_curr_df)

bio_curr_df$pred_glm <- predict(mod1, bio_curr_df, type = 'response')
head(bio_curr_df)

bio_curr_df$bin_glm <- ifelse(bio_curr_df$pred_glm > bestthreshold, 1, 0)
head(bio_curr_df)

r_pred_curr <- rast(as.matrix(bio_curr_df[, -c(3 : 5)]), type = 'xyz')
plot(r_pred_curr)

#and future data...
bio_fut_df <- as.data.frame(bio_fut, xy = T, na.rm = F)
head(bio_fut_df)

bio_fut_df$pred_glm <- predict(mod1, bio_fut_df, type = 'response')
head(bio_fut_df)

bio_fut_df$bin_glm <- ifelse(bio_fut_df$pred_glm > bestthreshold, 1, 0)
head(bio_fut_df)

r_pred_fut <- rast(as.matrix(bio_fut_df[, -c(3 : 5)]), type = 'xyz')
plot(r_pred_fut)

#predicts range contraction...? towards the mountains, extirpation in the north

#----Extra bunf below----

#----1. Find the variables that best predict Hobby presence----

#all bio clim variables are in cols 69-87
hobby_cols <- c('Falco_subbuteo', colnames(avi_dat[,69:87]), 'blockCV_tile')

hobby_df <- data.frame(avi_dat)[hobby_cols]
head(hobby_df)
summary(hobby_df)

boxplot(hobby_df)

####model simplification####

#code from ELM to do it automatically
model <- glm(
  Falco_subbuteo ~ bio_1 + I(bio_1^2) + bio_2 + I(bio_2^2) +bio_3 + I(bio_3^2) +
    bio_4 + I(bio_4^2) + bio_5 + I(bio_5^2) + bio_6 + I(bio_6^2) + 
    bio_7 + I(bio_7^2) + bio_8 + I(bio_8^2) + bio_9 + I(bio_9^2) + 
    bio_10 + I(bio_10^2) + bio_11 + I(bio_11^2) + bio_12 + I(bio_12^2) +
    bio_13 + I(bio_13^2) + bio_14 + I(bio_14^2),
  data = hobby_df, family = 'binomial'
)

repeat {
  model_summary <- summary(model)
  p_values <- coef(model_summary)[,"Pr(>|z|)"]
  max_p_values <- max(p_values[-1])
  term_to_remove <- names(which.max(p_values[-1]))
  if (max_p_values < 0.05){
    break
  }
  formula <- as.formula(paste('Falco_subbuteo ~', paste(
    setdiff(names(p_values)[-1], term_to_remove), collapse = '+'
  )))
  model <- glm(formula, data = hobby_df, family = 'binomial')
}

summary(model)






















