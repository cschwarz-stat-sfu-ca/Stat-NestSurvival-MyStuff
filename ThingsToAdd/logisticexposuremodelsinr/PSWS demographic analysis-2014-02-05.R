# first step is to clear R
rm(list=ls())

# next step is to load Excel
#require(xlsx)

# next step is to set working directory
#setwd("C:\\Users\\Jim\\Documents\\Jim\\Intensive Forest Management\\Avian demography\\Data\\PSWS demography data\\Data analysis")

# next code reads in nest survival dat 
nest.survival.data <- read.csv("PSWS nest survival data_final.csv",
                               as.is=TRUE, strip.white=TRUE,
                               na.strings=c("NA","."))
head(nest.survival.data)
summary(nest.survival.data)
str(nest.survival.data)

# next code reads in data related to stand treatments
stand.treatments <- read.csv("Stand treatment assignments_final.csv",
                             as.is=TRUE, strip.white=TRUE,
                             na.strings=c("NA","."))
head(stand.treatments)
summary(stand.treatments)
str(stand.treatments)

# next code merges together nest survival data and stand treatment data
working.data <- merge(stand.treatments, nest.survival.data, by="Stand", all=TRUE)
str(working.data)
working.data[,c("Block.x","Block.y")]
nest.survival.data[120:125,]

# Search for mis-match in levels
sort(unique(nest.survival.data$Stand))
sort(unique(stand.treatments$Stand))

# next code removes extra columns
working.data$BlockName <- NULL
working.data$Block.y <- NULL
working.data$StandName <- NULL

# next line renames Block.x to Block
names(working.data)[ names(working.data)=="Block.x"] <- "Block"


# create Treatment as an ordered factor
working.data$Treatment <- factor(working.data$Treatment, levels=c("Control","Light","Moderate", "Intensive"), order=TRUE)



# double-check the structure of the data after making all of the above changes
head(working.data)
summary(working.data)
str(working.data)


# need to remove some nests...those without exposure days and those with 0 exposure days
# first step changes TotExpDays = 0 to NA
working.data$TotExpDays[working.data$TotExpDays==0]<-NA
final.nest.data <- working.data[ !is.na(working.data$TotExpDays),]
dim(final.nest.data)



# next two lines is original chat data from Shaffer(2004)...expos in his data = TotExpDays in our data
# nestdata<-read.table("http://data.prbo.org/tools/NestSurvival/chat.txt")
# chat.glm.logexp<-glm(survive/trials~parastat+nest_ht*patsize,family=binomial(logexp(days=nestdata$expos)),data=nestdata)

final.nest.data$InitDate1
final.nest.data$Treatment

final.nest.data$Block <- factor(final.nest.data$Block)
final.nest.data$Block

final.nest.data$Success
final.nest.data$Trials

final.nest.data$TotExpDays

# There are still some missing values. These must be excluded, else glm and the like fail
row.has.na <- apply(final.nest.data, 1, function(x){
  any(is.na(x[c("InitDate1","Treatment","Block","Success","TotExpDays")]))})
sum(row.has.na)
final.nest.data[row.has.na,]

final.nest.data <- final.nest.data[!row.has.na,]

length(final.nest.data$NoFledged)
sum(final.nest.data$NoFledged)

nest.collect <-table(final.nest.data$Treatment)
nest.collect


NoFledged.Control <- subset(final.nest.data, Treatment=="Control")
NoFledged.Light <- subset(final.nest.data, Treatment=="Light")
NoFledged.Moderate <- subset(final.nest.data, Treatment=="Moderate")
NoFledged.Intensive <- subset(final.nest.data, Treatment=="Intensive")

sum(NoFledged.Control$NoFledged)
sum(NoFledged.Light$NoFledged)
sum(NoFledged.Moderate$NoFledged)
sum(NoFledged.Intensive$NoFledged)



require(lme4)
require(nlme)

# next function is logistic-exposure link function, from Mark Herzog
# http://www.npwrc.usgs.gov/resource/birds/nestsurv/download/CreateLogisticExposureFamily.R

logexp <- function(days = 1)
{
  #browser()
  linkfun <- function(mu) qlogis(mu^(1/days))
  linkinv <- function(eta) plogis(eta)^days
  mu.eta <- function(eta) days * plogis(eta)^(days-1) *
      .Call(stats:::C_logit_mu_eta, eta, PACKAGE = "stats")
# See http://stackoverflow.com/questions/19010174/error-using-call-in-r-3-0
#   .Call("logit_mu_eta", eta, PACKAGE = "stats")
  valideta <- function(eta) TRUE
   link <- paste("logexp(", deparse(substitute(days)), ")",sep="")
#  link <- paste("logexp(", days, ")", sep="")
  structure(list(linkfun = linkfun, linkinv = linkinv,
                 mu.eta = mu.eta, valideta = valideta, name = link),
            class = "link-glm")
}
res <-binomial(logexp(3))


# The response variable for glmer() for logistic regression follows that 
# of lmer() which follows glm() which is a bit tricky. 
# This can be specified in a number of ways:
# - individual values as 0/1 where 0=failure and 1= success
#- 2 column matrix with number of success and number of failures in each row
# - a fraction (success/trials) but then the weight argument must be the number of trials.
#
# In this case, the number of Trials is always 1, so I will use the first option

# See also
# http://stackoverflow.com/questions/19010174/error-using-call-in-r-3-0

result.sparrow <- glmer(Success ~ Treatment + InitDate1 + (1 | Block),
                        data=final.nest.data,
                        family=binomial(logexp(days=final.nest.data$TotExpDays)))

require(lsmeans)



result.sparrow.lsmeans <- lsmeans::lsmeans(result.sparrow, pairwise~Treatment)
marginal.daily.survival <- result.sparrow.lsmeans[[1]]
marginal.daily.survival

marginal.daily.survival$dailysur     <- 1/(1+exp(-marginal.daily.survival$lsmean))
marginal.daily.survival$dailysur.lcl <- 1/(1+exp(-marginal.daily.survival$asymp.LCL))
marginal.daily.survival$dailysur.ucl <- 1/(1+exp(-marginal.daily.survival$asymp.UCL))
marginal.daily.survival$dailysur.se  <- marginal.daily.survival$SE*
  marginal.daily.survival$dailysur *(1-marginal.daily.survival$dailysur)
marginal.daily.survival



odds.ratio <- result.sparrow.lsmeans[[2]]
odds.ratio$or     <- exp(odds.ratio$estimate)
odds.ratio$or.lcl <- exp(odds.ratio$estimate - 1.96*odds.ratio$SE)
odds.ratio$or.ucl <- exp(odds.ratio$estimate + 1.96*odds.ratio$SE)
odds.ratio$or.se  <- odds.ratio$SE*odds.ratio$or
odds.ratio



#*** CJS ***
# Using ggplot
library(ggplot2)
plot001 <- ggplot(data=marginal.daily.survival, 
                  aes(x=Treatment, y=dailysur))+
  ggtitle("Full dataset")+
  xlab("Treatment")+ylab("Daily survival and 95% CI")+
  geom_point()+
  geom_errorbar(aes(ymin=dailysur.lcl, ymax=dailysur.ucl,
                    width=0), color="red")
plot001


#################################################################
# *** CJS *** Changes made in this code block
# next step looks at cover values relative to survival

cover.data <- read.csv("PSWS nest vegetation data_final.csv",# *** CJS **** changed file name
                            as.is=TRUE, strip.white=TRUE,
                            na.strings=c("NA","."))
cover.data[1:10,]
# Fix some of the names in the data frame
names(cover.data)
names(final.nest.data)
names(cover.data)[names(cover.data)=='Nest.ID'] <- "NestID"

intersect(names(cover.data), names(final.nest.data)) # check that names match
# Find which NestIDs don't match
setdiff(cover.data$NestID, final.nest.data$NestID)

# This merge will SKIP records for which NestID has not match (see previous line)
nest.cover.data <- merge(cover.data, final.nest.data, by="NestID")
dim(nest.cover.data)
head(nest.cover.data)

# Define the TotalCover variable
# Notice that some of these values were missing 
nest.cover.data$X..overhead.cover <- as.numeric(nest.cover.data$X..overhead.cover)
nest.cover.data$X..overhead.cover
sum(is.na(nest.cover.data$X..overhead.cover))


nest.cover.data$TotalCover <- with(nest.cover.data, X..overhead.cover +
        X..side.cover..N. + X..side.cover..E. + X..side.cover..S. +  X..side.cover..W.) 

# Look at some statistics about TotalCOver. 2 missing values and one seem to be around 1500 which seems odd
nest.cover.data$TotalCover
sum(is.na(nest.cover.data$TotalCover))
summary(nest.cover.data$TotalCover)

# Lets remove the lines with missing data and the odd value
dim(nest.cover.data)
nest.cover.data <- nest.cover.data[ !is.na(nest.cover.data$TotalCover) & nest.cover.data$TotalCover < 600,]
dim(nest.cover.data)

# Notice that lmer doesn't give you p-values for ANOVA (groan), so you need to use
# the lmerTest package
library(lmerTest)
TotalCover.output <- lmer(TotalCover ~ Treatment + (1 | Block),
                          data=nest.cover.data)
summary(TotalCover.output)
anova(TotalCover.output)

# Because lmerTest "overrides" the lsmeans() package, you need to be careful in 
# getting the correct function. It also turns out that lmerTest doesn't deal properly with its lsmeans() function
# with ordered factors (R is free, but not cheap)
nest.cover.data$Treatment.UO <- factor(as.character(nest.cover.data$Treatment))
TotalCover.output.UO <- lmer(TotalCover ~ Treatment.UO + (1 | Block),
                          data=nest.cover.data)

# This is the output from the lmerTest package. Not adjust for Tukey Comparison.
lsmeans(TotalCover.output, test.effs='Treatment') # fails because factor is order (argh

lsmeans(TotalCover.output.UO, test.effs="Treatment.UO")
difflsmeans(TotalCover.output.UO, test.effs="Treatment.UO")

# This is the output from the lsmeans() package. Adjusted for Tukey Comparison.
# The lsmeans() package also works with ordered factors
# the lsmeans::lsmeans() indicates that you want the lsmeans() function the lsmeans packages
lsmeans::lsmeans(TotalCover.output.UO, cld ~ Treatment.UO)
lsmeans::lsmeans(TotalCover.output,    cld ~ Treatment)


#################################################################

## subsetting data to remove Grande Ronde and Forest Grove because of limited nests
## take-home is same pattern holds without these nests, but leave it to increase sample size

# reduced.nest.data <- final.nest.data[ ! final.nest.data$Block %in% c('Forest Grove','Grande Ronde'), ]

## check dimensions to make sure only 34 rows were dropped
# dim(final.nest.data)
#dim(reduced.nest.data)

#result.reduced.sparrow <- glmer(Success ~ Treatment + InitDate1 + (1 | Block),
                                # data=reduced.nest.data,
                                # family=binomial(logexp(days=final.nest.data$TotExpDays)))

#require(lsmeans)
#lsmeans(result.reduced.sparrow, pairwise~ Treatment)

#result.reduced.sparrow.lsmeans <- lsmeans(result.reduced.sparrow, pairwise~Treatment)
#reduced.marginal.daily.survival <- result.reduced.sparrow.lsmeans[[1]]
#reduced.marginal.daily.survival

#reduced.marginal.daily.survival$dailysur     <- 1/(1+exp(-reduced.marginal.daily.survival$lsmean))
#reduced.marginal.daily.survival$dailysur.lcl <- 1/(1+exp(-reduced.marginal.daily.survival$asymp.LCL))
#reduced.marginal.daily.survival$dailysur.ucl <- 1/(1+exp(-reduced.marginal.daily.survival$asymp.UCL))
#reduced.marginal.daily.survival$dailysur.se  <- reduced.marginal.daily.survival$SE*
#reduced.marginal.daily.survival$dailysur *(1-reduced.marginal.daily.survival$dailysur)
#reduced.marginal.daily.survival

#reduced.odds.ratio <- result.reduced.sparrow.lsmeans[[2]]
#reduced.odds.ratio$or     <- exp(reduced.odds.ratio$estimate)
#reduced.odds.ratio$or.lcl <- exp(reduced.odds.ratio$estimate - 1.96*odds.ratio$SE)
#reduced.odds.ratio$or.ucl <- exp(reduced.odds.ratio$estimate + 1.96*odds.ratio$SE)
#reduced.odds.ratio$or.se  <- reduced.odds.ratio$SE*odds.ratio$or
#reduced.odds.ratio

## checking to see what output file is...list
#typeof(marginal.daily.survival)
#str(marginal.daily.survival)
#names(marginal.daily.survival)

## mfrow gives row x col; mar = c() gives margin space on bottom, left, top, right of figures

#par(mfrow = c(2, 1), mar = c(4, 6, 4, 2))

## PSWS daily nest survival data for entire dataset
#stripchart(dailysur ~ Treatment,
      # data=marginal.daily.survival, pch=19, col="red",
      # vertical=TRUE,
      #     xlab="Treatment",
      #    ylab="Daily survival and 95% CI",
      #   ylim=range(marginal.daily.survival
      #                [,c("dailysur.lcl","dailysur.ucl")]),
      #     main="Full dataset")
#with(marginal.daily.survival,
#     segments(as.numeric(Treatment), dailysur.lcl, as.numeric(Treatment), dailysur.ucl, col='red'))



# PSWS daily nest survival data for reduced dataset (excluding Forest Grove and Grande Ronde)
#stripchart(dailysur ~ Treatment,
#           data=reduced.marginal.daily.survival, pch=17, col='blue',
#           vertical=TRUE,
#           xlab="Treatment",
#           ylab="Daily survival and 95% CI",
#           ylim=range(reduced.marginal.daily.survival
#                      [,c("dailysur.lcl","dailysur.ucl")]),
#           main="Reduced dataset")
#with(reduced.marginal.daily.survival,
#     segments(as.numeric(Treatment), dailysur.lcl, as.numeric(Treatment), dailysur.ucl, col='blue'))

#*** CJS *** Using ggplot2
#plot002 <- ggplot(data=reduced.marginal.daily.survival, 
#                  aes(x=Treatment, y=dailysur))+
#           ggtitle("Reduced dataset")+
#           xlab("Treatment")+ylab("Daily survival and 95% CI")+
#           geom_point()+
#           geom_errorbar(aes(ymin=dailysur.lcl, ymax=dailysur.ucl,
#                             width=0), color="blue")
#plot002


# earlier plots below

#plot(InitDate1 ~ Elevation, working.data, pch = 19, xlab = "Elevation (m)", ylab = "Day of year (121 = May 1)")

#hist(working.data$InitDate1, xlab = "Elevation (m)", ylab = "Day of year (121 = May 1)", las = 1, main = NULL)
#box()


#boxplot(working.data$InitDate1 ~ Block, working.data, xlab = "Block", ylab = "Nest initiation date (121 = 1 May)", ylim = c(120, 215),
#        subset = Treatment ==  "Control", at = c(1:6) - 0.25, boxwex = 0.08, xaxt = "n", col = "grey")
#boxplot(working.data$InitDate1 ~ Block, working.data, xlab = "Block", ylab = "Nest initiation date (121 = 1 May)", 
#        subset = Treatment ==  "Light", add = TRUE, at = c(1:6) - 0.125, boxwex = 0.08, xaxt = "n", col = "green")
#boxplot(working.data$InitDate1 ~ Block, working.data, xlab = "Block", ylab = "Nest initiation date (121 = 1 May)", 
#        subset = Treatment ==  "Moderate", add = TRUE, at = c(1:6) + 0.125, boxwex = 0.08, xaxt = "n", col = "yellow")
#boxplot(working.data$InitDate1 ~ Block, working.data, xlab = "Block", ylab = "Nest initiation date (121 = 1 May)", 
#        subset = Treatment ==  "Intensive", add = TRUE, at = c(1:6) + 0.25, boxwex = 0.08, xaxt = "n", col = "red")
#axis(side = 1, at = c(1, 2, 3, 4, 5, 6), labels = c("Black Rock", "Forest Grove", "Grand Ronde", "Luckiamute", "Trask", "Willamina"))
#legend("topleft", c("Control", "Light", "Moderate", "Intensive"), fill = c("grey", "yellow", "green", "red"), cex=0.8)


#################################################################

# Next component looks at production of offspring by treatment


offspring.output <- glmer(NoFledged ~ Treatment + InitDate1 + (1 | Block),
                        data=final.nest.data, family=poisson)
summary(offspring.output)

# *** CJS *** Unfortunately there is no equivalent of the type3 option
# in Proc Glimmix to get the ominbus test for treatment in R!
# Notice that the anova() function does not compute any p-value etc (groan)
# Read http://glmm.wikidot.com/faq
anova(offspring.output, test="Chisq")
# But we can do a likelihood ratio test by dropping 1 term at a time
drop1(offspring.output, test="Chisq")


## *** CJS ***Do the multiple comparison
## Notice the cld option in lsmeans which does the compact letter display
library(lsmeans)
lsmeans(offspring.output, cld~ Treatment)


# *** CJS *** Look for overdispersion
# Read http://stats.stackexchange.com/questions/57395/how-to-test-for-overdispersion-in-poisson-glmm-with-lmer-in-r
overdisp_fun <- function(model) {
  ## number of variance parameters in 
  ##   an n-by-n variance-covariance matrix
  vpars <- function(m) {
    nrow(m)*(nrow(m)+1)/2
  }
  model.df <- sum(sapply(VarCorr(model),vpars))+length(fixef(model))
  rdf <- nrow(model.frame(model))-model.df
  rp <- residuals(model,type="pearson")
  Pearson.chisq <- sum(rp^2)
  prat <- Pearson.chisq/rdf
  pval <- pchisq(Pearson.chisq, df=rdf, lower.tail=FALSE)
  c(chisq=Pearson.chisq,ratio=prat,rdf=rdf,p=pval)
}
overdisp_fun(offspring.output)
## This gives an overdispersionof 1.27 which isn't bad. 
## I wouldn't worry that the p-value is very small.




# *** CJS ***
# Look at the residual plots.
# The residual plot looks funny because of the discrete nature
# of the data, i.e. each line corresponds to count of 0, 1, 2, 3, 4, etc
plot(offspring.output)

# *** CJS *** Added the x=y line to the plot of actual vs fitted
# Plot again looks funny because of the discrete nature of the data
# but generally, there seems to be random scatter about the line x=y
plot(offspring.output,NoFledged~fitted(.),abline=c(0,1))


# plot residuals vs treatment
# *** CJS *** 
# Looks like a shift to the left a bit, but this is an artefact of
# the poisson distribution with a lower bound of 0 etc
plot(offspring.output, Treatment ~ resid(.), abline=0 )

# *** CJS *** QQplot for regular residuals
# Again looks funny because of the discrete nature of the poisson distribution
qqnorm(resid(offspring.output), main="Q-Q plot for residuals")

# *** CJS *** QQplot for block effect.
# There are only a few blocks, but the plot looks ok
qqnorm(ranef(offspring.output)$Block$"(Intercept)", 
       main="Q-Q plot for the random effect of block" )




######################################################################################

# Next component looks at production of offspring by treatment fter adjusting for TotalCover


offspring.output.TC <- glmer(NoFledged ~ Treatment + TotalCover + InitDate1 + (1 | Block),
                        data=nest.cover.data, family=poisson)
summary(offspring.output.TC)

# *** CJS *** Unfortunately there is no equivalent of the type3 option
# in Proc Glimmix to get the ominbus test for treatment in R!
# Notice that the anova() function does not compute any p-value etc (groan)
# Read http://glmm.wikidot.com/faq
anova(offspring.output.TC, test="Chisq")
# But we can do a likelihood ratio test by dropping 1 term at a time
drop1(offspring.output.TC, test="Chisq")


## *** CJS ***Do the multiple comparison
## Notice the cld option in lsmeans which does the compact letter display
library(lsmeans)
lsmeans::lsmeans(offspring.output, cld~ Treatment)


# *** CJS *** Look for overdispersion
# Read http://stats.stackexchange.com/questions/57395/how-to-test-for-overdispersion-in-poisson-glmm-with-lmer-in-r

overdisp_fun(offspring.output.TC)
## This gives an overdispersionof 1.27 which isn't bad. 
## I wouldn't worry that the p-value is very small.




# *** CJS ***
# Look at the residual plots.
# The residual plot looks funny because of the discrete nature
# of the data, i.e. each line corresponds to count of 0, 1, 2, 3, 4, etc
plot(offspring.output.TC)

# *** CJS *** Added the x=y line to the plot of actual vs fitted
# Plot again looks funny because of the discrete nature of the data
# but generally, there seems to be random scatter about the line x=y
plot(offspring.output.TC,NoFledged~fitted(.),abline=c(0,1))


# plot residuals vs treatment
# *** CJS *** 
# Looks like a shift to the left a bit, but this is an artefact of
# the poisson distribution with a lower bound of 0 etc
plot(offspring.output.TC, Treatment ~ resid(.), abline=0 )

# *** CJS *** QQplot for regular residuals
# Again looks funny because of the discrete nature of the poisson distribution
qqnorm(resid(offspring.output.TC), main="Q-Q plot for residuals")

# *** CJS *** QQplot for block effect.
# There are only a few blocks, but the plot looks ok
qqnorm(ranef(offspring.output.TC)$Block$"(Intercept)", 
       main="Q-Q plot for the random effect of block" )



# Now look for effect of Treatment after adjusting for total cover on survival
result.sparrow.TC <- glmer(Success ~ Treatment + TotalCover + InitDate1 + (1 | Block),
                        data=nest.cover.data,
                        family=binomial(logexp(days=nest.cover.data$TotExpDays)))
# As before, glmer() doesn't report p-values
anova(result.sparrow.TC, test="Chisq")
# But we can do a likelihood ratio test by dropping 1 term at a time
# No evidence of a total cover impact
drop1(result.sparrow.TC, test="Chisq")


# becaise TotalCover is a continous covariate, the lsmeans are evaluated at the averate total cover.
# You can evaluate the lsmeans at different values of total cover using the at= parameter as shown below
result.sparrow.TC.lsmeans <- lsmeans::lsmeans(result.sparrow.TC, cld~Treatment)
marginal.daily.survival.TC <- result.sparrow.TC.lsmeans[[1]]
marginal.daily.survival.TC

result.sparrow.TC100.lsmeans <- lsmeans::lsmeans(result.sparrow.TC, cld~Treatment, at=list(TotalCover=100))
result.sparrow.TC100.lsmeans
result.sparrow.TC400.lsmeans <- lsmeans::lsmeans(result.sparrow.TC, cld~Treatment, at=list(TotalCover=400))
result.sparrow.TC400.lsmeans


marginal.daily.survival.TC$dailysur     <- 1/(1+exp(-marginal.daily.survival.TC$lsmean))
marginal.daily.survival.TC$dailysur.lcl <- 1/(1+exp(-marginal.daily.survival.TC$asymp.LCL))
marginal.daily.survival.TC$dailysur.ucl <- 1/(1+exp(-marginal.daily.survival.TC$asymp.UCL))
marginal.daily.survival.TC$dailysur.se  <- marginal.daily.survival.TC$SE*
  marginal.daily.survival.TC$dailysur *(1-marginal.daily.survival.TC$dailysur)
marginal.daily.survival.TC



odds.ratio.TC <- result.sparrow.TC.lsmeans[[2]]
odds.ratio.TC$or     <- exp(odds.ratio.TC$estimate)
odds.ratio.TC$or.lcl <- exp(odds.ratio.TC$estimate - 1.96*odds.ratio.TC$SE)
odds.ratio.TC$or.ucl <- exp(odds.ratio.TC$estimate + 1.96*odds.ratio.TC$SE)
odds.ratio.TC$or.se  <- odds.ratio.TC$SE*odds.ratio.TC$or
odds.ratio.TC





