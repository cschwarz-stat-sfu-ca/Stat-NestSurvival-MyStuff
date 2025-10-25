### Logistic - Exposure - PIPL ###

###  Check and load packages  ###

ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) 
    install.packages(new.pkg, dependencies = TRUE, lib=.libPaths()[1], repos="http://cran.cnr.berkeley.edu/")
  sapply(pkg, require, character.only = TRUE)
}

###  load or install these packages: ###
packages <- c("ROCR","lattice","car","ggplot2","lme4","arm","lmtest","MuMIn","AICcmodavg","MASS","emmeans")

### run function to install packages ###
ipak(packages)





### Set working directory, load data, and assign variable type ###

setwd("H:/PIPL Analysis")
pipl<-read.csv("PIPL_NestSurvival_Exposure_No_Fence_May_30_2019_Test.csv")
names(pipl)
attach(pipl)

colsFAC = c(1,2,7,8,9,10,11,12,13,14,16,17)
colsNUM = c(3,6,15,19,20,21)

pipl[colsNUM] <- lapply(pipl[colsNUM], as.numeric)
pipl[colsFAC] <- lapply(pipl[colsFAC], as.factor)


summary(pipl)

### Create logistic exposure custom link function. Courtesy of Ben Bolker. ###

logexp <- function(exposure = 1) { 
linkfun <- function(mu) qlogis(mu^(1/exposure)) 
linkinv <- function(eta) plogis(eta)^exposure 
logit_mu_eta <- function(eta) { 
ifelse(abs(eta)>30,.Machine$double.eps, 
exp(eta)/(1+exp(eta))^2) 
} 

mu.eta <- function(eta) { 
exposure * plogis(eta)^(exposure-1) * 
logit_mu_eta(eta) 
} 

valideta <- function(eta) TRUE 
link <- paste("logexp(", deparse(substitute(exposure)), ")", 
sep="") 
structure(list(linkfun = linkfun, linkinv = linkinv, 
mu.eta = mu.eta, valideta = valideta, 
name = link), 
class = "link-glm")
} 


###  Determine which models(s) are the best using logistic exposure ###


m1 <- glm(Fate.R~ Treatment.Type + Year + Predator + Cattle + Human + D.Exp_Mod, na.action = "na.fail", family=binomial(link=logexp(pipl$D_Exp)), data=pipl)

summary(m1)

m2 <- dredge(m1)
m2


#### 41 error messages when running the drsge function (see below) , so changed D.Exp_Mod to D.Exp_Mod2  ###
###  1: step size truncated due to divergence  ###
###  4: inner loop 1; cannot correct step size (model 34 skipped) ###
###  35: glm.fit: algorithm did not converge  ###
###  37: glm.fit: fitted probabilities numerically 0 or 1 occurred  ###



m1 <- glm(Fate.R~ Treatment.Type + Year + Predator + Cattle + Human + D.Exp_Mod2, na.action = "na.fail", family=binomial(link=logexp(pipl$D_Exp)), data=pipl)

summary(m1)

m2 <- dredge(m1)
m2


###  Save AIC table ###

write.csv(m2, "PIPL_Nest_Exposure_AIC_Table_June_2019.csv")



TopModel <- glm(Fate.R~ Treatment.Type + Predator + Year + D.Exp_Mod2, na.action = "na.fail", family=binomial(link=logexp(pipl$D_Exp)), data=pipl) 
summary(TopModel)


### below only needed if more than 1 model is AIC < 2.0 ###
###  use model averaging  ### 

top.models<-get.models(m2, subset=delta<2)
FINAL<-model.avg(top.models)
summary(FINAL)



###  Multiple Comparisons - Daily Survival Scale - Exclosure Type ### 

fit.all.le.rg <- update(ref_grid(TopModel, at=list(exposure=1)), tran = logexp())

fit.all.le.emmo.Trt <- emmeans::emmeans(fit.all.le.rg, ~Treatment.Type)
fit.all.le.Trt.cld <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS)
fit.all.le.Trt.cld
fit.all.le.Trt.cld.dsr <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS, type="response") # on DSR scale
fit.all.le.Trt.cld.dsr

# pairwise effects on logit scale ###
summary(pairs(fit.all.le.emmo.Trt),infer=TRUE)

# pairwise effects on the DSR scale ###
fit.all.le.emmo2 <- regrid(emmeans(TopModel, ~Treatment.Type), transform="log")
summary(pairs(fit.all.le.emmo2, type="response"), infer=TRUE)


###  Multiple Comparisons - Daily Survival Scale - Year ### 

fit.all.le.rg <- update(ref_grid(TopModel, at=list(exposure=1)), tran = logexp())

fit.all.le.emmo.Trt <- emmeans::emmeans(fit.all.le.rg, ~Year)
fit.all.le.Trt.cld <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS)
fit.all.le.Trt.cld
fit.all.le.Trt.cld.dsr <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS, type="response") # on DSR scale
fit.all.le.Trt.cld.dsr

### pairwise effects on logit scale ###
summary(pairs(fit.all.le.emmo.Trt),infer=TRUE)

### pairwise effects on the DSR scale ###
fit.all.le.emmo2 <- regrid(emmeans(TopModel, ~Year), transform="log")
summary(pairs(fit.all.le.emmo2, type="response"), infer=TRUE)



###  Multiple Comparisons - Daily Survival Scale - Predator ### 

fit.all.le.rg <- update(ref_grid(TopModel, at=list(exposure=1)), tran = logexp())

fit.all.le.emmo.Trt <- emmeans::emmeans(fit.all.le.rg, ~Predator)
fit.all.le.Trt.cld <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS)
fit.all.le.Trt.cld
fit.all.le.Trt.cld.dsr <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS, type="response") # on DSR scale
fit.all.le.Trt.cld.dsr

### pairwise effects on logit scale ###
summary(pairs(fit.all.le.emmo.Trt),infer=TRUE)

### pairwise effects on the DSR scale ###
fit.all.le.emmo2 <- regrid(emmeans(TopModel, ~Predator), transform="log")
summary(pairs(fit.all.le.emmo2, type="response"), infer=TRUE)




## Great graphs to see data and determine model fit ###

###  Make new object for the best model  ###

output<-glm(Fate.R~ Treatment.Type + Predator + Year + D.Exp_Mod2, na.action = "na.fail", family=binomial(link=logexp(pipl$D_Exp)), data=pipl)
summary(output)

head(df)
BestMdl <-output

#Fitted values object
pipl$BMfitted <- fitted(BestMdl)
hist(pipl$BMfitted)

###  Hosmer and Lemeshow diagnostic figures  ###


pipl$Success <- ifelse(pipl$Fate.R == 1, "Success", "Fail")

histogram( ~ pipl$BMfitted | pipl$Success, xlab = "Pr(PIPL Nest Success)",
           main = "Distribution of the Estimated Probabilities
           for Each Response Outcome",
           layout=c(1,2),
           breaks = 25)



### Figure Two: ROC Curve ###
###  Make ROCR prediction and performance classes ###

predClass <- prediction(pipl$BMfitted, pipl$Fate.R)
#predClass <- prediction(BMfitted, pipl$Success)#, pipl$Fate.R)
str(predClass)



###  Make ROCR performance class from the prediction class ###

prefClass <- performance(predClass, "tpr","fpr") # change 2nd and/or 3rd arguments for other metrics
### prefClass  ##
###  Calculate the Area Under Curve  ###


BMauc <- performance(predClass, measure="auc") 
str(BMauc)
auc <- as.numeric(BMauc@y.values)
auc

###  Max the sum of sensitivity and specificity ###


fpr <- prefClass@x.values[[1]]
tpr <- prefClass@y.values[[1]]
sum <- tpr + (1-fpr)
index <- which.max(sum)
cutoff <- prefClass@alpha.values[[1]][[index]]
cutoff


### Plot ROC Curve with cut point and AUC  ###


plot(prefClass, colorize = T, lwd = 5, print.cutoffs.at=seq(0,1,by=0.1),
     text.adj=c(1.2,1.2),
     main = "ROC Curve")
text(0.6, 0.6, "AUC = 0.91")
abline(v=cutoff, col = "red", lwd = 3)



###  Old script not used in analysis ###

##odds ratio###

output4<-glm(Fate.R~ Treatment.Type + Predator + Human, na.action = "na.fail", family=binomial(link=logexp(pipl$int)), data=pipl)
summary(output4)

##odds ratio###

(exp(output4$coef))
##95% CI on the odds ratio###
exp(confint(output4))

# write output to file
all.out=round(cbind((exp(output4$coef)),exp(confint(output4))),3)
write.csv(all.out, "PIPL_Nest_Odds_Ratio.csv")


###  Multiple Comparisons - Logit Scale ###

glm.fit<-glm(Fate.R~ Treatment.Type, data=pipl, na.action = "na.fail", family=binomial(link=logexp(pipl$int)))
glm.fit.emmo<-emmeans::emmeans(glm.fit,~Treatment.Type)
summary(glm.fit.emmo,type="link")
summary(glm.fit.emmo,type="response")
CLD(glm.fit.emmo)
CLD(glm.fit.emmo,type="response")


glm.fit<-glm(Fate.R~ Predator, data=pipl, na.action = "na.fail", family=binomial(link=logexp(pipl$int)))
glm.fit.emmo<-emmeans::emmeans(glm.fit,~Predator)
summary(glm.fit.emmo,type="link")
summary(glm.fit.emmo,type="response")
CLD(glm.fit.emmo)
CLD(glm.fit.emmo,type="response")

glm.fit<-glm(Fate.R~ Human, data=pipl, na.action = "na.fail", family=binomial(link=logexp(pipl$int)))
glm.fit.emmo<-emmeans::emmeans(glm.fit,~Human)
summary(glm.fit.emmo,type="link")
summary(glm.fit.emmo,type="response")
CLD(glm.fit.emmo)
CLD(glm.fit.emmo,type="response")





