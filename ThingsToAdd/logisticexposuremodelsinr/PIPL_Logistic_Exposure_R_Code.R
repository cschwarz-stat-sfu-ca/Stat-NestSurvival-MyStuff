### Logistic - Exposure - PIPL ###

library(MASS) 


# Next, we need to source a custom link function. Courtesy of Ben Bolker. ###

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

### Set working directory and load data ###

#setwd("H:/PIPL Analysis")
pipl<-read.csv("PIPL_NestSurvival_Test_Exposure.csv")
names(pipl)
attach(pipl)

head(pipl)


Year<-factor(Year)
Treatment.Type<-factor(Treatment.Type)
Lake<-factor(Lake)
factor(11,10,12)
Fate.R<-factor(Fate.R)
is.factor(Treatment.Type)
is.factor(Year)
is.factor(Human)
is.factor(Cattle)
is.factor(Predator)
is.factor(Julian_Day)
is.factor(Fate.R)

###  Run models with logistic exposure ###

m1 <- glm(Fate.R~ Treatment.Type, family=binomial(link=logexp(pipl$int)), data=pipl) 

summary(m1)









