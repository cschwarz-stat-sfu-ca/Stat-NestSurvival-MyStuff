# Testing the cox ph model and comparing to SAS

library(GGally)
library(car)
library(emmeans)
library(survival)
library(survminer)  # for ggplot of survival curves etc


test <- read.csv("testing.csv", header=TRUE, strip.white=TRUE, as.is=TRUE)
head(test)

test$Year <- factor(test$Year, levels=c(2014,2013))
test$Block <- factor(test$Block, levels=rev(sort(unique(test$Block))))
test$Treatment <- factor(test$Treatment, levels=rev(sort(unique(test$Treatment))))

# set up the survival
test$Surv <- Surv(time=test$Start, time2=test$Stop, event=1-test$IntervalStatus, type="counting")
head(test)


fit <- coxph( Surv~ Year + Treatment + Block + DOYDeploy  ,    data=test, ties="breslow")
summary(fit)


# marginal tests
car::Anova(fit, type=3)
car::Anova(fit, type=3, test.statistic="Wald")


fit.emmo <- emmeans::emmeans(fit, ~Treatment)
emmeans::CLD(fit.emmo)


# baseline hazard rate
pred.data <- expand.grid(Year=as.factor(c(2013,2014)), Treatment=c("1Control","3Moderate"), Block=unique(test$Block), DOYDeploy=150)
pred.survival <-  survfit(fit, newdata=pred.data, se.fit=TRUE)
plot(pred.survival)

temp <- ggsurvplot(pred.survival, data=test)
class(temp)
temp

# test for proportionality 
ggcoxzph(cox.zph(fit))


# expand to individual daily level
head(test,n=20)
test.exp <- plyr::adply(test,1, function(x){
  if(x$IntervalStatus == 1){  # Survived entire interal 
      #browser()
      x <- x[ rep(1,(x$Stop-x$Start)),]  # expand for each day
      x$Start <- min(x$Start) - 1 + 1:nrow(x)
      x$Stop   <- x$Start + 1
  }
  x
}) 
head(test.exp,n=20)

test.exp[test.exp$Nest=="EAE-13-030",]
test.exp$Surv <- Surv(time=test.exp$Start, time2=test.exp$Stop, event=1-test.exp$IntervalStatus, type="counting")
head(test.exp)


fit2 <- coxph( Surv~ Year + Treatment + Block + DOYDeploy  ,    data=test.exp, ties="breslow")
summary(fit2)

summary(fit)

head(test)
tail(test)
test.simple <- data.frame(Nest=1,
                          FirstFound = 157,
                          LastChecked=  173,
                          LastPresent=  173,
                          Fate       = 0)
test.simple
expand.nest.data.ph(test.simple)

test.new <- test
head(test.new)
test.new$FirstFound <- test.new$Start
test.new$LastChecked<- test.new$Stop
test.new$LastPresent<- test.new$Stop
test.new$LastPresent[ test.new$IntervalStatus==0] <- test.new$Start[ test.new$IntervalStatus==0]
test.new$Fate       <- 1- test.new$IntervalStatus
head(test.new,n=20)
tail(test.new)

test.new.exp <- expand.nest.data.ph(test.new)
test.new.exp


fit <- coxph( Surv~ Year + Treatment + Block + DOYDeploy  ,    data=test, ties="breslow")
summary(fit)

fit2 <- coxph( Surv~ Year + Treatment + Block + DOYDeploy  ,    data=test.exp, ties="breslow")
summary(fit2)

fit.new <- coxph( Surv~ Year + Treatment + Block + DOYDeploy  ,    data=test.new, ties="breslow")
summary(fit.new)

#--------------------

test2 <- read.csv("test2.csv", header=TRUE, strip.white=TRUE, as.is=TRUE)
head(test2)

test2$Year <- factor(test2$Year, levels=c(2014,2013))
test2$Block <- factor(test2$Block, levels=rev(sort(unique(test2$Block))))
test2$Treatment <- factor(test2$Treatment, levels=rev(sort(unique(test2$Treatment))))

# set up the survival
test2$Surv <- Surv(time=test2$Start, time2=test2$Stop, event=1-test2$IntervalStatus, type="counting")
head(test2)


fit2 <- coxph( Surv~ Year + Treatment + Block + DOYDeploy +SumVegCover ,    data=test2, ties="breslow")
summary(fit2)

