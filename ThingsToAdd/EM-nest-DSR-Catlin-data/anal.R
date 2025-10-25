# Anaysis of nest success caging experiment

#
# From: Daniel Catlin [mailto:dcatlin@vt.edu]
# Sent: Tuesday, February 12, 2019 10:55 AM
# To: Huber, Coral J CIV USARMY CENWO (US) <Coral.J.Huber@usace.army.mil>
# Subject: Re: [Non-DoD Source] plover data

# Hey Coral - I had to rebuild this from the ground up, so it's about as close
# to that dataset as I can get. Over the years, our database has been updated
# as errors in code, typos,  etc. have been found. It should be reasonably
# close though, and it is the data that Kelsi used for her thesis (I cut out
# years after the publication you referenced).

library(car)
library(emmeans)
library(ggplot2)
library(lme4)
library(MASS)
library(plyr)




ns <- read.csv("NS_data05_07.csv", header=TRUE, as.is=TRUE, strip.white=TRUE)
head(ns)

ns[ ns$av_date==0,]
ns[ ns$av_age ==0,]

ggplot(data=ns, aes(x=av_age, y=av_date))+
  ggtitle("Date vs age")+
  geom_point()+
  facet_wrap(~year)


# Need to fix up the av_date field. Some are zero (in first record which is wrong)
ns <- plyr::ddply(ns, c("nest"), function (x){
    #if(nrow(x[x$av_date !=0,])==0)browser()
    if(nrow(x[x$av_date !=0,])>0){
      fit <- lm(av_date ~ av_age, data=x[x$av_date !=0,]) 
      #browser()
      x$av_date <- predict(fit, x)
    }
    x
})
temp <- ns[ ns$av_date==0,]
temp

# Need to fix up the av_date field for nests with only 1 visit.
# We will use the average for that year. 
ns <- plyr::ddply(ns, c("year"), function (x){
    fit <- lm(av_date ~ av_age, data=x[x$av_date !=0,])
    pred <- predict(fit, x)
    x$av_date[ x$av_date==0] <- pred[x$av_date==0]
    x
})
ns[ ns$nest %in% temp$nest,]

ns[ ns$av_date==0,]




# any missing data?
sum(!complete.cases(ns))
ns[ !complete.cases(ns),]
ns[ ns$nest==329,]

# we will exclude this record
dim(ns)
ns<- ns[ complete.cases(ns),]
dim(ns)

#### Figure out sandbar treatments

# There are natural, engineered, and managed sandbars
# On each sandbar some nests were enclosed or not.
xtabs(~interaction(sandbar,C1,mod,art,drop=TRUE)+year, data=ns, exclude=NULL, na.action=na.pass)
xtabs(~sandbar+interaction(year,art), data=ns)
# "art" operates at the sandbar level and is constant over time
# There are 3 sandbar complexes created in 2004 = ENGINEERED (artificial) sandbars
# Sandbars 754, 761, 770 are 3 replicates of Engineered, measured in 3 years

xtabs(~interaction(sandbar,C1,mod,art,drop=TRUE)+year, data=ns)
xtabs(~sandbar+interaction(year,mod), data=ns)
# "mod" operates at the sandbar level (constant within a year)
# But some sandbars were NOT modified in 2005 and became modified in 2006 and 2007.
# 3 sandbard modified in 2006; 3 other sandbars modified in 2007. Once modified throug vegetation control, sandbar
# stayed modified

# so sandbars are
#     Engineered  - 3
#     Modified    - 3 in 2005 and 3 more in 2006 (those in 2006 were not modified) in 2005
#     Control     - 8
xtabs(~sandbar+interaction(art,mod,year,drop=TRUE), data=ns)


ns$Trt <- "C"
ns$Trt[ ns$art==1] <- "E"
ns$Trt[ ns$mod==1] <- "V"

# are there any nest in more than one treatment
temp <- plyr::ddply(ns, "nest", plyr::summarize, 
                    n.trt=length(unique(Trt)),
                    n.year=length(unique(year)),
                    n.C1  =length(unique(C1)))
temp[ temp$n.trt >1,]
temp[ temp$n.year>1,]
temp[ temp$n.C1  >1,]

# is the density value on the sandbar constant over time in a year
temp <- plyr::ddply(ns, c("sandbar","year"), plyr::summarize, 
                    n.density=length(unique(density)))
temp[ temp$n.density >1,]


########
#  Figure out if nest is caged or not
# Next exclosure seems to be added mid-way through many nests and not just at the start?
p.C1 <- plyr::ddply(ns, "nest", plyr::summarize,
                    p.C1 = mean(C1),
                    start.time=max(0,min(av_age[C1==1]),na.rm=TRUE))
ggplot(data=p.C1, aes(x=p.C1))+
  ggtitle("Proportion of vists covered with C1=1")+
  geom_histogram()
ggplot(data=p.C1, aes(x=start.time))+
  ggtitle("Start age when covered with C1=1")+
  geom_histogram()


########################################################################################
########################################################################################
########################################################################################
# Illustration of analysis of data
nest.records <- ns
nest.records <- plyr::rename(nest.records, c("sandbar"="Sandbar",
                                             'year'   ='Year',
                                             'nest'   ='Nest',
                                             'av_age'='Date',
                                             'density'='Density'))
nest.records$Fail <- 1-nest.records$succ  # define a failure

head(nest.records)
nest.records <- nest.records[order(nest.records$Nest, nest.records$Date),]

write.csv(nest.records[,c("Year","Sandbar","Trt","Density","Nest","Date","Fail")],
          file.path("Results","nest.data.csv"), row.names=FALSE)

logit <- function(p){log(p/(1-p))}
expit <- function(theta){1/(1+exp(-theta))}



# compute the exposure for each nest record (time between visits). First visit is time since laying of nest. 
nest.records <- plyr::ddply(nest.records, c("Density","Trt","Sandbar","Year","Nest"), function(x){
   x$Exposure <- x$Date - c(0, x$Date[-length(x$Date)])
   x
})

head(nest.records)


# Get some summary statistics at the SANDBAR level
# Look at total number of sandbars measured over time
sandbar <- plyr::ddply(nest.records, c("Sandbar","Trt","Year"), plyr::summarize,
                      n.nests      = length(unique(Nest)),
                      n.fail       = sum(Fail),
                      exposure.days= sum(Exposure))
head(sandbar)





temp <- xtabs(n.nests~Sandbar+Year, data=sandbar, exclude=NULL, na.action=na.pass)
temp
write.csv(temp, file.path("Results","nests-in-sandbar-by-year.csv"), row.names=TRUE)

sandbar$nest.fail.expose <- paste( "(",sandbar$Trt, ") ",formatC(sandbar$n.nests, digits=0, width=2, format="f"), "  ",
                                   formatC(sandbar$n.fail,  digits=0, width=2, format='f'), "  ",
                                   formatC(sandbar$exposure.days, digits=0, width=4, format="f"),sep="")
head(sandbar)
temp<- reshape2::dcast(sandbar, Sandbar ~ Year, value.var="nest.fail.expose")
temp[ is.na(temp)] <- " "
temp
write.csv(temp, file.path("Results","nests-in-sandbar-by-year2.csv"), row.names=FALSE, na=" ")

# Get an approximation to the daily survival rate.
# Failure / day   = # fails / # days exposed
# DSR = 1 - failure/day

sandbar$eDSR <- 1 -sandbar$n.fail / sandbar$exposure.days
sandbar$elogitDSR <- log( (1 -(sandbar$n.fail+.5) / (sandbar$exposure.days+1))/((sandbar$n.fail+.5) / (sandbar$exposure.days+1)))
head(sandbar)

temp <- reshape2::dcast(sandbar, Sandbar~Year, value.var="Trt")
temp[ is.na(temp)] <- " "
temp
write.csv(temp, file.path("Results","trt-by-sandbar-year.csv"), row.names=FALSE)

# Initial plot
mean.dsr <- plyr::ddply(sandbar,c("Year","Trt"), plyr::summarize,
                          mean.elogitDSR=mean(elogitDSR,na.rm=TRUE),
                          mean.DSR=expit(mean.elogitDSR),
                          sd  =sd  (elogitDSR,na.rm=TRUE),
                          n   =sum(!is.na(elogitDSR)),
                          se  =sd/sqrt(n),
                          lcl = mean.elogitDSR - 2*se,
                          ucl = mean.elogitDSR + 2*se)
head(mean.dsr)

init.plot <- ggplot(data=mean.dsr, aes(x=Year, y=mean.elogitDSR, color=Trt, linetype=Trt))+
  ggtitle("Preliminary plot of mean empirical logit DSR by Trt and year")+
  geom_point(position=position_dodge(w=.1))+
  geom_line (position=position_dodge(w=.1))+
  geom_errorbar(aes(ymin=lcl, ymax=ucl), position=position_dodge(w=.1), width=.1)+
  ylab("Mean empirical logit DSR (approximate 95% ci)")+
  scale_x_continuous(breaks=2000:2010)+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))+
  theme(legend.position=c(.1,0), legend.justification=c(0,0))
init.plot

ggsave(init.plot,
       file=file.path("Results","elogit-init-plot.png"), h=5, w=6, units="in", dpi=300)


######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
# Approximate analysis on empirical logit(DSR) by year
sandbar$eDSR.logit <- log( (1 -(sandbar$n.fail+.5) / (sandbar$exposure.days+1)  )/ ((sandbar$n.fail+.5) / (sandbar$exposure.days+1)))
sandbar

# analysis for each year
res1 <- plyr::dlply(sandbar, c("Year"), function(x){
  x$TrtF <- factor(x$Trt)
  fit <- lm(eDSR.logit ~ TrtF, data=x,
            contrasts=list(TrtF=contr.sum))
  list(Year=x$Year[1], 
       fit=fit,
       fit.anova = car::Anova(fit, type=3)) 
})

# make a table of p-values
res1.pvalues <- plyr::ldply(res1, function(x){
  p.value <- x$fit.anova["TrtF","Pr(>F)"] 
  data.frame(p.value=p.value)
})
res1.pvalues

temp <- res1.pvalues
temp$p.value <- format.pval(temp$p.value,3, eps=.001)
temp
write.csv(temp,
          file=file.path("Results","elogit-year-testing.csv"), row.names=FALSE)


# make the cld tables
temp <- plyr::ldply(res1, function(x){
  cat("\n\n *** CLD for Year ", x$Year, "\n")
  fit.emmo <- emmeans::emmeans(x$fit, ~TrtF)
  print(CLD(fit.emmo))
  print(summary(pairs(fit.emmo), infer=TRUE))
  CLD(fit.emmo, Letters=LETTERS)
})
temp

temp$text <- temp$.group

year.cld.plot <- ggplot(data=temp, aes(x=TrtF, y=emmean))+
  ggtitle("Estimated mean empirical logit(DSR) for each year")+
  geom_point()+
  geom_line(aes(group=1))+
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), width=.05)+
  facet_wrap(~Year, ncol=2)+
  ylab("Estimated logit(DSR) (95% ci)")+
  geom_text(aes(y=-.1 + min(temp$lower.CL)),
            label=temp$text, angle=-90,vjust=0)+
  xlab("Trt \n Letters at bottom of graph are results of Tukey multiple comparisons")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))
year.cld.plot
ggsave(year.cld.plot, 
       file=file.path("Results","elogit-year-cld.png"), h=6, w=6, units="in", dpi=300)


# We will find the value of sigma from each year and then use the average in a power analysis
res1.sigma <- plyr::ldply(res1, function(x){
   # extract the residual variation = sandbar-to-sandbar on logit-scale
   sigma <- summary(x$fit)$sigma
   data.frame(sigma=sigma)
})
res1.sigma


avg.sigma <- mean(res1.sigma$sigma)

temp <- rbind(res1.sigma, data.frame(Year=9999, sigma=avg.sigma))
temp[,2] <- round( temp[,2],2)
temp
write.csv(temp, 
          file=file.path("Results","elogit-year-sigma.csv"), row.names=FALSE)




###############################
# Two factor anova (year and Trt) on empirical logit (DSR)
# Both Year and Trt will be declared as factors
# There must be every combination of year and Trt present
# Notice that some sandbars changed TRT from control to vegetated so this
# must be accounted for

sandbar$TrtF  <- factor(sandbar$Trt)
sandbar$YearF  <- factor(sandbar$Year)


# be sure that each sandbar has a unique label
fit <- lmerTest::lmer( eDSR.logit ~ TrtF + YearF + TrtF:YearF + (1|Sandbar), data=sandbar )
anova(fit)

temp <- as.data.frame(anova(fit))
temp[,"Pr(>F)"] <- format.pval(temp[,"Pr(>F)"],3, eps=.001)

write.csv(temp[,"Pr(>F)",drop=FALSE],
          file=file.path("Results","elogit-allyear-anova.csv"))



# Multiple comparisons of Trts
fit.emmo.Trt <- emmeans::emmeans(fit, ~TrtF)
allyears.cld <- CLD(fit.emmo.Trt, Letters=LETTERS)
allyears.cld
pairs(fit.emmo.Trt)

allyears.cld.plot <- ggplot(data=allyears.cld, aes(x=TrtF, y=emmean))+
  ggtitle("Estimated mean logit(DSR) averaged over years from mixed-effects model")+
  geom_point()+
  geom_line(aes(group=1))+
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), width=.05)+
  ylab("Mean logit DSR (95% ci)")+
  geom_text(aes(y=-.1 + min(allyears.cld$lower.CL)),
            label=allyears.cld$.group, angle=-90,vjust=0)+
  xlab("Trt \n Letters at bottom of graph are results of Tukey multiple comparisons")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))
allyears.cld.plot
ggsave(allyears.cld.plot, 
       file=file.path("Results","elogit-allyears-cld.png"), h=6, w=6, units="in", dpi=300)


# Not really interested in year effects, but here are estimated effects
fit.emmo.year <- emmeans::emmeans(fit, ~YearF)
CLD(fit.emmo.year)
pairs(fit.emmo.year)

# interaction effects to get marginal means plot
fit.emmo.year.Trt <- emmeans::emmeans(fit, ~TrtF:YearF)

fit.year.Trt.CLD <- CLD(fit.emmo.year.Trt)
allyears.plot <- ggplot(data=fit.year.Trt.CLD, aes(x=YearF, y=emmean, color=TrtF, linetype=TrtF))+
  ggtitle("Estimated mean logit DSR fit using mixed-effects model")+
  geom_point(position=position_dodge(w=.1))+
  geom_line (aes(group=TrtF),position=position_dodge(w=.1))+
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL),position=position_dodge(w=.1), width=.1)+
  ylab("Estimated mean logit DSR (95% confidence interval)")+
  xlab("Treatment")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))+
  theme(legend.position=c(1,0), legend.justification=c(1,0))+
  scale_color_discrete(name="Trt")+
  scale_linetype_discrete(name="Trt")
allyears.plot
ggsave(allyears.plot,
       file=file.path("Results","elogit-allyears-finalplot.png"), h=4, w=6, units="in", dpi=300)


# slices for each year if the interaction p-value was very small
CLD(fit.emmo.year.Trt, by="YearF")

# variance components needed for power analysis
var.comp <- as.data.frame(VarCorr(fit))
var.comp

write.csv(var.comp,
          file=file.path("Results","elogit-allyear-varcomp.csv"), row.names=FALSE)




######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
# random effect nest exposure model
# See https://rpubs.com/bbolker/logregexp for illustration of R code

# Notice that you must model SURVIVAL (0/1) and not failure, otherwise the link function does not work.
nest.records$Survival <- !nest.records$Fail

# Define a random effect for combined year x sandbar effect = experimental units for each year
nest.records$Sandbar.Year <- paste(nest.records$Sandbar, "--", nest.records$Year, sep="")


# define the modification for the logit() link to account for exposure
logexp <- function(exposure = 1)
{
  linkfun <- function(mu) qlogis(mu^(1/exposure))
  ## FIXME: is there some trick we can play here to allow
  ##   evaluation in the context of the 'data' argument?
  linkinv <- function(eta)  plogis(eta)^exposure
  logit_mu_eta <- function(eta) {
    ifelse(abs(eta)>30,.Machine$double.eps,
           exp(eta)/(1+exp(eta))^2)
    ## OR .Call(stats:::C_logit_mu_eta, eta, PACKAGE = "stats")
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


# analysis for each year using a logisitic exposure model
res.y.le <- plyr::dlply(nest.records, c("Year"), function(x){
  cat("\n\n Year ", x$Year[1], "\n")
  x$TrtF <- factor(x$Trt)
  x$SandbarF <- factor(x$Sandbar)
  fit <- glmer(Survival ~ TrtF + (1|SandbarF),
               family=binomial(link=logexp(exposure=x$Exposure)),
               data=x,
               start=list(theta=1,fixef=c(5,0,0)))  # you need to fiddle with the starting values for the fixed effects
  print(summary(fit))
  list(Year=x$Year[1], 
       fit=fit,
       fit.anova = car::Anova(fit, type=3)) 
})

# make a table of p-values
res.y.le.pvalues <- plyr::ldply(res.y.le, function(x){
  p.value <- x$fit.anova["TrtF","Pr(>Chisq)"] 
  data.frame(p.value=p.value)
})
res.y.le.pvalues

temp <- res.y.le.pvalues
temp$p.value <- round(temp$p.value,3)
temp
write.csv(temp,
          file=file.path("Results","logexp-year-testing.csv"), row.names=FALSE)


# make the cld tables
temp <- plyr::ldply(res.y.le, function(x){
  cat("\n\n *** CLD for Year ", x$Year, "\n")
  fit.emmo <- emmeans::emmeans(x$fit, ~TrtF)
  print(CLD(fit.emmo))
  print(summary(pairs(fit.emmo), infer=TRUE))
  CLD(fit.emmo, Letters=LETTERS)
})
temp

temp$text <- temp$.group

year.cld.plot <- ggplot(data=temp, aes(x=TrtF, y=emmean))+
  ggtitle("Estimated DSR from logisitic exposure model for each year")+
  geom_point()+
  geom_line(aes(group=1))+
  geom_errorbar(aes(ymin=asymp.LCL, ymax=asymp.UCL), width=.05)+
  facet_wrap(~Year, ncol=2)+
  ylab("Estimated logit DSR (95% ci)")+
  geom_text(aes(y=-.1 + min(temp$asymp.LCL)),
            label=temp$text, angle=-90,vjust=0)+
  xlab("Trt \n Letters at bottom of graph are results of Tukey multiple comparisons")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))
year.cld.plot
ggsave(year.cld.plot, 
       file=file.path("Results","logexp-year-cld.png"), h=6, w=6, units="in", dpi=300)

# We will find the value of sigma from each year and then use the average in a power analysis
res.y.le.sigma <- plyr::ldply(res.y.le, function(x){
   # extract the residual variation = sandbar-to-sandbar on logit-scale
   vc <- as.data.frame(VarCorr(x$fit))
   data.frame(sigma=vc$sdcor)
})
res.y.le.sigma


avg.y.le.sigma <- mean(res.y.le.sigma$sigma)

temp <- rbind(res.y.le.sigma, data.frame(Year=9999, sigma=avg.y.le.sigma))
temp[,2] <- round( temp[,2],2)
temp
write.csv(temp, 
          file=file.path("Results","logexp-year-sigma.csv"), row.names=FALSE)


###############################
# Two factor anova (year and Trt) using logistic exposure model
# Both Year and Trt will be declared as factors
# There must be every combination of year and Trt present
# Be sure that each sandbar-year combination has a unique label

nest.records$TrtF    <- factor(nest.records$Trt)
nest.records$YearF   <- factor(nest.records$Year)
nest.records$SandbarF<- factor(nest.records$Sandbar)

# be sure that each sandbar has a unique label
# be sure to model survival 
fit.all.le <- glmer(Survival ~ TrtF + YearF + TrtF:YearF + (1|SandbarF)+ (1|Sandbar.Year),
             family=binomial(link=logexp(exposure=nest.records$Exposure)),
             data=nest.records, #[ nest.records$Sandbar %in% c(774),],
             control=glmerControl(optCtrl=list(maxfun=20000)),
             start=list(theta=c(.4,.2),fixef=c(4,1,-1,  -1,0,  0.5, 0.5 ,-1,1)))  # you need to fiddle with the starting values for the fixed effects
summary(fit.all.le)
VarCorr(fit.all.le)
ranef(fit.all.le)

car::Anova(fit.all.le, type=3)

temp <- as.data.frame(car::Anova(fit.all.le, type=3))
temp[,"Pr(>Chisq)"] <- format.pval(temp[,"Pr(>Chisq)"],digits=3,eps=.001)
temp

write.csv(temp[,"Pr(>Chisq)",drop=FALSE],
          file=file.path("Results","logexp-allyear-anova.csv"))



# Multiple comparisons of Trts
# multiple comparisons. We need to update the transformation so we can get answers on the original scale as well
fit.all.le.rg <- update(ref_grid(fit.all.le, at=list(exposure=1)), tran = logexp())

fit.all.le.emmo.Trt <- emmeans::emmeans(fit.all.le.rg, ~TrtF)
fit.all.le.Trt.cld <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS)
fit.all.le.Trt.cld
fit.all.le.Trt.cld.dsr <- CLD(fit.all.le.emmo.Trt, Letters=LETTERS, type="response") # on DSR scale
fit.all.le.Trt.cld.dsr

# pairwise effects on logit scale
summary(pairs(fit.all.le.emmo.Trt),infer=TRUE)

# pairwise effects on the DSR scale 
fit.all.le.emmo2 <- regrid(emmeans(fit.all.le, ~TrtF), transform="log")
summary(pairs(fit.all.le.emmo2, type="response"), infer=TRUE)



allyears.cld.plot <- ggplot(data=fit.all.le.Trt.cld, aes(x=TrtF, y=emmean))+
  ggtitle("Estimated logit(DSR) averaged over years",subtitle='Mixed-effects exposure model')+
  geom_point()+
  geom_line(aes(group=1))+
  geom_errorbar(aes(ymin=asymp.LCL, ymax=asymp.UCL), width=.05)+
  ylab("Estimated logit(DSR) (95% ci)")+
  geom_text(aes(y=-.1 + min(allyears.cld$lower.CL)),
            label=allyears.cld$.group, angle=-90,vjust=0)+
  xlab("Trt \n Letters at bottom of graph are results of Tukey multiple comparisons")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))

allyears.cld.plot
ggsave(allyears.cld.plot, 
       file=file.path("Results","logexp-allyears-cld.png"), h=6, w=6, units="in", dpi=300)


# Not really interested in year effects, but here are estimated effects
fit.all.le.emmo.year <- emmeans::emmeans(fit.all.le, ~YearF)
CLD(fit.all.le.emmo.year)
pairs(fit.all.le.emmo.year)

# interaction effects to get marginal means plot
fit.all.le.emmo.year.Trt <- emmeans::emmeans(fit.all.le.rg, ~TrtF:YearF)

fit.all.le.emmo.year.Trt.cld <- CLD(fit.all.le.emmo.year.Trt)
allyears.le.plot <- ggplot(data=fit.all.le.emmo.year.Trt.cld, aes(x=YearF, y=emmean, color=TrtF, linetype=TrtF))+
  ggtitle("Estimated logit DSR from logistic exposure model",
          subtitle="Mixed-effects exposure model to all years of data")+
  geom_point(position=position_dodge(w=.1))+
  geom_line (aes(group=TrtF),position=position_dodge(w=.1))+
  geom_errorbar(aes(ymin=asymp.LCL, ymax=asymp.UCL),position=position_dodge(w=.1), width=.1)+
  ylab("Estimated logit(DSR) (95% confidence interval)")+
  xlab("Treatment")+
  scale_y_continuous(sec.axis=sec_axis(trans=~1/(1+exp(-.)), name="DSR"))+
  theme(legend.position=c(1,0), legend.justification=c(1,0))+
  scale_color_discrete(name="Trt")+
  scale_linetype_discrete(name="Trt")

allyears.le.plot
ggsave(allyears.le.plot,
       file=file.path("Results","logexp-allyears-finalplot.png"), h=4, w=6, units="in", dpi=300)


# slices for each year if the interaction p-value was very small
CLD(fit.all.le.emmo.year.Trt, by="YearF")

# variance components needed for power analysis
var.all.le.comp <- as.data.frame(VarCorr(fit.all.le))
var.all.le.comp

write.csv(var.all.le.comp,
          file=file.path("Results","logexp-allyear-varcomp.csv"), row.names=FALSE)










######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
######################################################################################################################################
# Power Analysis
# The limiting factor is typically the sandbar-sandbar and sandbar=year interaction effects and not the
# number of nests measured or the number of visits for each nest made.
# Consequently, the power analysis will only consider cases where a single measurement is used for each sandbar
# e.g. the empirical logit DSR.


#########
# Single year studies
# because we measure the DSR on the logit scale, a difference of .1 implies a 1,1x effect in the odds ratio, etc
#

# here the average value of sigma is used from the 3 separate individual year analyses

power <- ldply(seq(.25, 1,.05), function(diff, avg.sigma, alpha=.05, power=0.80){
     between.var=var(c(0, .5*diff, diff))
     res <- power.anova.test(groups=3, 
                             between.var=between.var,
                             within.var=avg.sigma^2,
                             sig.level=alpha,
                             power=power)
     data.frame(diff=diff,
                groups=res$groups,
                n.per.group=res$n,
                between.var=between.var,
                within.var =avg.sigma^2,
                alpha=alpha,
                power=power,
                note=res$note,
                method=res$method)
}, avg.sigma=avg.sigma)
head(power)

year.power <- ggplot(data=power, aes(x=diff, y=n.per.group))+
   ggtitle("Estimated sample size to detect log odds rato effect in a single year",
           subtitle=paste("Alpha "         ,power$alpha[1],
                          '; Target power ', power$power[1],
                          '; Avg sigma '  , round(sqrt(power$within.var),2),
                          '; Number of treatments ', power$groups[1], sep=""))+
   geom_point()+
   geom_line()+
   xlab("Log odds ratio effect size")+
   ylab("Number of sandbars per treatment group")
year.power
ggsave(year.power,
       file=file.path("Results","elogit-year-power.png"), h=4, w=6, units="in", dpi=300)


######
# Multi-year studies

# power analysis.assuming all sandbars are measured in all year
scenarios <- expand.grid( diff=seq(.25, 1, .05), n.years=c(1,2,3,5))

power <- adply(scenarios, 1, function(x, var.comp, alpha=.05, power=0.80){
      avg.sigma <- sqrt(var.comp[var.comp$grp=="Sandbar","vcov"]+var.comp[var.comp$grp=="Residual","vcov"]/x$n.years)
      #browser()
     between.var=var(c(0, .5*x$diff, x$diff))
     res <- power.anova.test(groups=3, 
                             between.var=between.var,
                             within.var=avg.sigma^2,
                             sig.level=alpha,
                             power=power)
     data.frame(diff=x$diff,
                n.years=x$n.years,
                groups=res$groups,
                n.per.group=res$n,
                between.var=between.var,
                within.var =avg.sigma^2,
                avg.sigma=avg.sigma,
                alpha=alpha,
                power=power,
                note=res$note,
                method=res$method)
}, var.comp=var.comp)
head(power)

allyears.power <- ggplot(data=power, aes(x=diff, y=n.per.group, color=as.factor(n.years), linetype=as.factor(n.years)))+
   ggtitle("Estimated sample size to detect log odds ratio treatment effect in a multi-year year",
           subtitle=paste("Alpha "         ,power$alpha[1],
                          '; Target power ', power$power[1],
                          '; Avg sigma '  , round(sqrt(power$within.var),2),
                          '; Number of treatments ', power$groups[1], sep=""))+
   geom_point()+
   geom_line()+
   xlab("Log odds for treatment effect")+
   ylab("Number of sandbars per treatment group")+
   scale_color_discrete(name="Years \n in \n study")+
   scale_linetype_discrete(name="Years \n in \n study")
allyears.power
ggsave(allyears.power,
       file=file.path("Results","allyears-power.png"), h=4, w=6, units="in", dpi=300)






