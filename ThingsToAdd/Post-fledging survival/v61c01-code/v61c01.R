# ------------------------------- R CODE From Manuscript -----------------------------------

# Make the toy data set referenced in the paper

id <- c(1, 2, 3, 4, 5, 6)
time <- c(1, 4, 7, 10, 12, 13)
death <- c(1, 0, 1, 1, 0, 1)
age <- c(20, 21, 19, 22, 20, 24)
female <- c(0, 1, 0, 1, 0, 1)
SURV <- data.frame(cbind(id, time, death, age, female))
SURV


# Convert SURV into the counting process style

cut.points <- unique(SURV$time[SURV$death == 1])


# We then call survSplit and save the result to SURV2

library("survival")
SURV2 <- survSplit(data = SURV, cut = cut.points, end = "time", start = "time0", 
  event = "death")


# To make the appearance match SAS, we sort SURV2 by subject then rename and
# reorder the columns

SURV2 <- SURV2[order(SURV2$id), ]
colnames(SURV2) <- c("id", "time1", "death", "age", "female", "time0")
SURV2 <- SURV2[, c("id", "age", "female", "time0", "time1", "death")]
SURV2

# Basic Cox proportional hazards model

library("survival")
model.1 <- coxph(Surv(time, death) ~ female + age, data = SURV)
covs <- data.frame(age = 21, female = 0)
summary(survfit(model.1, newdata = covs, type = "aalen"))


# Time-varying coefficient model

SURV2$lt_age <- SURV2$age * log(SURV2$time1)
model.2 <- coxph(Surv(time0, time1, death) ~ female + age + lt_age, data = SURV2)


# Survival estimation for time-varying coefficient model that fails

try(summary(survfit(model.2, newdata = covs, type = "aalen")))


# Prepare correct covariates data set for survival estimation with time-varying
# coefficient model

last <- SURV2$id[which.max(SURV2$time1)]
intervals <- SURV2[SURV2$id == last, c("time0", "time1", "death")]
covs <- data.frame(age = 21, female = 0, intervals)
covs$lt_age <- covs$age * log(covs$time1)


# Survival estimation for time-varying coefficient model

summary(survfit(model.2, newdata = covs, individual = TRUE))


# ----------------------------------- R Code from APPENDIX ---------------------------------

# -----------------------------------Figures for Simulation Study---------------------------

projdir <- getwd()

pkgs <- c("ggplot2", "reshape2", "grid", "proto", "plyr", "splines", "MASS", "RColorBrewer", 
  "digest", "colorspace", "gdata", "survival")

for (pkg in pkgs) library(pkg, character.only = TRUE)

# Read Datasets
simdat <- read.csv(paste(projdir, "/rdata.csv", sep = ""), header = FALSE)
colnames(simdat) <- c("time", paste("shat", c(0:(ncol(simdat) - 2)), sep = ""))

################################################################################
# geom: stepribbon
# description: Add a ribbon that can steps similar to the step geom. Useful for
#              adding confidence intervals about a survival function.
#
# aesthetics:
#   x          Required. The x-coordinates.
#   ymin       Required. The lower y-coordinates for ribbon.
#   ymax       Required. The upper y-coordinates for ribbon.
#
#   direction  ("hv") The steps can either move horizontally and then vertically
#                 ("hv") or vertically then horizontally ("vh").
#   colour     (NA) The color of the line outlining.
#   fill       (grey20) The color used to fill the ribbon.
#   linetype   (1) The line type used to draw the line outlining ribbon.
#   size       (0.5) Width of the line outlining ribbon.
#   alpha      (1) The transparency for the fill of ribbon.
#
# see also:
#   geom_ribbon, geom_step

GeomStepribbon <- proto(ggplot2:::Geom, {
  # Object Name
  objname <- "stepribbon"
  
  # Primary method for drawing object
  draw <- function(., data,scales, coordinates, direction="hv", ...){
    data.low <- within(data, {y <- ymin})
    data.low <- data.low[ , setdiff(names(data.low), c("ymin", "ymax"))]
    data.high <- within(data,{y <- ymax})
    data.high <- data.high[ , setdiff(names(data.high), c("ymin", "ymax"))]
    
    data.low <- stairstep(data.low, direction)
    colnames(data.low)[colnames(data.low) == "y"] <- "ymin"
    data.high <- stairstep(data.high,direction)
    colnames(data.high)[colnames(data.high) == "y"] <- "ymax"
    
    data <- merge(data.low, data.high, all = TRUE)
    
    GeomRibbon$draw(data, scales, coordinates, ...)
  }
  
  # Default values
  default_stat <- function(.) StatIdentity
  default_aes <- function(.){
    aes(colour = NA, fill = "grey20", size = 0.5, linetype = 1, alpha = 1)
  }
  
  required_aes <- c("x", "ymin", "ymax")
  
  # See also
  seealso <- list(geom_step = "Stair step plots", geom_ribbon = "Ribbons")
  
  # Guide geom
  guide_geom <- function(.) "ribbon"
})

# Build geom_stepribbon function
geom_stepribbon <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity", ...){
  GeomStepribbon$new(mapping = mapping, data = data, stat = stat, position = position, ...)
}


################################################################################
# Process Data
#     We compute the range of the survival estimates at each time, and we
#     compute the 95% CI for the mean survival estimate at each time.

# Simulation Data
ind <- paste("shat", seq(ncol(simdat) - 2), sep = "")

simdat$min.S <- apply(simdat[, ind], 1, min)
simdat$max.S <- apply(simdat[, ind], 1, max)
simdat$mean.S <- apply(simdat[, ind], 1, mean)
simdat$se.S <- apply(simdat[, ind], 1, function(u) sd(u)/sqrt(length(u)))

################################################################################
# Primary Plots

# plot: surv.ci
# description: Create a survival curve with CI of sometype
surv.ci <- ggplot(data = simdat, mapping = aes(x = time)) + # Create confidence band and survival plot
geom_stepribbon(fill = "grey50", alpha = 0.5) + geom_step(mapping = aes(y = shat0), 
  size = 1) + 
# Change appearance
labs(x = "Time from Baseline (Days)", y = "Survival Probability")

################################################################################
# Create Plots

# True survival with estimated range
surv.ci + aes(ymin = min.S, ymax = max.S)

# True survival with estimated 90% CI
surv.ci + aes(ymin = (mean.S - qnorm(0.95) * se.S), ymax = (mean.S + qnorm(0.95) * 
  se.S))



# -----------------------------------Figures for Rossi data analysis------------------------

projdir <- getwd()

pkgs <- c("ggplot2", "reshape2", "grid", "proto", "plyr", "splines", "MASS", "RColorBrewer", 
  "digest", "colorspace", "gdata", "survival")

for (pkg in pkgs) library(pkg, character.only = TRUE)

# Read Datasets
avg.surv <- read.csv(paste(projdir, "/avgsurv.csv", sep = ""), header = TRUE)



################################################################################
# Process Data
#   We combine the survival estimates for the FIN value so that it is easy to
#   overlay them on the plot.

avg.surv <- melt(avg.surv, measure.vars = c("avgphests", "avgtvests"))
avg.surv <- rename.vars(avg.surv, from = "value", to = "avg.shat", info = FALSE)



################################################################################
# Create Plots

# Comparison of Survival Curves for FIN
#   Compute the average survival curves for FIN=0 and 1 adjusting and not
#   adjusting for the time-varying effect of AGE.
ggplot(data = avg.surv, mapping = aes(x = week, y = avg.shat, colour = factor(fin), 
  linetype = variable)) + # Create the survival plot
geom_step(size = 0.5) + 
# Change the appearance
labs(x = "Time (weeks)", y = "Survival Probability", colour = "Financial Aid Received", 
  linetype = "Time-Varying Coefficient") + scale_colour_manual(values = c(`0` = "grey65", 
  `1` = "black"), breaks = c("0", "1"), labels = c("No", "Yes")) + scale_linetype_manual(values = c(avgphests = 2, 
  avgtvests = 1), breaks = c("avgphests", "avgtvests"), labels = c("No", "Yes"))


# ---------------------------------- Rossi data analysis in R ------------------------------

FILEPATH <- getwd()

rossi <- read.csv(paste(FILEPATH, "/rossi.csv", sep = ""), header = TRUE)[, 1:10]
rossi$id <- 1:dim(rossi)[1]
cut.points <- unique(rossi$week[rossi$arrest == 1])

rossi2 <- survSplit(data = rossi, cut = cut.points, end = "week", start = "week0", 
  event = "arrest")

vardefn <- function(data) {
  data$age_week <- data$age * data$week
  data$fin_mid <- data$fin * (20 < data$week & data$week < 30)
  return(data)
}
rossi2 <- vardefn(rossi2)

model <- coxph(Surv(week0, week, arrest) ~ age + fin + prio + age_week + fin_mid, 
  ties = "breslow", data = rossi2)

last <- rossi2$id[which.max(rossi2$week)]
intervals <- rossi2[rossi2$id == last, c("week0", "week", "arrest")]
covs <- data.frame(rbind(cbind(rossi[c("age", "prio")], fin = 0), cbind(rossi[c("age", 
  "prio")], fin = 1)))

survest <- NA
r <- dim(covs)[1]
for (i in 1:r) {
  newdata <- data.frame(covs[i, ], intervals, row.names = NULL)
  newdata <- vardefn(newdata)
  out <- cbind(newdata, shat = summary(survfit(model, newdata = newdata, individual = TRUE))$surv)
  survest <- rbind(survest, out)
}

avgsurv2 <- t(tapply(survest$shat, INDEX = survest[, c("fin", "week")], FUN = mean))
avgsurv2 <- melt(avgsurv2, measure.vars = c("0", "1"))
avgsurv2 <- data.frame(avgsurv2)
colnames(avgsurv2) <- list("week", "fin", "avg.shat")



model <- coxph(Surv(week0, week, arrest) ~ age + fin + prio, ties = "breslow", data = rossi2)

last <- rossi2$id[which.max(rossi2$week)]
intervals <- rossi2[rossi2$id == last, c("week0", "week", "arrest")]
covs <- data.frame(rbind(cbind(rossi[c("age", "prio")], fin = 0), cbind(rossi[c("age", 
  "prio")], fin = 1)))

survest <- NA
r <- dim(covs)[1]
for (i in 1:r) {
  newdata <- data.frame(covs[i, ], intervals, row.names = NULL)
  out <- cbind(newdata, shat = summary(survfit(model, newdata = newdata, individual = TRUE))$surv)
  survest <- rbind(survest, out)
}

avgsurv3 <- t(tapply(survest$shat, INDEX = survest[, c("fin", "week")], FUN = mean))
avgsurv3 <- melt(avgsurv3, measure.vars = c("0", "1"))
avgsurv3 <- data.frame(avgsurv3)
colnames(avgsurv3) <- list("week", "fin", "avg.shat")

avgsurv2$variable <- "avgtvests"
avgsurv3$variable <- "avgphests"

avg.surv <- rbind(avgsurv2, avgsurv3)

ggplot(data = avg.surv, mapping = aes(x = week, y = avg.shat, colour = factor(fin), 
  linetype = variable)) + # Create the survival plot
geom_step(size = 0.5) + 
# Change the appearance
labs(x = "Time (weeks)", y = "Survival Probability", colour = "Financial Aid Received", 
  linetype = "Time-Varying Coefficient") + scale_colour_manual(values = c(`0` = "grey65", 
  `1` = "black"), breaks = c("0", "1"), labels = c("No", "Yes")) + scale_linetype_manual(values = c(avgphests = 2, 
  avgtvests = 1), breaks = c("avgphests", "avgtvests"), labels = c("No", "Yes")) 
 
