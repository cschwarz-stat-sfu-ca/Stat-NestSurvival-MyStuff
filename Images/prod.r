# Think of the egg problem
#

set.seed(233432)

n.nests <- 1000000
n.days  <- 20   # of days from end of clutch to fledge
dsr     <- .95  # daily survival rate
mean.laid <- .5 # mean productivity per nest


p0   <- .10 # proportion sampled at day 0
p10  <- .10 # proportion sampled at day 10
# Generate population of nests with final productivity without worrying about survival of nests 
prod <- data.frame(Nest=1:n.nests, Laid=rpois(n.nests, lambda=mean.laid))

# overall survival to fledge
dsr^n.days

surv <- matrix( rbinom(n.nests * n.days, 1, dsr), nrow=n.nests)

prod$alive.10 <- apply(surv[,1:10],1, FUN=prod)  # is the nest alive at day 10
prod$Fledge   <- prod$Laid * apply(surv, 1, FUN=prod)

prod$WhenDied <- apply(cbind(surv,0), 1, which.min)

# check that basic structure is ok
mean(prod$Laid)
mean(prod$Fledge)
mean(prod$WhenDied > n.days)



# select two samples at day 0 and at day 10.
p0   <- .10 # proportion sampled at day 0
p10  <- .30 # proportion sampled at day 10 of nest still "alive" and not yet sampled

prod$sample.0  <- as.logical(rbinom(n.nests, 1, p0))
prod$sample.10 <- as.logical(rbinom(n.nests, 1, (1-prod$sample.0) *prod$alive.10 *p10))

prod$WhenDied[ prod$sample.0] [1:20]
prod$WhenDied[ prod$sample.10][1:20]

# show that raw estimates of productivity are biased
sum(prod$sample.0)
sum(prod$sample.10)
sum( prod$sample.0 | prod$sample.10)

# what is mean fledge of nests that are sampled
mean( prod$Fledge[ prod$sample.0 ]) # unbiased
mean( prod$Fledge[ prod$sample.10]) # biased high

mean( prod$Fledge[ prod$sample.0 | prod$sample.10])  # biased high

mean( c(prod$Fledge[prod$sample.0], prod$Fledge[prod$sample.10]*dsr^10)) # now unbiased

      