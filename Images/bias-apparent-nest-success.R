# Illustration of bias in apparent nest success
# Taken from Klett 1986 and GIM Chapter 17

library(binom)
library(ggplot2)

DSR = 0.96
HatchDate=35

PNestSuccess=DSR^HatchDate
PNestSuccess

set.seed(32432)

n.nests <- 100

nest.data <- data.frame(nest.number=1:n.nests,
                        fail.time = pmin(HatchDate,rgeom(n.nests, 1-DSR)))
head(nest.data)

sim.fate <- ggplot(data=nest.data, aes(x=fail.time, y=nest.number))+
  #ggtitle("Simulated fate of nests")+
  geom_point()+
  geom_segment(aes(x=0, xend=fail.time, y=nest.number, yend=nest.number),color="blue")+
  xlab("Date after hatch")+
  ylab("Nest")
sim.fate
ggsave(sim.fate,
       file="bias-ans-sim-fate.png", h=4, w=6, units="in", dpi=300)

# compute apparent nest success probability based on searches starting on date x
ans <- plyr::ldply(seq(0,35,5), function(x, nest.data){
    # how many nests success when followed from date x to hatch date
    nest.data <- nest.data[ nest.data$fail.time >= x,]
    ans <- mean(nest.data$fail.time >= HatchDate)
    ci=binom::binom.confint(x=sum(nest.data$fail.time >= HatchDate),
                                 n=nrow(nest.data), methods="exact")
    #browser()
    data.frame(start.survey=x, ans=ans, ans.lcl=ci$lower, ans.ucl=ci$upper)
}, nest.data=nest.data)
head(ans)

ans.plot <- ggplot(data=ans, aes(x=start.survey, y=ans))+
   ggtitle("Apparent Nest Success when\n survey starts at different times")+
   geom_line()+
   geom_errorbar(aes(ymin=ans.lcl, ymax=ans.ucl), width=.1)+
   geom_hline(aes(yintercept=PNestSuccess), color="blue", linetype="dashed")+
   ylim(0,1)+
   ylab("Apparent nest success (95% ci)")+
   geom_text(aes(x=HatchDate, y=PNestSuccess, label='True Nest Success Probability'), hjust=1, vjust=-1)
ans.plot
ggsave(ans.plot,
       file="bias-ans-bias.png", h=4, w=6, units="in", dpi=300)
