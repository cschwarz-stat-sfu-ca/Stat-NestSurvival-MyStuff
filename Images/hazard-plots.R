# illustrate proportional hazard model

set.seed(234324)

hazard <- expand.grid( T=1:100, Habitat=c("Grassland","Scrub"), HazardTrend=c("Constant","Varying","Varying2"), stringsAsFactors=FALSE)

hazard$loghazard <- 1 + 2*(hazard$Habitat=="Grassland") + (hazard$HazardTrend %in% c("Varying","Varying2"))*sin(hazard$T/20)*3 +
      (hazard$HazardTrend=="Varying2")*rep(rnorm(max(hazard$T), sd=1), nrow(hazard)/max(hazard$T))

ggplot(data=hazard, aes(x=T, y=loghazard, color=Habitat))+
  ggtitle("Constant vs varying hazard")+
  geom_line()+
  facet_wrap(~HazardTrend, ncol=1)+
  xlab("Time")+ylab("log(Hazard) of nest failure")


p1 <- ggplot(data=hazard[hazard$HazardTrend=="Constant",], aes(x=T, y=loghazard, color=Habitat))+
  ggtitle("Constant vs varying hazard")+
  geom_line()+
  facet_wrap(~HazardTrend, ncol=1)+
  xlab("Time")+ylab("log(Hazard) of nest failure")+ ylim(-3,8)+
  scale_y_continuous(breaks=-10:10)
p1
ggsave(p1, 
    file=file.path("hazard1.png"), h=4, w=6, units="in", dpi=300)
  
p2 <- ggplot(data=hazard[hazard$HazardTrend=="Varying",], aes(x=T, y=loghazard, color=Habitat))+
  ggtitle("Constant vs varying hazard")+
  geom_line()+
  facet_wrap(~HazardTrend, ncol=1)+
  xlab("Time")+ylab("log(Hazard) of nest failure")+ ylim(-3,8)+
  scale_y_continuous(breaks=-10:10)

p2
ggsave(p2, 
    file=file.path("hazard2.png"), h=4, w=6, units="in", dpi=300)


p3 <- ggplot(data=hazard[hazard$HazardTrend=="Varying2",], aes(x=T, y=loghazard, color=Habitat))+
  ggtitle("Constant vs varying hazard")+
  geom_line()+
  facet_wrap(~HazardTrend, ncol=1)+
  xlab("Time")+ylab("log(Hazard) of nest failure")+ ylim(-3,8)+
  scale_y_continuous(breaks=-10:10)

p3
ggsave(p3, 
    file=file.path("hazard3.png"), h=4, w=6, units="in", dpi=300)
