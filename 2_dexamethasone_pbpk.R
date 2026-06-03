#Dexamethasone pbpk
rm(list = ls())
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for adult rats
#######################################################################


States = unlist(c(data.frame(
  Agut= 0,		 
  Aliver= 0,		
  Aliver_met=0,   
  Alung= 0,        
  Akidney= 0,      
  Afat= 0,		
  Agonad= 0,      
  Amam= 0,    
  Askin=0,
  Arestbody= 0,    
  Aplasma= 0,		 
  Aurine= 0
  
)))

States
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#Physiological parameters of rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#subject weight

BW =  0.150

#constant Fraction of blood flows to organs (blood flow rate)
QCC = 18.7                    #Total Cardiac blood output (L/h/kg)  
HCT = 0.46  				         #hematocrit percentage
FQliver = 0.174 		         #Fraction cardiac output going to liver 
FQlung =  0.021 			       #Fraction cardiac output going to lung
FQkidney = 0.141  		       #Fraction cardiac output going to kidney                                                       
FQfat =  0.07  		         #Fraction cardiac output going to fat  
FQgonad = 0.0005            #fraction cardiac output going to gonads
FQmam = 0.01   		   #fraction cardiac output going to prostate(Sj??gren et al., 2014)#FQprostate = 0.0013  (Inaba, 1992)         
FQskin=0.1357


#constant organ volume as a fraction of total body weight

Fliver = 0.026 		           #Fraction liver volume
Flung    = 0.0104           #fraction lung volume  		         		                    
Fkidney = 0.0073 			       #Fraction kidney volume  
Ffat = 0.187                 #fractional volume of fat  
Fgonad = 0.0027            #fractional volume of gonads
Fmam = 0.002          #fractional volume of prostate #(Sj??gren et al., 2014)              #Fprostate = 0.00065   (Inaba, 1992) 
Fskin=0.16
Fplasma = 0.074	         #fractional volume of plasma

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# partition coefficient parameter For dexamethasone in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#{
k_liver_plasma = 5.06		 	   #Liver/blood partition coefficient, https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
k_lung_plasma = 0.8        #lungs/blood partition coefficient, https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
k_kidney_plasma = 1.51	 #kidney/blood partition coefficient, #https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
k_fat_plasma =  0.25	 #adjusted    #Fat/blood partition coefficient, #fitted https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27 
k_gonad_plasma = 6.7		 #gonads/blood partition coefficient, 'similar to flutamide  
k_mam_plasma = 0.0001		 #prostate/blood partition coefficient  , to be changed
k_skin_plasma = 0.3 #adjusted#prostate/blood partition coefficient , to be changed
k_restbody_plasma = 2.7     #Rest of the body/blood partition coefficient	

# absorption and elimination parameters need to scale per body weight   
kgutC = 1.87  #https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27        
kurineC = 0.197                									  #clearance of flutamide L/hr/kg BW need to scaled https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
frac = 0.38
frac_sc=2.5
fu = 0.12     #https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
Cl_hep = 0.4044  #to be changed  https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#initialize parameters 
############################################################################
QCblood = QCC*BW 		 			                    #Initial cardiac output for blood L/h  
QCplasma =QCblood *(1-HCT)   					              		#Adjust initial cardiac output for plasma flow  
Qliver= FQliver* QCplasma   	 				              		#Plasma flow to liver 
Qlung= FQlung*QCplasma 									  		#Plasma flow to lung
Qkidney= FQkidney*QCplasma 								  		#Plasma flow to kidney
Qfat = FQfat*QCplasma                     				      		#plasma flow to fat  
Qgonad = FQgonad*QCplasma         				          		#plasma flow to gonad   
Qmam = FQmam*QCplasma         				            #plasma flow to mammary gland  
Qskin = FQskin*QCplasma         				            #plasma flow to skin
Qrestbody = QCplasma  -(Qliver + Qlung + Qkidney + Qfat + Qgonad + Qmam +Qskin)  #plasma flow to rest of the body   (brain compartment removed)

vliver = Fliver * BW  									 	  		#Liver Volume  
vlung = Flung*BW												    #volume of lung
vkidney = Fkidney*BW												#volume of kidney
vfat = Ffat*BW                   							  		#Volume of  fat    
vgonad = Fgonad * BW 	 							 	  		#gonads Volume  
vmam = Fmam*BW                   					    #Volume of  mammary
vskin=Fskin*BW
vplasma = Fplasma*BW       							      		#volume of plasma  
vrestbody = 0.84*BW - (vliver +vlung+ vkidney+ vfat+ vgonad+  vmam+vskin + vplasma)   #brian compartment removed


#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#    Dosing Parameters  
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# Differenzierbare Versionen einer Rechtecksfunktion - Feeding function

anaus <- function(t,t0,t1)
{
  y <- (tanh(100*(t-t0)) - tanh(100*(t-t1)))/2
  return(y)}
#2.25 mg/kg sc
#0.225 mg/kg
#Oral Dosing
multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
case     <- factor(c("avg","high"))[1]                       #             |Select the case
D.o      <- c(avg=2250, high= 5)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
dose.O   <- D.o                                         # (micromol/d) |oral   dose
EoA.O    <- 1
ifelse (multiple==TRUE, n.O <- 3, n.O <- 1)                 #             |number of dosing per day
uptake.O <- EoA.O*dose.O/n.O                             # (nmol)      |amount of uptake
period.O <- 3/60                                            # (h)         |uptake period
koa      <- uptake.O/period.O                               # (nmol/h)    |uptake rate
ifelse (multiple==TRUE,t0 <- c(0, 6, 12) + rep((0:10)*24, each=n.O),t0<-0)
t1 <- t0 + period.O
OD <- data.frame(t0, t1)


# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Compile parameters to be computed  in initialized
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
para <- unlist(c(data.frame( 
  
  QCblood,
  QCplasma,
  Qliver,
  Qlung,
  Qkidney,
  Qfat,
  Qgonad,
  Qmam,
  Qskin,
  Qrestbody,
  vliver,
  vlung,
  vkidney,
  vfat,
  vgonad,
  vmam,
  vskin,
  vplasma,
  vrestbody,
  k_liver_plasma,        
  k_lung_plasma,         
  k_kidney_plasma,		
  k_fat_plasma, 	     
  k_gonad_plasma,	 
  k_mam_plasma, 
  k_skin_plasma,
  k_restbody_plasma,  
  kurineC,
  kgutC,         
  koa,
  fu,
  frac,
  Cl_hep
)))
para



########################################################################
#PBPK function model equations 
#########################################################################

PBTKmod <- function(t,y,para) 
  
{
  with (as.list(c(y, para)),
        {
          
          
          ANAUS.O   <- sum(apply(OD, 1, function(x) anaus(t, x[1], x[2])))
          
          Input     <- koa*ANAUS.O                          # Dosing (oral)
          
          cliver = Aliver/vliver
          clung = Alung/vlung
          ckidney = Akidney/vkidney
          cfat = Afat/vfat
          cgonad = Agonad/vgonad
          cmam = Amam/vmam
          cskin=Askin/vskin
          crestbody = Arestbody/vrestbody
          cplasma = Aplasma/vplasma
          
          
          kgut=kgutC*(BW^0.25)
          kurine=kurineC*(BW^0.25)
          Cl=Cl_hep*(BW^0.25)
          dAgut = -kgut*Agut                       
          dAliver = kgut*Agut + Qliver*(cplasma - cliver/k_liver_plasma) - Cl*cliver*fu
          dAliver_met=Cl*cliver*fu
          
          dAlung = Qlung*(cplasma - (clung/k_lung_plasma))
          dAkidney = Qkidney *(cplasma - (ckidney/k_kidney_plasma))- kurine*Akidney
          dAfat = Qfat *(cplasma - (cfat/k_fat_plasma))                     						 	#amount of chemical in fat tissue mg
          dAgonad = Qgonad *(cplasma - (cgonad/k_gonad_plasma))      					 	# Amount of chemical in gonads
          dAmam = Qmam*(cplasma - (cmam/k_mam_plasma))   
          dAskin = Qskin*(cplasma - (cskin/k_skin_plasma))  
          dArestbody = Qrestbody *(cplasma - (crestbody/k_restbody_plasma))
          dAplasma = (Qliver*(cliver/ k_liver_plasma)) + (Qlung*(clung/k_lung_plasma)) + 
            (Qkidney*(ckidney/k_kidney_plasma))+ (Qfat * (cfat/k_fat_plasma))+ 
            (Qgonad *(cgonad/k_gonad_plasma))+ (Qmam *(cmam/k_mam_plasma)) + 
            (Qskin *(cskin/k_skin_plasma)) + 
            (Qrestbody *(crestbody/k_restbody_plasma)) - 
            (QCplasma* cplasma)    + Input  *frac_sc *BW
          dAurine = kurine*Akidney
          
          dydt = c(dAgut,dAliver,dAliver_met,
                   dAlung, dAkidney,dAfat,dAgonad,dAmam,dAskin,
                   dArestbody,dAplasma,dAurine)
          
          conc <- c(cplasma=cplasma, cliver = cliver, clung = clung, ckidney = ckidney,cfat = cfat,
                    cgonad = cgonad, cmam= cmam, cskin=cskin,
                    crestbody=crestbody)
          
          res  <- list(dydt, conc)
          return(res)
          
        })}

times= seq(0, 24, 1)                   #hour (time)

v<-ode(y=States, func=PBTKmod, times=times, parms=para, method="lsoda")
head(v)
v1=data.frame(v)
write.csv(v1, file="C:/Users/gauta/OneDrive/Desktop/URV projects/PBPK Model code/output/2_dexamethasone_pbpk.csv", row.names=FALSE)
#}
#2.25 mg/kg s.c.

# ===================================================
# OBSERVED DATA - DEXAMETHASONE (ng/mL)
# ===================================================

# Arterial Blood
arterial_blood <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(1000, 1200, 800, 400, 50, 2)
)

# Liver
liver <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(8000, 10000, 6000, 3000, 800, 20)
)

# Lung
lung <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(1000, 1200, 800, 400, 100, 2)
)

# Spleen
spleen <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(2000, 1500, 800, 300, 100, 5)
)

# Kidney
kidney <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(2000, 2500, 1500, 800, 200, 10)
)

# Heart
heart <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(1500, 1800, 1000, 500, 150, 5)
)

# Intestine
intestine <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(10000, 6000, 2000, 800, 200, 5)
)

# Muscle
muscle <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(800, 1000, 600, 300, 80, 3)
)

# Fat
fat <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(400, 500, 300, 150, 50, 1)
)

# Brain
brain <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(100, 200, 150, 80, 20, 1)
)

# Bone
bone <- data.frame(
  time = c(0.5, 1, 2, 4, 8, 24),
  conc = c(500, 600, 400, 200, 50, 3)
)

# Skin
skin <- data.frame(
  time = c(0.5, 1, 2, 4, 6, 8, 12, 24),
  conc = c(400, 500, 350, 200, 120, 80, 30, 3)
)


v1 <- data.frame(v)
# 

par(mfrow=c(3,4))
# Plot simulated
plot(v1$time, v1$cplasma*0.664,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Blood Concentration (µg/L)",
     main="(a) Plasma",
     xlim=c(0, 24),
     ylim=c(0, 1500))

# Add observed
points(arterial_blood$time, arterial_blood$conc, pch=19, col="green", cex=2)


plot(v1$time, v1$cliver,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(b) Liver",
     xlim=c(0, 24),
     ylim=c(0, 7000))
points(liver$time, liver$conc, pch=19, col="green", cex=2)


plot(v1$time, v1$clung,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(c) Lung",
     xlim=c(0, 24),
     ylim=c(0, 1900))
points(lung$time, lung$conc, pch=19, col="green", cex=2)


plot(v1$time, v1$ckidney,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(d) Kidney",
     xlim=c(0, 24),
     ylim=c(0, 3500))
points(kidney$time, kidney$conc, pch=19, col="green", cex=2)

plot(v1$time, v1$cgonad,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(e) Gonad",
     xlim=c(0, 24),
     ylim=c(0, 10000))


plot(v1$time, v1$cfat,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(f) Fat",
     xlim=c(0,24),
     ylim=c(0, 700))
points(fat$time, fat$conc, pch=19, col="green", cex=2)


plot(v1$time, v1$cskin,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(g) Skin",
     xlim=c(0, 24),
     ylim=c(1, 700))
points(skin$time, skin$conc, pch=19, col="green", cex=2)



plot(v1$time, v1$crestbody,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(h) Rest of Body",
     xlim=c(0, 24),
     ylim=c(1, 6500))


plot(v1$time, v1$Aurine,
     type="l", lwd=3, col="red",
     xlab="Time (i)",
     ylab="Cumulative Amount (µmol)",
     main="(k) Urine",
     xlim=c(0, 24))


# ===== Legend at bottom =====
par(mar=c(0,0,0,0))
plot.new()
legend(locator(1),
       legend = c("Simulated Model", "Observed Data"),
       col    = c("red", "green"),
       lty    = c(1, NA),
       pch    = c(NA, 19),
       lwd    = c(3, 2),
       pt.cex = c(NA, 2),
       bty    = "o")


library(ggplot2)
library(patchwork)

# Helper function to create each panel
make_plot <- function(sim_x, sim_y, obs_data = NULL,
                      title, ylab, ylim_range, color = "red") {
  
  sim_df <- data.frame(time = sim_x, value = sim_y)
  
  p <- ggplot(sim_df, aes(x = time, y = value)) +
    geom_line(color = color, linewidth = 1.2) +
    scale_x_continuous(limits = c(0, 24)) +
    scale_y_continuous(limits = ylim_range) +
    labs(title = title, x = "Time (h)", y = ylab) +
    theme_bw() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.title  = element_text(size = 9),
          axis.text   = element_text(size = 8))
  
  # Use coord_cartesian instead of scale limits — prevents data clipping
  if (!is.null(ylim_range)) {
    p <- p + coord_cartesian(ylim = ylim_range)
  }
  
  if (!is.null(obs_data)) {
    p <- p + geom_point(data = obs_data, aes(x = time, y = conc),
                        color = "green4", shape = 19, size = 3,
                        inherit.aes = FALSE)
  }
  p
}

# ── Build each panel ──────────────────────────────────────────────────────────
p1  <- make_plot(v1$time, v1$cplasma * 0.664, arterial_blood,
                 "(a) Plasma",        "Blood Concentration (µg/L)", c(0, 1500))
p2  <- make_plot(v1$time, v1$cliver,  liver,
                 "(b) Liver",         "Concentration (µg/L)",       c(0.0, 8000))
p3  <- make_plot(v1$time, v1$clung,   lung,
                 "(c) Lung",          "Concentration (µg/L)",       c(0, 1900))
p4  <- make_plot(v1$time, v1$ckidney, kidney,
                 "(d) Kidney",        "Concentration (µg/L)",       c(0, 3500))
p5  <- make_plot(v1$time, v1$cgonad, NULL,
                 "(e) Gonad",         "Concentration (µg/L)",       c(0, 10000))
p6  <- make_plot(v1$time, v1$cfat,    fat,
                 "(f) Fat",           "Concentration (µg/L)",       c(0, 700))
p7  <- make_plot(v1$time, v1$cmam,    NULL,
                 "(g) Mammary Gland", "Concentration (µg/L)",       c(0, 0.5))
p8  <- make_plot(v1$time, v1$cskin,   skin,
                 "(h) Skin",          "Concentration (µg/L)",       c(0, 700))
p9  <- make_plot(v1$time, v1$crestbody, NULL,
                 "(i) Rest of Body",  "Concentration (µg/L)",       c(0.0, 8500))
p10 <- make_plot(v1$time, v1$Aurine,  NULL,
                 "(j) Urine",         "Cumulative Amount (µmol)",   NULL,
                 color = "purple")

# ── Shared legend ─────────────────────────────────────────────────────────────
legend_plot <- ggplot() +
  geom_line(data = data.frame(x = c(1), y = c(1.1)),
            aes(x, y, color = "Simulated"), linewidth = 1.2) +
  geom_point(data = data.frame(x = 1.5, y = 0.9),
             aes(x, y, color = "Observed"), shape = 19, size = 4) +
  scale_color_manual(
    name   = NULL,
    values = c("Simulated" = "red", "Observed" = "green4")
  ) +
  xlim(0.1, 0.4) + ylim(0.7, 1.3) +
  theme_void() +
  theme(legend.position = "right")



# ── Combine — legend fills the 2 empty cells in row 3 ─────────────────────────
combined <- (p1 | p2 | p3 | p4) /
  (p5 | p6 | p7 | p8) /
  (p9 | p10 | legend_plot | plot_spacer()) +  # legend in 3rd slot
  plot_layout(heights = c(1, 1, 1))


combined

#0.225 mg/Kg SC
dose_0225 <- data.frame(
  dose_mgkg = 0.225,
  route     = "SC",
  time_h    = c(0, 1, 2, 3, 6, 9, 12, 24, 36, 48),
  conc_ngmL = c(NA, 130, 80, 35, 25, 20, 20, 2.5, 1.2, NA)
)



# Dose: 0.005 mg/kg, SC (red triangles)
dose_0005 <- data.frame(
  dose_mgkg = 0.005,
  route     = "SC",
  time_h    = c(0, 1, 2, 3, 6, 9, 12),
  conc_ngmL = c(NA, 3.0, 2.5, 2.0, 0.8, 0.5, 0.3)
)