library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for adult rats
#######################################################################
#conversion of Mcsim model in R for sensitivity analysis
#date: 04/12/17


States = unlist(c(data.frame(
  Agut= 0,		 #amount of Flutamide gut
  Aliver= 0,		 #amount of Flutamide liver
  Aliver_met=0,   #flutamide metabolite in rat
  Alung= 0,        #amount of Flutamide in lung
  Akidney= 0,      #amount of Flutamide in kidney
  Afat= 0,		 #amount of Flutamide fat
  Agonad= 0,      #amount of Flutamide gonads
  Amam= 0,    #amount of Flutamide in prostate gland
  Askin=0,
  Arestbody= 0,    #amount of Flutamide rest of the body
  Aplasma= 0,		 #amount of Flutamide blood plasma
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
# partition coefficient parameter For Flutamide in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

k_liver_plasma = 3.27		 	   #Liver/blood partition coefficient  
k_lung_plasma = 1.65         #lungs/blood partition coefficient
k_kidney_plasma = 15.63		 #kidney/blood partition coefficient, #fitted
k_fat_plasma =  34.78	     #Fat/blood partition coefficient, #fitted  
k_gonad_plasma = 23.7		 #gonads/blood partition coefficient  
k_mam_plasma = 1		 #prostate/blood partition coefficient  , to be changed
k_skin_plasma =  	0.1 #prostate/blood partition coefficient , to be changed
k_restbody_plasma = 0.07     #Rest of the body/blood partition coefficient	

# absorption and elimination parameters need to scale per body weight   
kgutC = 0.64        
kurineC = 0.0715                 									  #clearance of flutamide L/hr/kg BW need to scaled 
frac = 0.59
fu = 0.15
Cl_hep = 0.38  #to be changed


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
#5000, 10000
#Oral Dosing
multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
case     <- factor(c("avg","high"))[1]                       #             |Select the case
D.o      <- c(avg=1, high= 5)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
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
            # 
            dAgut = -kgut*Agut   + Input  *frac *BW                     
            dAliver = kgut*Agut + Qliver*(cplasma - cliver/k_liver_plasma) - Cl*cliver*fu
            dAliver_met=Cl*cliver*fu
           
            dAlung = Qlung*(cplasma - (clung/k_lung_plasma))
            dAkidney = Qkidney *(cplasma - (ckidney/k_kidney_plasma))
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
              (QCplasma* cplasma)   - kurine*Aplasma*fu
            dAurine = kurine*Aplasma*fu
           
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
v3=data.frame(v)
#}
v3$cplasma
max_cplasma <- max(v3$cplasma)
print(max_cplasma)
# plasma data (ug/L)
plasma_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(400, 350, 200, 120, 100),
  sd = c(50, 40, 30, 20, 15)
)

liver_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(2500, 2000, 800, 300, 150),
  sd = c(300, 250, 100, 50, 30)
)

lung_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(600, 500, 300, 150, 120),
  sd = c(80, 60, 40, 25, 20)
)

kidney_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(8000, 6000, 3000, 1500, 1000),
  sd = c(1000, 800, 400, 200, 150)
)

fat_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(8000, 5000, 2500, 1200, 800),
  sd = c(1000, 600, 300, 150, 100)
)

gonads_data <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(5000, 4000, 2000, 1000, 600),
  sd = c(600, 500, 250, 120, 80)
)
# 
v1 <- data.frame(v)
# 
#plot plasma
plasma_obs <- data.frame(
  time = c(0.5, 2, 6, 24, 48),
  conc = c(400, 350, 200, 120, 100),
  sd = c(50, 40, 30, 20, 15)
)
par(mfrow=c(3,4))
# Plot simulated
plot(v1$time, v1$cplasma,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Plasma Concentration (µg/L)",
     main="(a) Plasma",
     xlim=c(0, 60),
     ylim=c(0, 600))

# Add observed
points(plasma_obs$time, plasma_obs$conc, pch=19, col="green", cex=2)
arrows(plasma_obs$time, plasma_obs$conc - plasma_obs$sd,
       plasma_obs$time, plasma_obs$conc + plasma_obs$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)


plot(v1$time, v1$cliver,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(b) Liver",
     xlim=c(0, 60),
     ylim=c(0, 5000))
points(liver_data$time, liver_data$conc, pch=19, col="green", cex=2)
arrows(liver_data$time, liver_data$conc - liver_data$sd,
       liver_data$time, liver_data$conc + liver_data$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)


plot(v1$time, v1$clung,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(c) Lung",
     xlim=c(0, 60),
     ylim=c(0, 1000))
points(lung_data$time, lung_data$conc, pch=19, col="green", cex=2)
arrows(lung_data$time, lung_data$conc - lung_data$sd,
       lung_data$time, lung_data$conc + lung_data$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)



plot(v1$time, v1$ckidney,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(d) Kidney",
     xlim=c(0, 60),
     ylim=c(0, 10000))
points(kidney_data$time, kidney_data$conc, pch=19, col="green", cex=2)
arrows(kidney_data$time, kidney_data$conc - kidney_data$sd,
       kidney_data$time, kidney_data$conc + kidney_data$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)

plot(v1$time, v1$cgonad,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(e) Gonad",
     xlim=c(0, 48),
     ylim=c(0, 8000))
points(gonads_data$time, gonads_data$conc, pch=19, col="green", cex=2)
arrows(gonads_data$time, gonads_data$conc - gonads_data$sd,
       gonads_data$time, gonads_data$conc + gonads_data$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)


plot(v1$time, v1$cfat,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(e) Fat",
     xlim=c(0, 60),
     ylim=c(0, 9000))
points(fat_data$time, fat_data$conc, pch=19, col="green", cex=2)
arrows(fat_data$time, fat_data$conc - fat_data$sd,
       fat_data$time, fat_data$conc + fat_data$sd,
       angle=90, code=3, length=0.1, col="green", lwd=2)

plot(v1$time, v1$cmam,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(g) Mammary Gland",
     xlim=c(0, 60),
     ylim=c(10, 1000))


plot(v1$time, v1$cskin,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(h) Skin",
     xlim=c(0, 60),
     ylim=c(1, 200))



plot(v1$time, v1$crestbody,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Concentration (µg/L)",
     main="(i) Rest of Body",
     xlim=c(0, 60),
     ylim=c(1, 60))


plot(v1$time, v1$Aurine,
     type="l", lwd=3, col="red",
     xlab="Time (h)",
     ylab="Cumulative Amount (µmol)",
     main="(k) Urine",
     xlim=c(0, 60))

# ===== Legend at bottom =====
par(mar=c(0,0,0,0))
plot.new()

legend("topright",
       legend = c("Simulated Model", "Observed Data ± SD"),
       col    = c("red", "green"),
       lty    = c(1, NA),
       pch    = c(NA, 19),
       lwd    = c(3, 2),
       pt.cex = c(NA, 2),
       bty    = "o")

#Flutamide 10 mg/kg
flutamide_10mgkg <- data.frame(
  time_h = c(0.5,  1.0,  2.0,  3.0,  4.0,  8.0),
  conc_ng_ml = c(400,  300,  130,   50,   25,   10),
  sd_ng_ml   = c( 80,   70,   40,   15,    8,    4)
)


# par(mfrow=c(2,2))
# # Plot simulated
# plot(v2$time, v2$cplasma,
#      type="l", lwd=3, col="red",
#      xlab="Time (h)",
#      ylab="Plasma Concentration (µg/L)",
#      main="(a) Plasma oral 10 mg/kg",
#      xlim=c(0, 60),
#      ylim=c(0, 1200))
# 
# # Add observed
# points(flutamide_10mgkg$time_h, flutamide_10mgkg$conc_ng_ml, pch=19, col="green", cex=2)
# arrows(flutamide_10mgkg$time_h, flutamide_10mgkg$conc_ng_ml - flutamide_10mgkg$sd_ng_ml,
#        flutamide_10mgkg$time_h, flutamide_10mgkg$conc_ng_ml + flutamide_10mgkg$sd_ng_ml,
#        angle=90, code=3, length=0.1, col="green", lwd=2)
# 
# 
# #futamide 5 mg/kg iv
# flutamide_iv_5mgkg <- data.frame(
#   time_h     = c(0.5,  1.0,  2.0,  3.0,  4.0,  8.0),
#   conc_ng_ml = c(800,  400,  100,   40,   15,    5),
#   sd_ng_ml   = c(120,   80,   20,    8,    3,    1)
# )
# 
# plot(v3$time, v3$cplasma,
#      type="l", lwd=3, col="red",
#      xlab="Time (h)",
#      ylab="Plasma Concentration (µg/L)",
#      main="(b) Plasma iv 5 mg/kg",
#      xlim=c(0, 60),
#      ylim=c(0, 1200))
# 
# # Add observed
# points(flutamide_iv_5mgkg$time_h, flutamide_iv_5mgkg$conc_ng_ml, pch=19, col="green", cex=2)
# arrows(flutamide_iv_5mgkg$time_h, flutamide_iv_5mgkg$conc_ng_ml - flutamide_iv_5mgkg$sd_ng_ml,
#        flutamide_iv_5mgkg$time_h, flutamide_iv_5mgkg$conc_ng_ml + flutamide_iv_5mgkg$sd_ng_ml,
#        angle=90, code=3, length=0.1, col="green", lwd=2)

