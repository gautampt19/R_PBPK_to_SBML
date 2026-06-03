#Vinclozolin pbpk mouse.
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for adult mouse
#######################################################################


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
#Physiological parameters of mouse
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#subject weight

BW =  0.025

#constant Fraction of blood flows to organs (blood flow rate)
QCC = 14                   #Total Cardiac blood output (L/h/kg)  , brown
HCT = 0.45  				         #hematocrit percentage, brown
FQliver = 0.161 		         #Fraction cardiac output going to liver , brown
FQlung =  0.021 			       #Fraction cardiac output going to lung, same as rat
FQkidney = 0.091  		       #Fraction cardiac output going to kidney , brown                                                      
FQfat =  0.07  		         #Fraction cardiac output going to fat  , same
FQgonad = 0.0007            #fraction cardiac output going to gonads, brown
FQmam = 0.01   		   #fraction cardiac output going to prostate, same(Sj??gren et al., 2014)#FQprostate = 0.0013  (Inaba, 1992)         
FQskin=0.058 #brown


#constant organ volume as a fraction of total body weight

Fliver = 0.055		           #Fraction liver volume
Flung    = 0.007           #fraction lung volume  		         		                    
Fkidney = 0.017 			       #Fraction kidney volume  
Ffat = 0.07                 #fractional volume of fat  
Fgonad = 0.0003            #fractional volume of gonads
Fmam = 0.002          #fractional volume of prostate, same #(Sj??gren et al., 2014)              #Fprostate = 0.00065   (Inaba, 1992) 
Fskin=0.166
Fplasma = 0.049	         #fractional volume of plasma

0.166*0.25
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# partition coefficient parameter For vinclozolin in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  k_liver_plasma = 3.91		 	   #Liver/blood https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_lung_plasma = 2.77        #lungs/blood https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_kidney_plasma = 2.14	 #kidney/blood https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_fat_plasma =  13.06	 #fitted, https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_gonad_plasma = 2.61		 #gonads/blood testes https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_mam_plasma = 1		 #prostate/blood partition coefficient  , to be changed
  k_skin_plasma =6.66 ##skin/blood https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  k_restbody_plasma = 0.07     #Rest of the body/blood partition coefficient	
  
  # absorption and elimination parameters need to scale per body weight   
  kgutC = 0.47  #       
  kurineC = 0.4     #clearance L/hr/kg BWhttps://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  frac = 2.99   #https://www.sciencedirect.com/science/article/pii/S0890623815000039#sec0055
  frac_sc=0.3
  fu = 0.164     #https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  Cl_hep = 2.50  #https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  
  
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
  #100 mg/Kg
  #Oral Dosing
  multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
  case     <- factor(c("avg","high"))[1]                       #             |Select the case
  D.o      <- c(avg=100, high= 5)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
  dose.O   <- D.o                                         # (micromol/d) |oral   dose
  EoA.O    <- 1
  #ifelse (multiple==TRUE, n.O <- 3, n.O <- 1)                 #             |number of dosing per day
  uptake.O <- EoA.O*dose.O/n.O                             # (nmol)      |amount of uptake
  period.O <- 3/60                                            # (h)         |uptake period
  koa      <- uptake.O/period.O                               # (nmol/h)    |uptake rate
  #ifelse (multiple==TRUE,t0 <- c(0, 6, 12) + rep((0:10)*24, each=n.O),t0<-0)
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
            dAgut = -kgut*Agut   + Input*frac *BW                   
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
              (QCplasma* cplasma)    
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

  max(v1$cplasma)
  AUC <- sum(diff(v2$time) * (head(v2$cplasma, -1) + tail(v2$cplasma, -1)) / 2)
  print(AUC)
#100 mg/kg oral

# ===================================================
# OBSERVED DATA - Vinclozolin (uM)
# ===================================================
{
  # Arterial Blood
  vinclozolin <- data.frame(
    time = c(0.5, 1, 2, 3, 4, 6, 8, 12, 24, 48),
    conc = c(12, 18, 20, 18, 15, 10, 6, 3, 1, 0.5),
    sd = c(2, 3, 3, 3, 2, 2, 1, 0.5, 0.2, 0.1)
  )
  
  
  # ===================================================
  # VINCLOZOLIN - TISSUE DISTRIBUTION (ORGAN-WISE)
  # Dose: 100 mg/kg (oral)
  # Units: µM
  # ===================================================
  
  # Serum
  serum_vinc <- data.frame(
    time = c(2, 8),
    conc = c(16.9, 8.7),
    sd = c(4.0, 2.5)
  )
  
  # Liver
  liver_vinc <- data.frame(
    time = c(2, 8),
    conc = c(48.19, 26.87),
    sd = c(16.64, 7.43)
  )
  
  # Kidney
  kidney_vinc <- data.frame(
    time = c(2, 8),
    conc = c(32.86, 19.42),
    sd = c(8.90, 4.74)
  )
  
  # Brain
  brain_vinc <- data.frame(
    time = c(2, 8),
    conc = c(9.05, 6.19),
    sd = c(0.83, 1.98)
  )
  
  # Testes
  testes_vinc <- data.frame(
    time = c(2, 8),
    conc = c(7.36, 4.83),
    sd = c(0.70, 1.28)
  )
  
  # Prostate
  prostate_vinc <- data.frame(
    time = c(2, 8),
    conc = c(8.64, 15.62),
    sd = c(0.95, 7.59)
  )
  
  # Fat
  fat_vinc <- data.frame(
    time = c(2, 8),
    conc = c(49.71, 182.77),
    sd = c(9.63, 22.28)
  )
  
  
  v1 <- data.frame(v)
  
  #################################################################################################### 
  
  par(mfrow=c(3,4))
  # Plot simulated
  plot(v1$time, v1$cplasma,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Blood Concentration (µg/L)",
       main="(a) Plasma",
       xlim=c(0, 24),
       ylim=c(0, 6000))
  
  # Add observed
  points(vinclozolin$time, vinclozolin$conc*286.11, pch=19, col="green", cex=2)
  
  points(serum_vinc$time, serum_vinc$conc*286.11, pch=19, col="blue", cex=2)
  
  plot(v1$time, v1$cliver,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(b) Liver",
       xlim=c(0, 24),
       ylim=c(0, 37000))
  points(liver_vinc$time, liver_vinc$conc*286.11, pch=19, col="green", cex=2)
  
  
  plot(v1$time, v1$clung,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(c) Lung",
       xlim=c(0, 24),
       ylim=c(0, 17000))
  
  
  plot(v1$time, v1$ckidney,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(d) Kidney",
       xlim=c(0, 24),
       ylim=c(0, 12000))
  points(kidney_vinc$time, kidney_vinc$conc*286.11, pch=19, col="green", cex=2)
  
  plot(v1$time, v1$cgonad,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(e) Gonad",
       xlim=c(0, 24),
       ylim=c(0, 12000))
  
  
  plot(v1$time, v1$cfat,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(f) Fat",
       xlim=c(0,24),
       ylim=c(0, 60000))
  points(fat_vinc$time, fat_vinc$conc*286.11, pch=19, col="green", cex=2)
  
  plot(v1$time, v1$cmam,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(g) Mammary Gland",
       xlim=c(0, 24),
       ylim=c(10, 5300))
  
  
  plot(v1$time, v1$cskin,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(h) Skin",
       xlim=c(0, 24),
       ylim=c(1, 32000))
  
  
  plot(v1$time, v1$crestbody,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(i) Rest of Body",
       xlim=c(0, 24),
       ylim=c(1, 700))
  
  
  plot(v1$time, v1$Aurine,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Cumulative Amount (µmol)",
       main="(j) Urine",
       xlim=c(0, 24))
}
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

