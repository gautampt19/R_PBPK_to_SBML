#fenitrothion pbpk, 
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for adult rats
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
#Physiological parameters of rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#subject weight

BW =  0.250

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
# partition coefficient parameter For vinclozolin in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#blood to plasma ratio is 0.55
{
  blood_plasma_ratio=0.55
  k_liver_plasma = 4.02/ blood_plasma_ratio		 	   #Liver/blood https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  k_lung_plasma = 2.77/ blood_plasma_ratio        #lungs/blood 
  k_kidney_plasma = 2/ blood_plasma_ratio	 #kidney/blood https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  k_fat_plasma =  13.58/ blood_plasma_ratio	 #https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  k_gonad_plasma = 2.61/ blood_plasma_ratio		 #gonads/blood testes 
  k_mam_plasma = 1		 #prostate/blood partition coefficient  , to be changed
  k_skin_plasma =10/ blood_plasma_ratio ##skin/blood 
  k_restbody_plasma = 10.07/ blood_plasma_ratio     #Rest of the body/blood partition coefficient	
  
  # absorption and elimination parameters need to scale per body weight   
  kgutC = 0.87  #       
  kurineC = 0.09     #clearance L/hr/kg BWhttps://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  frac = 0.7   #https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  frac_sc=0.1   #https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  fu = 0.28     #https://pubs.acs.org/doi/full/10.1021/acs.est.3c07077
  Cl_hep = 15.50  #https://www.sciencedirect.com/science/article/pii/S0890623815000039#abs0005
  
  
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
  #15 mg/kg, 50 mg/kg
  #Oral Dosing
  multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
  case     <- factor(c("avg","high"))[1]                       #             |Select the case
  D.o      <- c(avg=50000, high= 0)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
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
            dAurine = kurine*Akidney+Cl*cliver*fu
            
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
  v2=data.frame(v)
}
#15 mg/kg oral

# ===================================================
# OBSERVED DATA - fentrothion (ppm = mg/kg)
# ===================================================
# Total 14C Contents (ppm) in rat tissues after Sumithion administration
# total_sumithion_data <- data.frame(
#   tissue = c("Blood", "Brain", "Lung", "Thymus", "Liver", "Kidney", 
#              "Pancreas", "Spleen", "Fat", "Thyroid", "Adrenals", "Testis", 
#              "Salivary_gland", "Pituitary", "Muscle", "Stomach_Intestine", 
#              "Gastrointestinal_contents"),
#   total_c14_1hr = c(2.145, 0.021, 1.060, 0.222, 2.642, 11.695, 
#                     0.687, 0.410, 0.763, 0.100, 0.308, 0.376, 
#                     0.388, 0.133, 0.146, 5.444, 3.58),
#   total_c14_24hr = c(0.028, 0.012, 0.017, 0.019, 0.085, 0.072, 
#                      0.041, 0.028, 0.066, 0.035, 0.014, 0.026, 
#                      0.013, 0.040, 0.011, 0.068, 0.021)
# )
  
# ============================================================================
# SEPARATE DATAFRAMES FOR EACH TISSUE
# ============================================================================
{
# Blood
blood <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.027, 0.028),
  concentration_ugkg = c(27, 28)
)

# Brain
brain <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.041, 0.012),
  concentration_ugkg = c(41, 12)
)

# Lung
lung <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.044, 0.017),
  concentration_ugkg = c(44, 17)
)

# Thymus
thymus <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.051, 0.019),
  concentration_ugkg = c(51, 19)
)

# Liver
liver <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.031, 0.085),
  concentration_ugkg = c(31, 85)
)

# Kidney
kidney <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.043, 0.072),
  concentration_ugkg = c(43, 72)
)

# Pancreas
pancreas <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.461, 0.041),
  concentration_ugkg = c(461, 41)
)

# Spleen
spleen <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.066, 0.028),
  concentration_ugkg = c(66, 28)
)

# Fat
fat <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(0.533, 0.034),
  concentration_ugkg = c(533, 34)
)

# Testis
testis <- data.frame(
  time_hr = c(1),
  concentration_ppm = c(0.005),
  concentration_ugkg = c(5)
)

# Salivary gland
salivary_gland <- data.frame(
  time_hr = c(1),
  concentration_ppm = c(0.082),
  concentration_ugkg = c(82)
)

# Muscle
muscle <- data.frame(
  time_hr = c(1),
  concentration_ppm = c(0.040),
  concentration_ugkg = c(40)
)

# Stomach & Intestine
stomach_intestine <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(3.692, 0.012),
  concentration_ugkg = c(3692, 12)
)

# Gastrointestinal contents
gi_contents <- data.frame(
  time_hr = c(1, 24),
  concentration_ppm = c(2.32, 0.003),
  concentration_ugkg = c(2320, 3)
)



# =================================================================

male_rats_sumithion <- data.frame(
  hours_after_admin = c(1, 3, 6, 9, 24, 48, 72, 96),
  sumithion_ppm = c(0.017, 0.026, NA, 0.019, 0.003, 0.008, 0.006, 0)
)

# Combined urinary and fecal excretion data
rat_excretion_combined <- data.frame(
  time_days = c(0, 0.5, 1, 2, 3, 4, 5),
  urine_percent = c(0, 45, 82, 88, 92, 94, 96),
  feces_percent = c(0, 2, 4, 6, 7, 8, 9),
  total_percent = c(0, 47, 86, 94, 99, 102, 105)
)

# Excretion of radiocarbon from rats after 105 mg/kg 14C-Sumithion
# Male and female rats combined
# Values are approximate, read from the graph

rat_excretion_105mg <- data.frame(
  time_days = c(0, 0.5, 1, 2, 3, 5, 7),
  urine_percent = c(0, 20, 72, 92, 96, 98, 98),
  feces_percent = c(0, 2, 8, 10, 11, 12, 12)
)

  v1 <- data.frame(v)
  
  #################################################################################################### 
  
  par(mfrow=c(3,4))
  # Plot simulated
  plot(v1$time, v1$cplasma,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Plasma Concentration (µg/L)",
       main="(a) Plasma",
       xlim=c(0, 24),
       ylim=c(0, 50))
  
  # Add observed
  points(male_rats_sumithion$hours_after_admin, male_rats_sumithion$sumithion_ppm*1000*0.55, pch=19, col="green", cex=2)
  
  
  plot(v1$time, v1$cliver,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(b) Liver",
       xlim=c(0, 24),
       ylim=c(0, 370))
  points(liver$time_hr, liver$concentration_ugkg, pch=19, col="green", cex=2)
  
  
  plot(v1$time, v1$clung,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(c) Lung",
       xlim=c(0, 24),
       ylim=c(0, 140))
  points(lung$time_hr, lung$concentration_ugkg, pch=19, col="green", cex=2)
  
  
  plot(v1$time, v1$ckidney,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(d) Kidney",
       xlim=c(0, 24),
       ylim=c(0, 120))
  points(kidney$time_hr, kidney$concentration_ugkg, pch=19, col="green", cex=2)
  
  plot(v1$time, v1$cgonad,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(e) Gonad",
       xlim=c(0, 24),
       ylim=c(0, 120))
  points(testis$time_hr, testis$concentration_ugkg, pch=19, col="green", cex=2)
  
  
  plot(v1$time, v1$cfat,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(f) Fat",
       xlim=c(0,24),
       ylim=c(0, 600))
  points(fat$time_hr, fat$concentration_ugkg, pch=19, col="green", cex=2)
  
  plot(v1$time, v1$cmam,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(g) Mammary Gland",
       xlim=c(0, 24),
       ylim=c(0, 50))
  
  
  plot(v1$time, v1$cskin,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(h) Skin",
       xlim=c(0, 24),
       ylim=c(1, 320))
  
  
  plot(v1$time, v1$crestbody,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Concentration (µg/L)",
       main="(i) Rest of Body",
       xlim=c(0, 24),
       ylim=c(1, 700))
  
  
  plot(v1$time, ((v1$Aurine)/(15000*0.25))*100,
       type="l", lwd=3, col="red",
       xlab="Time (h)",
       ylab="Cumulative Amount (µmol)",
       main="(j) Urine",
       xlim=c(0, 24),
  ylim=c(1, 100))
 # points(rat_excretion_combined$time_days*24, rat_excretion_combined$urine_percent, pch=19, col="green", cex=2)
  
  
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

####################################################################################
#50 mg/kg
observed <- data.frame(
  time = c(2, 6, 8),
  conc = c(0.20, 0.18, 0.15)  # µM
)
MW_FNT <- 277.23  # g/mol
observed$conc_ug_l <- observed$conc *MW_FNT
plot(v2$time, v2$cplasma,
     type = "l", lwd = 3, col = "red",
     xlab = "Time (h)",
     ylab = "Blood FNT concentration (µM)",
     main = "Male, oral 50 mg/kg BW (Miyamoto et al. 1977)",
     xlim = c(0, 24),
     ylim = c(0, 100))

points(observed$time, observed$conc_ug_l,
       pch = 1, col = "blue", cex = 2)

legend("topright",
       legend = c("Prediction", "Miyamoto et al. (1977)"),
       col    = c("red", "blue"),
       lty    = c(1, NA),
       pch    = c(NA, 1),
       lwd    = c(3, NA),
       bty    = "n")
