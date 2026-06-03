library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for humans 
#######################################################################
#conversion of Mcsim model in R for sensitivity analysis
#date: 04/12/17


States = unlist(c(data.frame(
  Agut= 0,		 #amount of Flutamide gut
  Aliver= 0,		 #amount of Flutamide liver
  Alung= 0,        #amount of Flutamide in lung
  Akidney= 0,      #amount of Flutamide in kidney
  Afat= 0,		 #amount of Flutamide fat
  Agonads= 0,      #amount of Flutamide gonads
  Aprostate= 0,    #amount of Flutamide in prostate gland
  Arestbody= 0,    #amount of Flutamide rest of the body
  Aplasma= 0,		 #amount of Flutamide blood plasma
  Aurine= 0,
  AliverM1= 0,     #amount of flutamide-OH in liver
  AplasmaM1= 0,    #amount of flutamide-OH in plasma
  AurineM1= 0    #amount of Flutamide in urine
)))

States
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#Physiological parameters 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#subject weight

BW = 89 

#constant Fraction of blood flows to organs (blood flow rate)
QCC = 4.8                    #Total Cardiac blood output (L/h/kg)  
HCT = 0.45  				         #hematocrit percentage
FQliver = 0.257 		         #Fraction cardiac output going to liver 
FQlung = 0.034  			       #Fraction cardiac output going to lung
FQkidney = 0.177  		       #Fraction cardiac output going to kidney                                                       
FQfat =  0.052  		         #Fraction cardiac output going to fat  
FQgut = 0.181   			       #Fraction cardiac output going to gut
FQgonads = 0.0002            #fraction cardiac output going to gonads
FQprostate = 0.0119   		   #fraction cardiac output going to prostate(Sj??gren et al., 2014)#FQprostate = 0.0013  (Inaba, 1992)         

#constant organ volume as a fraction of total body weight
Fliver = 0.026 		           #Fraction liver volume
Flung    = 0.014             #fraction lung volume  		         		                    
Fkidney = 0.004 			       #Fraction kidney volume  
Ffat = 0.187                 #fractional volume of fat  
Fgut = 0.016   				       #fractional volume of gut
Fgonads = 0.0027             #fractional volume of gonads
Fprostate = 0.00068          #fractional volume of prostate #(Sj??gren et al., 2014)              #Fprostate = 0.00065   (Inaba, 1992) 
Fplasma = 0.03976  	         #fractional volume of plasma

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# partition coefficient parameter For Flutamide
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

k_liver_plasma = 5.57		 	   #Liver/blood partition coefficient  
#k_brain_plasma = 1          #brain/blood partition coefficient
k_lung_plasma = 1.65         #lungs/blood partition coefficient
k_kidney_plasma = 2.63		 #kidney/blood partition coefficient
k_fat_plasma =  2.78	     #Fat/blood partition coefficient  
k_gonads_plasma = 1.7		 #gonads/blood partition coefficient  
k_prostate_plasma =  2.17		 #prostate/blood partition coefficient  
k_restbody_plasma = 5.57     #Rest of the body/blood partition coefficient	
k_liver_plasmaM1 = 5.9	     #Liver/blood partition coefficient  for flu-OH   

# absorption and elimination parameters need to scale per body weight   
kgut = 0.6          
kurine = 1.25                 									  #clearance of flutamide L/hr/kg BW need to scaled 
kurineM1 = 1.80
frac = 0.5
fu = 0.3
fu1 = 0.05

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# In-vitro data on metabolism and Scaling function 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
vmaxlivM1_invitro = 0.077891784       #Metabolite 1 
vmaxlivM2_invitro = 0.051927856       #metabolite 2
vmaxlivM3_invitro = 0.307451577       #metabolite 3
kmliverM1 = 1113 
kmliverM2 = 23754 
kmliverM3= 82863 
Mole_weight = 0          #molecular weight of parent compound
Mole_weightM1 = 0        #molecular weight of metabolite which further metabolize
Mole_weightM2 = 0        #molecular weight of metabolite which furhter metabolize
# microsomal proteins content, mg / gr 
MSPL = 52  				# liver microsomal protein content 
MSPG = 3     			# mg/g intestine  
#cytosol protein content, mg/g 
CYTPL = 80.7  			#mg/g liver
CYTPG = 18    			#mg/g gut
Tintestine = 2250    	#total intestine weight in gram/Whole BW
Tscale = 60             # for conversion of min to hr in scaling function
vscale = 1000 			#for conversion of liver weight in g from kg for scaling MSP to whole liver

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#initialize parameters 
############################################################################
QCblood = QCC*BW 		 			                    #Initial cardiac output for blood L/h  
QCplasma =QCblood *(1-HCT)   					              		#Adjust initial cardiac output for plasma flow  
Qliver= FQliver* QCplasma   	 				              		#Plasma flow to liver 
#Qbrain= FQbrain*QCplasma 									  		#Plasma flow to brain
Qlung= FQlung*QCplasma 									  		#Plasma flow to lung
Qkidney= FQkidney*QCplasma 								  		#Plasma flow to kidney
Qfat = FQfat*QCplasma                     				      		#plasma flow to fat  
Qgonads = FQgonads*QCplasma         				          		#plasma flow to gonads   
Qprostate = FQprostate*QCplasma         				            #plasma flow to prostate   
Qrestbody = QCplasma  -(Qliver + Qlung + Qkidney + Qfat + Qgonads + Qprostate)  #plasma flow to rest of the body   (brain compartment removed)
vliver = Fliver * BW  									 	  		#Liver Volume  
#vbrain = Fbrain*BW  											  	#volume of brain
vlung = Flung*BW												    #volume of lung
vkidney = Fkidney*BW												#volume of kidney
vfat = Ffat*BW                   							  		#Volume of  fat    
vgonads = Fgonads * BW 	 							 	  		#gonads Volume  
vprostate = Fprostate*BW                   					    #Volume of  prostate                                                             
vplasma = Fplasma*BW       							      		#volume of plasma  
vrestbody = 0.84*BW - vliver -vlung- vkidney- vfat- vgonads - vprostate - vplasma   #brian compartment removed
vmaxliverM1 = vmaxlivM1_invitro* MSPL* vliver* Tscale* vscale 
vmaxliverM2 = vmaxlivM2_invitro* MSPL* vliver* Tscale* vscale 
vmaxliverM3 = vmaxlivM3_invitro* MSPL* vliver* Tscale * vscale 

#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#    Dosing Parameters  
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# Differenzierbare Versionen einer Rechtecksfunktion - Feeding function

anaus <- function(t,t0,t1)
{
  y <- (tanh(100*(t-t0)) - tanh(100*(t-t1)))/2
  return(y)}

#Oral Dosing
multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
case     <- factor(c("avg","high"))[2]                       #             |Select the case
D.o      <- c(avg=1204, high= 250000)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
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
  Qgonads,
  Qprostate,
  Qrestbody,
  vliver,
  vlung,
  vkidney,
  vfat,
  vgonads,
  vprostate,
  vplasma,
  vrestbody,
  k_liver_plasma,        
  #k_brain_plasma,          
  k_lung_plasma,         
  k_kidney_plasma,		
  k_fat_plasma, 	     
  k_gonads_plasma,	 
  k_prostate_plasma, 		
  k_restbody_plasma,    
  k_liver_plasmaM1,	   
  vmaxliverM1,
  vmaxliverM2,
  vmaxliverM3,
  kmliverM1,
  kmliverM2,
  kmliverM3,
  kurine,
  kurineM1,
  kgut,         
  koa,
  fu,
  fu1,
  frac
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
            #cbrain = Abrain/vbrain
            clung = Alung/vlung
            ckidney = Akidney/vkidney
            cfat = Afat/vfat
            cgonads = Agonads/vgonads
            cprostate = Aprostate/vprostate
            crestbody = Arestbody/vrestbody
            cplasma = Aplasma/vplasma
            cliverM1 = AliverM1/vliver
            cplasmaM1 = AplasmaM1/vplasma
            RAML1 = vmaxliverM1*cliver*fu/(cliver*fu+kmliverM1)             #flutamide to flutamide-OH
            RAML2 = vmaxliverM2*cliver*fu/(cliver*fu+kmliverM2)         	#flutamide to FLU-6
            RAML3 = vmaxliverM3*cliver*fu/(cliver*fu+kmliverM3)         	#Flutamide-1
            
            dAgut = -kgut*Agut                             
            dAliver = kgut*Agut + Qliver*(cplasma*fu - cliver*(fu/k_liver_plasma)) - RAML1 -RAML2 - RAML3
            #dAbrain = Qbrain*(cplasma*fu - cbrain*(fu/k_brain_plasma))  
            dAlung = Qlung*(cplasma*fu - clung*(fu/k_lung_plasma))
            dAkidney = Qkidney *(cplasma*fu - ckidney*(fu/k_kidney_plasma))
            dAfat = Qfat *(cplasma*fu - cfat*(fu/k_fat_plasma))+ Input*frac                     						 	#amount of chemical in fat tissue mg
            dAgonads = Qgonads *(cplasma*fu - cgonads*(fu/k_gonads_plasma))      					 	# Amount of chemical in gonads
            dAprostate = Qprostate*(cplasma*fu - cprostate*(fu/k_prostate_plasma))   
            dArestbody = Qrestbody *(cplasma*fu - crestbody*(fu/k_restbody_plasma))
            dAplasma = (Qliver*cliver*(fu/ k_liver_plasma)) + (Qlung*clung*(fu/k_lung_plasma)) + (Qkidney*ckidney*(fu/k_kidney_plasma))+ (Qfat * cfat*(fu/k_fat_plasma))+ (Qgonads *cgonads*(fu/k_gonads_plasma))+ (Qprostate *cprostate*(fu/k_prostate_plasma)) + (Qrestbody *crestbody*(fu/k_restbody_plasma)) - (QCplasma* cplasma*fu)- kurine*Aplasma   #(Qbrain*cbrain*(fu/k_brain_plasma))
            dAurine = kurine*Aplasma
            dAliverM1 =  Qliver*(cplasmaM1*fu1 - cliverM1*(fu1/ k_liver_plasmaM1))+ RAML1
            dAplasmaM1 =  Qliver*cliverM1*(fu1/k_liver_plasmaM1) - QCplasma*cplasmaM1*fu1 -kurineM1*AplasmaM1
            dAurineM1  = kurineM1*AplasmaM1
            
            dydt = c(dAgut,dAliver,dAlung, dAkidney,dAfat,dAgonads,dAprostate,dArestbody,dAplasma,dAurine,dAliverM1,dAplasmaM1,dAurineM1)
            
            conc <- c(cplasma=cplasma, cliver = cliver, clung = clung, ckidney = ckidney,cfat = cfat,cgonads = cgonads, cprostate= cprostate, cplasmaM1 = cplasmaM1, cliverM1 = cliverM1,
                      crestbody=crestbody)
            
            res  <- list(dydt, conc)
            return(res)
            
          })}
  
  times= seq(0, 1*24*60, 2)/60                    #hour (time)
  
  v<-ode(y=States, func=PBTKmod, times=times, parms=para, method="lsoda")
  head(v)
# plot(v)

v1=data.frame(v)

# Save the simulation results to a CSV file
write.csv(v1, "Flutamide_pbpk_in_human_results.csv", row.names = TRUE)

# Plot using ggplot2
library(ggplot2)
library(tidyr)

# Reshape data to long format for ggplot
v1_long <- pivot_longer(v1, cols = -time, names_to = "Compartment", values_to = "Concentration")

# Create the plot
p <- ggplot(v1_long, aes(x = time, y = Concentration, color = Compartment)) +
  geom_line(size = 1) +
  theme_minimal() +
  labs(title = "Flutamide PBPK in Human",
       x = "Time (hours)",
       y = "Concentration") +
  theme(legend.position = "right")

# Display the plot
print(p)

# Save the plot in the same directory
ggsave("Flutamide_pbpk_in_human_plot.png", plot = p, width = 10, height = 6, dpi = 300)
