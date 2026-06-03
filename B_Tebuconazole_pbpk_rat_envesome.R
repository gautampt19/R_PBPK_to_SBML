#tebuconazole pbpk
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# PBPK model  file for adult rats
#######################################################################


States = unlist(c(data.frame(
  Agut= 0,		 #amount of  gut
  Aliver= 0,		 #amount of chemical liver
  Aliver_met=0,   # rat
  Alung= 0,        #amount of  in lung
  Akidney= 0,      #amount of  in kidney
  Askin=0,
  Arestbody= 0,    #amount of  rest of the body
  Aplasma= 0,		 #amount of  blood plasma
  Aurine= 0,
  Afeces=0
)))

States
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#Physiological parameters of rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#subject weight

BW =  0.2

#constant Fraction of blood flows to organs (blood flow rate)
QCC = 18.7                    #Total Cardiac blood output (L/h/kg)  
HCT = 0.46  				         #hematocrit percentage
FQliver = 0.174 		         #Fraction cardiac output going to liver 
FQlung =  0.021 			       #Fraction cardiac output going to lung
FQkidney = 0.141  		       #Fraction cardiac output going to kidney                                                       
FQskin=0.1357                 #Fraction cardiac output going to skin


#constant organ volume as a fraction of total body weight

Fliver = 0.026 		           #Fraction liver volume
Flung    = 0.0104           #fraction lung volume  		         		                    
Fkidney = 0.0073 			       #Fraction kidney volume  
Fskin=0.16
Fplasma = 0.074	         #fractional volume of plasma

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# partition coefficient parameter For tebuconazole in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
{ 
k_liver_plasma = 14.92		 	   #Liver/plasma , R&R
  k_lung_plasma = 18.16        #lungs/plasma , R&R
  k_kidney_plasma = 13.56	 #kidney/plasma , R&R
  k_skin_plasma =42.99        ##skin/plasma, R&r
  k_restbody_plasma = 0.07     #Rest of the body/plasma partition coefficient	
  
  # absorption and elimination parameters need to scale per body weight   
  kgutC = 0.67      #       
  kurineC = 3.4     #
  kfecesC=0.3      #
  frac = 2.89   #
  fu = 0.17     #excel
  Cl_hep = 0.12  #excel, L/hr*kg
  
  #%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  #initialize parameters 
  ############################################################################
  QCblood = QCC*BW 		 			                    #Initial cardiac output for blood L/h  
  QCplasma =QCblood *(1-HCT)   					              		#Adjust initial cardiac output for plasma flow  
  Qliver= FQliver* QCplasma   	 				              		#Plasma flow to liver 
  Qlung= FQlung*QCplasma 									  		#Plasma flow to lung
  Qkidney= FQkidney*QCplasma 								  		#Plasma flow to kidney
  Qskin = FQskin*QCplasma         				            #plasma flow to skin
  Qrestbody = QCplasma  -(Qliver + Qlung + Qkidney +Qskin)  #plasma flow to rest of the body   (brain compartment removed)
  
  vliver = Fliver * BW  									 	  		#Liver Volume  
  vlung = Flung*BW												    #volume of lung
  vkidney = Fkidney*BW												#volume of kidney
  vskin=Fskin*BW
  vplasma = Fplasma*BW       							      		#volume of plasma  
  vrestbody = 0.84*BW - (vliver +vlung+ vkidney+vskin + vplasma)   #brian compartment removed
  
  
  #+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  #    Dosing Parameters  
  #+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  
  # Differenzierbare Versionen einer Rechtecksfunktion - Feeding function
  
  anaus <- function(t,t0,t1)
  {
    y <- (tanh(100*(t-t0)) - tanh(100*(t-t1)))/2
    return(y)}
  #2=200, 20=20000
  #Oral Dosing
  multiple <- FALSE                                           # TRUE for multiple dosing, FALSE for single dose
  case     <- factor(c("avg","high"))[1]                       #             |Select the case
  D.o      <- c(avg=2000, high= 5)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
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
    Qskin,
    Qrestbody,
    vliver,
    vlung,
    vkidney,
    vskin,
    vplasma,
    vrestbody,
    k_liver_plasma,        
    k_lung_plasma,         
    k_kidney_plasma,		
    k_skin_plasma,
    k_restbody_plasma,  
    kurineC,
    kfecesC,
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
            cskin=Askin/vskin
            crestbody = Arestbody/vrestbody
            cplasma = Aplasma/vplasma
            
            
            kgut=kgutC*(BW^0.25)
            kurine=kurineC*(BW^0.25)
            kfeces=kfecesC*(BW^0.25)
            Cl=Cl_hep*(BW^0.25)
            dAgut = -kgut*Agut   + Input*frac *BW    - kfeces*Agut              
            dAliver = kgut*Agut + Qliver*(cplasma - cliver/k_liver_plasma) - Cl*cliver*fu
            dAliver_met=Cl*cliver*fu
            
            dAlung = Qlung*(cplasma - (clung/k_lung_plasma))
            dAkidney = Qkidney *(cplasma - (ckidney/k_kidney_plasma))- kurine*Akidney
            dAskin = Qskin*(cplasma - (cskin/k_skin_plasma))  
            dArestbody = Qrestbody *(cplasma - (crestbody/k_restbody_plasma))
            dAplasma = (Qliver*(cliver/ k_liver_plasma)) + (Qlung*(clung/k_lung_plasma)) + 
              (Qkidney*(ckidney/k_kidney_plasma)) + 
              (Qskin *(cskin/k_skin_plasma)) + 
              (Qrestbody *(crestbody/k_restbody_plasma)) - 
              (QCplasma* cplasma)    
            dAurine = kurine*Akidney
            dAfeces= kfeces*Agut
            
            dydt = c(dAgut,dAliver,dAliver_met,
                     dAlung, dAkidney,dAskin,
                     dArestbody,dAplasma,dAurine,dAfeces)
            
            conc <- c(cplasma=cplasma, cliver = cliver, clung = clung, ckidney = ckidney, cskin=cskin,
                      crestbody=crestbody)
            
            res  <- list(dydt, conc)
            return(res)
            
          })}
  
  times= seq(0, 72, 1)                   #hour (time)
  
  v<-ode(y=States, func=PBTKmod, times=times, parms=para, method="lsoda")
  head(v)
  v1=data.frame(v)

#plot(v1$time,v1$cplasma/1000)
library(ggplot2)
plot(obs_plasma$time,obs_plasma$plasma_conc_ug_g, time="l")
###############################################################2 mg/kg oral
  write.csv(v1, "tebu_2.csv", row.names = FALSE)
  v1=read.csv("tebu_2.csv")
  
