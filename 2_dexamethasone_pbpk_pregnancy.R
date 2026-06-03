#Dexamethasone pbpk
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model  file for adult rats
#######################################################################


States = unlist(c(data.frame(
  Agut= 0,		 #amount of Flutamide gut
  Aliver= 0,		 #amount of Flutamide liver
  Aliver_met = 0,
  Alung= 0,        #amount of Flutamide in lung
  Akidney= 0,      #amount of Flutamide in kidney
  Afat= 0,		 #amount of Flutamide fat
  Agonad= 0,      #amount of Flutamide gonads
  Amam=0,
  Askin= 0,    #amount of Flutamide in prostate gland
  Aurine= 0,
  Aplacenta=0,
  Arestbody= 0,    #amount of Flutamide rest of the body
  Aliver_fetus=0,
  Arestbody_fetus=0,
  Aamniotic_fluid=0,
  Aplasma_fetus=0,
  Aplasma= 0		 #amount of Flutamide blood plasma
)))

States


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# partition coefficient parameter For dexamethasone in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
GD=20   #days
#para <- c(
  k_liver_plasma = 5.06		 	   #Liver/blood partition coefficient, https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
  k_lung_plasma = 0.8        #lungs/blood partition coefficient, https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
  k_kidney_plasma = 1.51	 #kidney/blood partition coefficient, #https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
  k_fat_plasma =  0.25	 #adjusted    #Fat/blood partition coefficient, #fitted https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27 
  k_gonad_plasma = 6.7		 #gonads/blood partition coefficient, 'similar to flutamide  
  k_mam_plasma = 0.001		 #prostate/blood partition coefficient  , to be changed
  k_skin_plasma = 0.3 #adjusted#prostate/blood partition coefficient , to be changed
  k_restbody_plasma = 2.7     #Rest of the body/blood partition coefficient	
  
  k_placenta_plasma = 0.01	     #Fitted, Placenta/blood partition coefficient  
  k_liverfetus_plasma=5.06
  k_restbodyfetus_plasma = 2.7
  
  # absorption and elimination parameters need to scale per body weight   
  kgutC = 1.87  #https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27        
  kurineC = 0.197#clearance of flutamide L/hr/kg BW need to scaled https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
  frac = 0.38
  frac_sc=2.5
  fu = 0.18     #https://doi.org/10.1124/jpet.105.095851
  Cl_hep = 0.4044  #to be changed  https://pmc.ncbi.nlm.nih.gov/articles/PMC7448200/#s27
  

  #clearance/vm
  FK_t1 = 0.2325                							     #fractional constant for placental transfer from mother to fetus file:///C:/Users/deepika/Downloads/work/merlon/PBPK/data/dexamethason%20pregnanc%20data%202.pdf
  FK_t2 =1.8     										     #fractional constant for placental transfer from fetus to mother file:///C:/Users/deepika/Downloads/work/merlon/PBPK/data/dexamethason%20pregnanc%20data%202.pdf
  FK_t3 = 0.2325      										 #fractional constant for chemical transfer from amniotic fluid to fetus
  FK_t4 = 1.8         										 #fractional constant for chemical from fetus to amniotic fluid
 
  #######################################################################
  # Physiology
  #######################################################################
  BW0=0.225 #!BW before gestation (no wt. given; 63 days old; value from Charles River used'
  VLivC <- 0.035     # vol. of liver
  VlungC=   0.0064    #1.6 ml, 0.64% of bw
  VKidC <- 0.0084    # vol. of kidney
  VFatC <- 0.07      # initial vol. of fat
  VgonC=0.0089   #https://www.sciencedirect.com/science/article/pii/S0041008X13001294#f0005
  VmamC = 0.01     
  VskinC=   0.16    #40 ml, 16% of bw
  VPlasC <- 0.0466   # vol. of plasma
 
 # for calculating BW, fetal volume, amniotic fluid, vfat   
  
  # Constants
  PupBW <- 4500         # pup birth weight (mg)
  VfetD18 <- 1051.74    # volume of fetus on GD18 (mg)
  N <- 13 
  
  #fetal parameters
  VFLiv = 0.3152 * exp(-exp(11.49 - 0.649 * GD)) * N / 1000   #eq 11
  VFPlasC = 0.0466 
  mgkg  = 1.0e6	  #!conversion from mg to kg
  
  
  Htc=0.46
  QLivC = 0.183
  QLungC=0.1
  QKidC = 0.141 
  QFatC = 0.07
  QGonC=0.01   #https://www.sciencedirect.com/science/article/pii/S0041008X13001294#f0005
  QMamC = 0.002
  QSkinC=0.1357
  QCI0 = 24.56
  
  
  #number of fetuses
  #!initial placenta flows
  Qdec1=0.0
  Qdec2=0.0
  Qcap=0.0
 
 

  # number of fetuses
  #volume of amniotic fluid, eq 6
  # Lookup table: GD and corresponding VAF per fetus (L)
  GD_table <- c(0, 10, 11, 12, 13, 14, 15, 16, 18, 19, 20, 21)
  VAFC_table <- c(0.0, 1.7e-5, 2.89e-5, 8.0e-5, 1.5e-4, 2.22e-4, 
                  3.3e-4, 5.14e-4, 6.11e-4, 5.2e-4, 3.5e-4, 1.9e-4)
  #)

  
  #+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  #    Dosing Parameters  
  #+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  
  # Differenzierbare Versionen einer Rechtecksfunktion - Feeding function
  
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
  D.o      <- c(avg=100, high= 5)[case]      # (micromole)   |oral   dose   #sometimes this messes up... check if neccessary
  dose.O   <- D.o                                         # (micromol/d) |oral   dose
  EoA.O    <- 1
  ifelse (multiple==TRUE, n.O <- 3, n.O <- 1)                 #             |number of dosing per day
  uptake.O <- EoA.O*dose.O                             # (nmol)      |amount of uptake
  period.O <- 3/60                                            # (h)         |uptake period
  koa      <- uptake.O/period.O                               # (nmol/h)    |uptake rate
  ifelse (multiple==TRUE,t0 <- c(0, 6, 12) + rep((0:10)*24, each=n.O),t0<-0)
  t1 <- t0 + period.O
  OD <- data.frame(t0, t1)
  
  
  #physiological param
  #GD = T/24 
  
  ##### volume of mammary tissue  3
  # Initialize vectors
  # VmamI <- numeric(length(GD))
  # Vmam <- numeric(length(GD))
  # 
  # for (i in 1:length(GD)) {
  #   if (GD[i] < 3) {
  #     VmamI[i] <- VmamC * BW0    # vol. of mammary tissue in non-pregnant rat (L)
  #     Vmam[i] <- VmamI[i]
  #   } else if (GD[i] >= 3) {
  #     VmamI[i] <- VmamC * BW0
  #     Vmam[i] <- VmamI[i] * (1.0 + (0.27 * GD[i]))
  #   }
  # }
  
  VmamI <- VmamC * BW0
  Vmam  <- if (GD < 3) VmamI else VmamI * (1.0 + 0.27 * GD)
  
  #fat volume
  # Fat volume (L), eq 4
  
  VFatI <- VFatC * BW0  # Initial volume of fat
  VFat <- VFatI * (1.0 + (0.0165 * GD))
  
  # Fetal Volume Equation (O'Flaherty 1992), eq 5
  # Fetal volume for one fetus (kg)
  VFet1 <- ifelse(GD < 11,
                  ((0.1206 * GD)^4.53) / 1.0e6,
                  ifelse(GD < 18,
                         ((1.5 * (GD - 10))^2.8) / 1.0e6,
                         (VfetD18 + ((PupBW - VfetD18) / 4) * (GD - 18)) / 1.0e6))
  
  
  
  # Whole litter (kg)
  VFet <- VFet1 * N
  
  # Amniotic fluid volume for one fetus (linear interpolation)
  VAFX <- approx(GD_table, VAFC_table, xout = GD, rule = 2)$y
  
  # Whole litter (L)
  VAF <- VAFX * N
  
  #!Equations for growth of tissues in dam/fetus, !Equations from O'Flaherty, et al. 1992 and Gentry, et al. 2002, which were based on data 
  #!from Buelke-Sam, et al.
  #vol of rat placenta (L)  - eq 1
  
  # VPlac <- numeric(length(GD))
  # 
  # for (i in 1:length(GD)) {
  #   if (GD[i] <= 6) {
  #     VPlac[i] <- 1.0e-10
  #   } else if (GD[i] <= 10) {
  #     VPlac[i] <- (N * (8 * (GD[i] - 6))) / 1.0e6
  #   } else if (GD[i] > 10) {
  #     VPlac[i] <- (N * ((32 * (exp(-0.23 * (GD[i] - 10)))) + (40 * (exp(0.28 * (GD[i] - 10)) - 1)))) / 1.0e6
  #   }
  # }
  # 
  VPlac <- if (GD <= 6) {
    1.0e-10
  } else if (GD <= 10) {
    (N * (8 * (GD - 6))) / 1.0e6
  } else {
    (N * ((32 * exp(-0.23 * (GD - 10))) + (40 * (exp(0.28 * (GD - 10)) - 1)))) / 1.0e6
  }
  #BW of mother, eq 7
  BW = BW0+(VFat-VFatI)+(Vmam-VmamI)+VPlac+VFet+VAF
  
  
  
  #other tissue volume
  vliver = VLivC*BW                                         #!vol. of liver eq 8
  vkidney = VKidC*BW                                       #!vol. of kidney eq 9
  vplasma = VPlasC*BW                                   # !vol. of plasma eq 10
  vgonad= VgonC*BW 
  Vlung= VlungC*BW        #https://pmc.ncbi.nlm.nih.gov/articles/PMC3978528/table/pharmaceutics-06-00097-t001/
  vskin=VskinC*BW        #https://pmc.ncbi.nlm.nih.gov/articles/PMC3978528/table/pharmaceutics-06-00097-t001/
  vmam     <- Vmam
  vfat     <- VFat
  
  VFLiver = 0.3152 * exp(-exp(11.49 - 0.649 * GD)) * N / 1000   #eq 11
  VFPlasC = 0.0466
  VFPlasma = VFPlasC * VFet                     #eq 12
  VFtis=(0.92*VFet)-(VFLiver+VFPlasma)
  VFmass=(0.92*VFet)-(VFLiver+VFPlasma+VFtis)
  VTis=0.84*BW-(vliver + Vlung + vkidney + vfat + vgonad + vmam + vskin + vplasma + VPlac + VFet + VAF)
  vrestbody=VTis
  vmass_balance=0.84*BW-(vliver + Vlung + vkidney + vfat + vgonad + vmam + vskin + vplasma + VPlac + VFet + VAF+VTis)
  #Blood flow rate to placenta   eq2
  
  # Qdec1 <- numeric(length(GD))
  # Qdec2 <- numeric(length(GD))
  # Qcap <- numeric(length(GD))
  # QPla1 <- numeric(length(GD))
  # 
  # # Calculate components for each GD value
  # for (i in 1:length(GD)) {
  #   if (GD[i] <= 6) {
  #     QPla1[i] <- 1.0e-10
  #     Qdec1[i] <- 0.0
  #     Qdec2[i] <- 0.0
  #     Qcap[i] <- 0.0
  #   } else if (GD[i] <= 10) {
  #     Qdec1[i] <- 0.55 * (GD[i] - 6)              # yolk sac placenta predominates
  #     Qdec2[i] <- 0.0
  #     Qcap[i] <- 0.0
  #   } else if (GD[i] <= 12) {
  #     Qdec1[i] <- 0.0
  #     Qdec2[i] <- 2.2 * exp(-0.23 * (GD[i] - 10)) # yolk sac placenta disappears
  #     Qcap[i] <- 0.0
  #   } else if (GD[i] > 12) {
  #     Qdec1[i] <- 0.0
  #     Qdec2[i] <- 0.0
  #     Qcap[i] <- (0.1207 * (GD[i] - 12))^4.36     # chorioallantoic placenta appears
  #   }
  # }
  
  
  # Combine the components (vectorized)
  # Qdec <- Qdec1 + Qdec2
  # 
  # # Calculate blood flow (L/h)
  # QPla1 <- N * (0.02 * Qdec + Qcap) / 24
  # 
  # # Adjust blood flows for plasma flow
  # QPlas <- 1 - Htc                              
  # QPla <- QPla1 * QPlas                         # plasma flow to placenta (L/h)
  # 
  # QPla2 <- (N * (0.02 * Qdec + Qcap)) * QPlas   # L/day
  # 
  
  QPla_calc <- function(GD_val, N, Htc) {
    if (GD_val <= 6) {
      return(1.0e-10)
    } else if (GD_val <= 10) {
      Qdec <- 0.55 * (GD_val - 6)
      Qcap <- 0.0
    } else if (GD_val <= 12) {
      Qdec <- 2.2 * exp(-0.23 * (GD_val - 10))
      Qcap <- 0.0
    } else {
      Qdec <- 0.0
      Qcap <- (0.1207 * (GD_val - 12))^4.36
    }
    N * (0.02 * Qdec + Qcap) / 24 * (1 - Htc)
  }
  
  QPla <- QPla_calc(GD, N, Htc)
  
  
  QCI = 24.56 - 0.1323 * GD     # Cardiac Index (L/h/kg)
  QC1 = QCI * BW                 # Cardiac Output (L/h)
  QC = QC1 * (1 - Htc)          # Adjusted for plasma flow
  print(QC)
  
  #non-pregnant
  
  QC01 = QCI0 * BW0
  QC0 = QC01 * (1 - Htc)
  print(QC0)
  
  #blood flow to fat eq 14
  
  QFatI = QFatC*QC0                                    #non-pregant
  QFat = QFatI * (VFat/VFatI)
  
  #blood flow to mammary gland, eq 15
  
  QmamI = QMamC * QC0           #non pregnant
  QMam = QmamI * (Vmam/VmamI)
  
  #blood flow to liver, eq 16
  
  QLiv    <- QLivC  * QC0
  QKid    <- QKidC  * QC
  QGon    <- QGonC  * QC
  QLung   <- QLungC * QC
  QSkin   <- QSkinC * QC
  
  Qdec1 <- numeric(length(GD))
  Qdec2 <- numeric(length(GD))
  Qcap <- numeric(length(GD))
  QPla1 <- numeric(length(GD))

  # Calculate components for each GD value
  for (i in 1:length(GD)) {
    if (GD[i] <= 6) {
      QPla1[i] <- 1.0e-10
      Qdec1[i] <- 0.0
      Qdec2[i] <- 0.0
      Qcap[i] <- 0.0
    } else if (GD[i] <= 10) {
      Qdec1[i] <- 0.55 * (GD[i] - 6)              # yolk sac placenta predominates
      Qdec2[i] <- 0.0
      Qcap[i] <- 0.0
    } else if (GD[i] <= 12) {
      Qdec1[i] <- 0.0
      Qdec2[i] <- 2.2 * exp(-0.23 * (GD[i] - 10)) # yolk sac placenta disappears
      Qcap[i] <- 0.0
    } else if (GD[i] > 12) {
      Qdec1[i] <- 0.0
      Qdec2[i] <- 0.0
      Qcap[i] <- (0.1207 * (GD[i] - 12))^4.36     # chorioallantoic placenta appears
    }
  }

  # Combine the components (vectorized)
  Qdec <- Qdec1 + Qdec2

  # Calculate blood flow (L/h)
  QPla1 <- N * (0.02 * Qdec + Qcap) / 24

  # Adjust blood flows for plasma flow
  QPlas <- 1 - Htc
  QPla <- QPla1 * QPlas                         # plasma flow to placenta (L/h)

  QPla2 <- (N * (0.02 * Qdec + Qcap)) * QPlas   # L/day


  
  
  # Fetal cardiac output (approximation: same fraction as mother)
  #fetal blood flow, eq 21
  QEF = (QPla2 / (1 + 20000 * exp(-0.55 * GD))) / 24  # L/h
  #fetal liver (61% of cO), eq 22
  QFLivC <- 0.061
  QFLiv = QFLivC * QEF
  #fetal rest bodz, eq 23
  QFTis = QEF - QFLiv  
  #fetal mass balance
  QFetBalance <- QEF - (QFLiv + QFTis)
  
  #rest body blood flow, eq 20
  QTis <- QC - (QLiv + QLung + QKid + QFat + QGon + QMam + QSkin + QPla+QEF)
 qmass_bal=QC - (QLiv + QLung + QKid + QFat + QGon + QMam + QSkin + QPla+QEF+QTis)
 # para <- unlist(c(data.frame( 
 #   Vmam, VFat,VFet, 
 #   VAF, VPlac, BW, VLiv, VKid, VPlas, VGon, Vlung, Vskin, VFLiv, VFPlas, VFtis, VTis,
 #   QLivC, 
 #   QC, QLiv, QKid, QFat, QMam, QGon, QSkin, QPla, QLung, QTis, 
 #   k_liver_plasma, k_lung_plasma, k_kidney_plasma, k_fat_plasma, k_gonad_plasma, k_skin_plasma, k_mam_plasma, 
 #   k_restbody_plasma, k_placenta_plasma, kgutC, kurineC, kfecesC, fu, k_liverfetus_plasma, 
 #   k_restbodyfetus_plasma
 # )))
 # para
 # 
  para <- c(
    # Volumes
    vmam = vmam, vfat = vfat, vfet = VFet,
    VAF = VAF, VPlac = VPlac, BW = BW,
    vliver = vliver, vkidney = vkidney, vplasma = vplasma,
    vgonad = vgonad, vlung = Vlung, vskin = vskin,
    vrestbody = vrestbody,
    VFLiv = VFLiver, VFPlasma = VFPlasma, VFtis = VFtis,
    # Flows
    QLivC = QLivC,
    QC = QC, QLiv = QLiv, QKid = QKid, QFat = QFat,
    QMam = QMam, QGon = QGon, QSkin = QSkin,
    QPla = QPla, QLung = QLung, QTis = QTis, QEF = QEF,
    QFLiv=QFLiv, QFTis=QFTis,
    # Partition coefficients
    k_liver_plasma = k_liver_plasma, k_lung_plasma = k_lung_plasma,
    k_kidney_plasma = k_kidney_plasma, k_fat_plasma = k_fat_plasma,
    k_gonad_plasma = k_gonad_plasma, k_skin_plasma = k_skin_plasma,
    k_mam_plasma = k_mam_plasma, k_restbody_plasma = k_restbody_plasma,
    k_placenta_plasma = k_placenta_plasma,
    k_liverfetus_plasma = k_liverfetus_plasma,
    k_restbodyfetus_plasma = k_restbodyfetus_plasma,
    # PK parameters
    kgutC = kgutC, kurineC = kurineC, fu = fu, Cl_hep = Cl_hep,
    # Placental transfer
    FK_t1 = FK_t1, FK_t2 = FK_t2, FK_t3 = FK_t3, FK_t4 = FK_t4  )
  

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
            clung = Alung/Vlung
            ckidney = Akidney/vkidney
            cfat = Afat/vfat
            cgonad = Agonad/vgonad
            cmam = Amam/vmam
            cskin=Askin/vskin
                    
            
            cplacenta       <- Aplacenta / (VPlac+ 1.0e-10)
            crestbody = Arestbody/vrestbody
            cliver_fetus    <- Aliver_fetus / (VFLiv + 1.0e-33)
            crestbody_fetus <- Arestbody_fetus / (VFtis + 1.0e-33)
            camnioticfluid  <- Aamniotic_fluid / (VAF  + 1.0e-33)
            cplasma_fetus   <- Aplasma_fetus   / (VFPlasma + 1.0e-7)
            cplasma = Aplasma/vplasma
            
            kgut=kgutC*(BW^0.25)
            kurine=kurineC*(BW^0.25)
            Cl=Cl_hep*(BW^0.25)
            
            K_t1 <- FK_t1 * (VFet^0.75)   # mother to fetus placental transfer coefficient
            K_t2 <- FK_t2 * (VFet^0.75 )   # fetus to mother placental transfer coefficient
            K_t3 <- FK_t3 * (VFet^0.75 )   # amniotic fluid to fetus transfer coefficient
            K_t4 <- FK_t4 * (VFet^0.75)   # fetus to amniotic fluid transfer coefficient
            
            
            
            dAgut = -kgut*Agut                    
            dAliver = kgut*Agut + QLiv*(cplasma - cliver/k_liver_plasma) - Cl*cliver*fu
            dAliver_met=Cl*cliver*fu
            
            dAlung = QLung*(cplasma - (clung/k_lung_plasma))
            dAkidney = QKid *(cplasma - (ckidney/k_kidney_plasma))- kurine*Akidney
            dAfat       <- QFat  * (cplasma - (cfat   / k_fat_plasma))
            dAgonad     <- QGon  * (cplasma - (cgonad / k_gonad_plasma))
            dAmam       <- QMam  * (cplasma -( cmam   / k_mam_plasma))
            dAskin      <- QSkin * (cplasma - (cskin  / k_skin_plasma))
            dAurine     <- kurine * Akidney
            # Placenta
            dAplacenta <- QPla * (cplasma - (cplacenta / k_placenta_plasma)) - 
              (K_t1 * cplacenta/k_placenta_plasma) + 
              K_t2 * cplasma_fetus
            
            dArestbody  <- QTis  * (cplasma -( crestbody / k_restbody_plasma))
            
            
            # Fetal liver, need to change this
            dAliver_fetus <- QFLiv * (cplasma_fetus - cliver_fetus / k_liverfetus_plasma)
            
            
            # Fetal rest of body
            dArestbody_fetus <- QFTis * (cplasma_fetus - crestbody_fetus / k_restbodyfetus_plasma) -
              K_t3 * crestbody_fetus + K_t4 * camnioticfluid
            
            
            # Amniotic fluid
            dAamniotic_fluid <- K_t3 * crestbody_fetus - K_t4 * camnioticfluid
            
            # Fetal plasma
            dAplasma_fetus <- QFLiv * (cliver_fetus / k_liverfetus_plasma) +
              QFTis * (crestbody_fetus / k_restbodyfetus_plasma) -
              QEF  * cplasma_fetus +
              K_t1 * (cplacenta / k_placenta_plasma) -
              K_t2 * cplasma_fetus
        
            
            
            
            dAplasma <- QLiv   * (cliver    / k_liver_plasma)    +
              QLung  * (clung     / k_lung_plasma)      +
              QKid   * (ckidney   / k_kidney_plasma)    +
              QFat   * (cfat      / k_fat_plasma)       +
              QGon   * (cgonad    / k_gonad_plasma)     +
              QMam   * (cmam      / k_mam_plasma)       +
              QSkin  * (cskin     / k_skin_plasma)      +
              QTis   * (crestbody / k_restbody_plasma)  +
              QPla   * (cplacenta / k_placenta_plasma)    -
              QC     * cplasma + Input  *frac_sc *BW   
            
          
            
            dydt <- c(dAgut, dAliver, dAliver_met, dAlung, dAkidney, dAfat,
                      dAgonad, dAmam, dAskin, dAurine,
                      dAplacenta,dArestbody,  dAliver_fetus, dArestbody_fetus,
                      dAamniotic_fluid, dAplasma_fetus,dAplasma)
            
            conc <- c(cliver = cliver, clung = clung,
                      ckidney = ckidney, cfat = cfat, cgonad = cgonad,
                      cmam = cmam, cskin = cskin,cplacenta = cplacenta, crestbody = crestbody,
                       cliver_fetus = cliver_fetus,
                      crestbody_fetus = crestbody_fetus,
                      cplasma_fetus = cplasma_fetus,cplasma = cplasma)
            res  <- list(dydt, conc)
            return(res)
            
          })}
  
  times= seq(0, 62, 0.1)                   #hour (time)
  
  v<-ode(y=States, func=PBTKmod, times=times, parms=para, method="lsoda", rtol   = 1e-4,     # loosened from default 1e-6
       atol   = 1e-6 )     # cap maximum step size)

  head(v)
  v1=data.frame(v)
plot(v1$time,v1$cplasma, type="l")
 
# #https://www.sciencedirect.com/science/article/pii/S0278691523006154#sec3
# 
# # Table 3. Tissue concentrations and calculated FEs
# # Units: ng/mL, median (25th percentile, 75th percentile), SC dose
# 
# # --- Observed data ---
# obs_maternal <- data.frame(
#   dose_mg_kg = c(0.1,   0.4),
#   time=c(48,48),
#   median_ng_ml     = c(8.15,  37.6),
#   p25        = c(6.81,  30.0),
#   p75        = c(11.35, 45.4)
# )
# 
# obs_fetal_plasma <- data.frame(
#   dose_mg_kg = c(0.1,  0.4),
#   time=c(1,1),
#   median_ng_ml     = c(2.21, 6.03),
#   p25        = c(1.68, 4.33),
#   p75        = c(2.63, 7.24)
# )
# 
# obs_fetal_lung <- data.frame(
#   dose_mg_kg = c(0.1,  0.4),
#   time=c(1,1),
#   median_ng_g     = c(5.76, 13.1),
#   p25        = c(4.56, 9.92),
#   p75        = c(7.64, 17.6)
# )
# 
# obs_fetal_brain <- data.frame(
#   dose_mg_kg = c(0.1,  0.4),
#   time=c(1,1),
#   median_ng_g     = c(1.31, 3.61),
#   p25        = c(0.97, 2.72),
#   p75        = c(1.81, 4.37)
# )
# print(maternal_plasma)
# print(fetal_plasma)
# print(fetal_lung)
# print(fetal_brain)
# 
# 
# library(ggplot2)
# library(dplyr)
# library(patchwork)   
# 
# ggplot() +
#   # Simulated time-course
#   geom_line(data = v1,
#             aes(x = time, y = cplasma),
#             color = "steelblue", linewidth = 1.0) +
#   # Observed median points
#   geom_point(data = obs_maternal,
#              aes(x = time, y = 8.15),
#              size = 4, color = "tomato") +
#   # Dose labels
#     labs(title   = "Maternal Plasma — Simulated vs Observed",
#        x       = "Time (h) / Concentration (ng/mL)",
#        y       = "Concentration (ng/mL)",
#        caption = "Line: model simulation | Points ± IQR: observed (median, 25th–75th percentile)") +
#   theme_bw(base_size = 12) +
#   theme(plot.title   = element_text(face = "bold", hjust = 0.5),
#         plot.caption = element_text(color = "grey50"))
#   
# 
# ####################################################################################################
# #dxm plasma data
# ####################################################################################################
# 
