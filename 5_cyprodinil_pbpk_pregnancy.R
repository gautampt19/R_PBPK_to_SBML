#cyprodinil pbpk - with pregnancy parameters
library(deSolve)
library(FME)
library(coda)
library(rootSolve)

#######################################################################
# States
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
  Aurine= 0,
  Aplacenta=0,          # NEW: placenta
  Aliver_fetus=0,       # NEW: fetal liver
  Arestbody_fetus=0,    # NEW: fetal rest of body
  Aamniotic_fluid=0,    # NEW: amniotic fluid
  Aplasma_fetus=0       # NEW: fetal plasma
)))

#######################################################################
# Gestational Day
#######################################################################

GD <- 19   # Set gestational day here

#######################################################################
# Physiological parameters (base, non-pregnant rat)
#######################################################################

BW0 = 0.225          # pre-pregnancy body weight (kg)
HCT  = 0.46          # hematocrit
Htc  = HCT

# Fractional organ volumes
VLivC   <- 0.026
VlungC  <- 0.0104
VKidC   <- 0.0073
VFatC   <- 0.187
VgonC   <- 0.0027
VmamC   <- 0.002
VskinC  <- 0.16
VPlasC  <- 0.074

# Fractional cardiac outputs (non-pregnant baseline)
QCI0    <- 18.7       # L/h/kg
QLivC   <- 0.174
QLungC  <- 0.021
QKidC   <- 0.141
QFatC   <- 0.07
QGonC   <- 0.0005
QMamC   <- 0.01
QSkinC  <- 0.1357

#######################################################################
# Pregnancy-dependent volumes (dynamic, function of GD)
#######################################################################

PupBW   <- 4500       # pup birth weight (mg)
VfetD18 <- 1051.74    # fetal volume on GD18 (mg)
N       <- 13         # number of fetuses

# Mammary gland volume
VmamI <- VmamC * BW0
Vmam  <- if (GD < 3) VmamI else VmamI * (1.0 + 0.27 * GD)

# Fat volume
VFatI <- VFatC * BW0
VFat  <- VFatI * (1.0 + (0.0165 * GD))

# Fetal volume (one fetus, kg)
VFet1 <- ifelse(GD < 11,
                ((0.1206 * GD)^4.53) / 1.0e6,
                ifelse(GD < 18,
                       ((1.5 * (GD - 10))^2.8) / 1.0e6,
                       (VfetD18 + ((PupBW - VfetD18) / 4) * (GD - 18)) / 1.0e6))
VFet <- VFet1 * N   # whole litter

# Amniotic fluid volume
GD_table   <- c(0, 10, 11, 12, 13, 14, 15, 16, 18, 19, 20, 21)
VAFC_table <- c(0.0, 1.7e-5, 2.89e-5, 8.0e-5, 1.5e-4, 2.22e-4,
                3.3e-4, 5.14e-4, 6.11e-4, 5.2e-4, 3.5e-4, 1.9e-4)
VAFX <- approx(GD_table, VAFC_table, xout = GD, rule = 2)$y
VAF  <- VAFX * N

# Placenta volume
VPlac <- if (GD <= 6) {
  1.0e-10
} else if (GD <= 10) {
  (N * (8 * (GD - 6))) / 1.0e6
} else {
  (N * ((32 * exp(-0.23 * (GD - 10))) + (40 * (exp(0.28 * (GD - 10)) - 1)))) / 1.0e6
}

# Maternal body weight (updated for pregnancy)
BW <- BW0 + (VFat - VFatI) + (Vmam - VmamI) + VPlac + VFet + VAF

# Organ volumes
vliver    <- VLivC  * BW
vkidney   <- VKidC  * BW
vplasma   <- VPlasC * BW
vgonad    <- VgonC  * BW
vlung     <- VlungC * BW
vskin     <- VskinC * BW
vmam      <- Vmam
vfat      <- VFat

# Fetal sub-volumes
VFLiver  <- 0.3152 * exp(-exp(11.49 - 0.649 * GD)) * N / 1000
VFPlasC  <- 0.0466
VFPlasma <- VFPlasC * VFet
VFtis    <- (0.92 * VFet) - (VFLiver + VFPlasma)

# Rest of body (maternal)
vrestbody <- 0.84 * BW - (vliver + vlung + vkidney + vfat + vgonad + vmam + vskin + vplasma + VPlac + VFet + VAF)

#######################################################################
# Blood flows (pregnancy-adjusted)
#######################################################################

QCI  <- 24.56 - 0.1323 * GD     # Cardiac Index (L/h/kg)
QC1  <- QCI * BW
QC   <- QC1 * (1 - Htc)         # Plasma cardiac output

QC01 <- QCI0 * BW0
QC0  <- QC01 * (1 - Htc)        # Non-pregnant baseline

# Pregnancy-scaled fat & mammary
QFatI <- QFatC * QC0
QFat  <- QFatI * (VFat / VFatI)
QmamI <- QMamC * QC0
QMam  <- QmamI * (Vmam / VmamI)

# Fixed flows
QLiv  <- QLivC  * QC0
QKid  <- QKidC  * QC
QGon  <- QGonC  * QC
QLung <- QLungC * QC
QSkin <- QSkinC * QC

# Placental blood flow
Qdec1 <- Qdec2 <- Qcap <- QPla1 <- numeric(length(GD))
for (i in 1:length(GD)) {
  if      (GD[i] <= 6)  { QPla1[i] <- 1.0e-10; Qdec1[i] <- 0; Qdec2[i] <- 0; Qcap[i] <- 0 }
  else if (GD[i] <= 10) { Qdec1[i] <- 0.55*(GD[i]-6); Qdec2[i] <- 0; Qcap[i] <- 0 }
  else if (GD[i] <= 12) { Qdec1[i] <- 0; Qdec2[i] <- 2.2*exp(-0.23*(GD[i]-10)); Qcap[i] <- 0 }
  else                   { Qdec1[i] <- 0; Qdec2[i] <- 0; Qcap[i] <- (0.1207*(GD[i]-12))^4.36 }
}
Qdec  <- Qdec1 + Qdec2
QPla1 <- N * (0.02 * Qdec + Qcap) / 24
QPla  <- QPla1 * (1 - Htc)

# Fetal cardiac output & flows
QPla2  <- (N * (0.02 * Qdec + Qcap)) * (1 - Htc)
QEF    <- (QPla2 / (1 + 20000 * exp(-0.55 * GD))) / 24
QFLiv  <- 0.061 * QEF
QFTis  <- QEF - QFLiv

# Maternal rest-of-body flow
QTis <- QC - (QLiv + QLung + QKid + QFat + QGon + QMam + QSkin + QPla + QEF)

#######################################################################
# Partition coefficients (cyprodinil values retained)
#######################################################################

k_liver_plasma      <- 6.4
k_lung_plasma       <- 2.77
k_kidney_plasma     <- 5.8
k_fat_plasma        <- 1.7
k_gonad_plasma      <- 2.61
k_mam_plasma        <- 1.0
k_skin_plasma       <- 6.66
k_restbody_plasma   <- 0.07

# NEW: pregnancy-specific partition coefficients
k_placenta_plasma      <- 0.04
k_liverfetus_plasma    <- 6.4    # same as maternal liver (cyprodinil)
k_restbodyfetus_plasma <- 0.07   # same as maternal rest body (cyprodinil)

#######################################################################
# PK / absorption parameters
#######################################################################

kgutC   <- 1.0
kurineC <- 0.2
frac    <- 0.3
fu      <- 0.05
fu_fetal<- 0.05
Cl_hep  <- 1.6

# Placental transfer rate constants
FK_t1 <- 0.0025
FK_t2 <- 10.4
FK_t3 <- 0.2325
FK_t4 <- 10.4

#######################################################################
# Dosing
#######################################################################

anaus <- function(t, t0, t1) {
  (tanh(100*(t-t0)) - tanh(100*(t-t1))) / 2
}
#60000
multiple <- FALSE
case     <- factor(c("avg","high"))[1]
D.o      <- c(avg=60000, high=5)[case]   # ug  (60 mg/kg * 1000 g/kg * 1000 ug/mg ... adjust as needed)
dose.O   <- D.o
EoA.O    <- 1
n.O      <- ifelse(multiple, 3, 1)
uptake.O <- EoA.O * dose.O / n.O
period.O <- 3/60
koa      <- uptake.O / period.O
t0       <- ifelse(multiple, c(0,6,12) + rep((0:10)*24, each=n.O), 0)
t1       <- t0 + period.O
OD       <- data.frame(t0, t1)

#######################################################################
# Parameter vector
#######################################################################

para <- c(
  # Volumes
  vliver=vliver, vlung=vlung, vkidney=vkidney, vfat=vfat,
  vgonad=vgonad, vmam=vmam, vskin=vskin, vplasma=vplasma,
  vrestbody=vrestbody, VPlac=VPlac, VFLiv=VFLiver,
  VFPlasma=VFPlasma, VFtis=VFtis, vfet=VFet, VAF=VAF, BW=BW,
  # Flows
  QC=QC, QLiv=QLiv, QLung=QLung, QKid=QKid, QFat=QFat,
  QGon=QGon, QMam=QMam, QSkin=QSkin, QTis=QTis,
  QPla=QPla, QEF=QEF, QFLiv=QFLiv, QFTis=QFTis,
  # Partition coefficients
  k_liver_plasma=k_liver_plasma, k_lung_plasma=k_lung_plasma,
  k_kidney_plasma=k_kidney_plasma, k_fat_plasma=k_fat_plasma,
  k_gonad_plasma=k_gonad_plasma, k_mam_plasma=k_mam_plasma,
  k_skin_plasma=k_skin_plasma, k_restbody_plasma=k_restbody_plasma,
  k_placenta_plasma=k_placenta_plasma,
  k_liverfetus_plasma=k_liverfetus_plasma,
  k_restbodyfetus_plasma=k_restbodyfetus_plasma,
  # PK parameters
  kgutC=kgutC, kurineC=kurineC, frac=frac,
  fu=fu, fu_fetal=fu_fetal, Cl_hep=Cl_hep,
  # Placental transfer
  FK_t1=FK_t1, FK_t2=FK_t2, FK_t3=FK_t3, FK_t4=FK_t4,
  koa=koa
)

#######################################################################
# PBPK ODE model
#######################################################################

PBTKmod <- function(t, y, para) {
  with(as.list(c(y, para)), {
    
    ANAUS.O <- sum(apply(OD, 1, function(x) anaus(t, x[1], x[2])))
    Input   <- koa * ANAUS.O
    
    # Maternal concentrations
    cliver     <- Aliver    / vliver
    clung      <- Alung     / vlung
    ckidney    <- Akidney   / vkidney
    cfat       <- Afat      / vfat
    cgonad     <- Agonad    / vgonad
    cmam       <- Amam      / vmam
    cskin      <- Askin     / vskin
    crestbody  <- Arestbody / vrestbody
    cplasma    <- Aplasma   / vplasma
    cplacenta  <- Aplacenta / (VPlac + 1e-10)
    
    # Fetal concentrations
    cliver_fetus    <- Aliver_fetus    / (VFLiv    + 1e-33)
    crestbody_fetus <- Arestbody_fetus / (VFtis    + 1e-33)
    camnioticfluid  <- Aamniotic_fluid / (VAF      + 1e-33)
    cplasma_fetus   <- Aplasma_fetus   / (VFPlasma + 1e-7)
    
    # Scaled rate constants
    kgut   <- kgutC   
    kurine <- kurineC 
    Cl     <- Cl_hep  
    
    # Placental transfer coefficients
    K_t1 <- FK_t1 * (vfet^0.75)
    K_t2 <- FK_t2 * (vfet^0.75)
    K_t3 <- FK_t3 * (vfet^0.75)
    K_t4 <- FK_t4 * (vfet^0.75)
    
    # Maternal compartments
    dAgut        <- -kgut * Agut + Input * frac * BW
    dAliver      <- kgut * Agut + QLiv * (cplasma - cliver/k_liver_plasma) - Cl * cliver * fu
    dAliver_met  <- Cl * cliver * fu
    dAlung       <- QLung   * (cplasma - clung    / k_lung_plasma)
    dAkidney     <- QKid    * (cplasma - ckidney  / k_kidney_plasma) - kurine * Akidney
    dAfat        <- QFat    * (cplasma - cfat     / k_fat_plasma)
    dAgonad      <- QGon    * (cplasma - cgonad   / k_gonad_plasma)
    dAmam        <- QMam    * (cplasma - cmam     / k_mam_plasma)
    dAskin       <- QSkin   * (cplasma - cskin    / k_skin_plasma)
    dArestbody   <- QTis    * (cplasma - crestbody/ k_restbody_plasma)
    dAurine      <- kurine  * Akidney
    
    # Placenta
    dAplacenta <- QPla * (cplasma - cplacenta / k_placenta_plasma) -
      K_t1 * cplacenta / k_placenta_plasma +
      K_t2 * cplasma_fetus
    
    # Fetal compartments
    dAliver_fetus    <- QFLiv * (cplasma_fetus - cliver_fetus / k_liverfetus_plasma)
    dArestbody_fetus <- QFTis * (cplasma_fetus - crestbody_fetus / k_restbodyfetus_plasma) -
      K_t3 * crestbody_fetus + K_t4 * camnioticfluid
    dAamniotic_fluid <- K_t3 * crestbody_fetus - K_t4 * camnioticfluid
    dAplasma_fetus   <- QFLiv * (cliver_fetus / k_liverfetus_plasma) +
      QFTis * (crestbody_fetus / k_restbodyfetus_plasma) -
      QEF   * cplasma_fetus +
      K_t1  * (cplacenta / k_placenta_plasma) -
      K_t2  * cplasma_fetus
    
    # Maternal plasma
    dAplasma <- QLiv   * (cliver    / k_liver_plasma)    +
      QLung  * (clung     / k_lung_plasma)      +
      QKid   * (ckidney   / k_kidney_plasma)    +
      QFat   * (cfat      / k_fat_plasma)       +
      QGon   * (cgonad    / k_gonad_plasma)     +
      QMam   * (cmam      / k_mam_plasma)       +
      QSkin  * (cskin     / k_skin_plasma)      +
      QTis   * (crestbody / k_restbody_plasma)  +
      QPla   * (cplacenta / k_placenta_plasma)  -
      QC     * cplasma
    
    dydt <- c(dAgut, dAliver, dAliver_met, dAlung, dAkidney, dAfat,
              dAgonad, dAmam, dAskin, dArestbody, dAplasma, dAurine,
              dAplacenta, dAliver_fetus, dArestbody_fetus,
              dAamniotic_fluid, dAplasma_fetus)
    
    conc <- c(cplasma=cplasma, cliver=cliver, clung=clung,
              ckidney=ckidney, cfat=cfat, cgonad=cgonad,
              cmam=cmam, cskin=cskin, crestbody=crestbody,
              cplacenta=cplacenta, cplasma_fetus=cplasma_fetus,
              cliver_fetus=cliver_fetus, crestbody_fetus=crestbody_fetus)
    
    return(list(dydt, conc))
  })
}

#######################################################################
# Run & plot
#######################################################################

times <- seq(0, 24, 1)
v     <- ode(y=States, func=PBTKmod, times=times, parms=para, method="lsoda")
v1    <- data.frame(v)
max(v1$cplasma)



plot(v1$time, v1$cplasma,
     type="l", col="blue",
     main="Plasma Concentration vs Time\n(Dose: 60 mg/kg, GD19)",
     xlab="Time (h)", ylab="Cplasma (µg/L)")

lines(v1$time, v1$cplasma_fetus, col="red",  lty=2)

legend("topright",
       legend=c("Maternal plasma","Fetal plasma","Placenta"),
       col=c("blue","red","green"), lty=c(1,2,3))



# Cyprodinil MW = 225.29 g/mol  →  1 µM = 225.29 µg/L
MW <- 225.29

# Convert model output from µg/L to µM
v1$cplasma_uM        <- v1$cplasma        / MW
v1$cplasma_fetus_uM  <- v1$cplasma_fetus  / MW

# ── Observed data (extracted from figure) ──────────────────────────
obs_maternal  <- c(4.0, 8.0, 10.0)   # µM
obs_amniotic  <- c(0.7, 1.3)         # µM
obs_female    <- c(5.0, 10.0)        # µM
obs_male      <- c(5.0, 8.0)         # µM

# ── Plot ────────────────────────────────────────────────────────────
par(mar = c(5, 5, 4, 2))

ymax <- max(c(v1$cplasma_uM, v1$cplasma_fetus_uM,
              obs_maternal, obs_amniotic, obs_female, obs_male),
            na.rm = TRUE) * 1.3

plot(v1$time, v1$cplasma_uM,
     type = "l", col = "blue", lwd = 2,
     ylim = c(0, ymax),
     main = "Cyprodinil – Maternal & Fetal Plasma\n(Dose: 60 mg/kg, GD19)",
     xlab = "Time (h)", ylab = "Concentration (µM)")

#lines(v1$time, v1$cplasma_fetus_uM,  col = "red",    lwd = 2, lty = 2)

# Overlay observed points at t = 24 h (terminal sacrifice assumed)
t_obs <- 90/60
points(rep(t_obs, length(obs_maternal)), obs_maternal,
       pch = 16, col = "blue",       cex = 1.4)

#points(rep(t_obs, length(obs_male)),    obs_male,
  #     pch = 18, col = "orange",     cex = 1.6)

# Pink-bar means as horizontal dashes
segments(t_obs - 0.4, mean(obs_maternal), t_obs + 0.4, mean(obs_maternal),
         col = "blue",   lwd = 3)
#segments(t_obs - 0.4, mean(obs_male),     t_obs + 0.4, mean(obs_male),
 #        col = "orange", lwd = 3)

legend("topright",
       legend = c("Maternal plasma (model)", "Fetal plasma (model)",
                  "Obs: maternal blood",
                  "Obs: male foetus"),
       col    = c("blue","red","blue","orange"),
       lty    = c(1, 2,  NA, NA, NA, NA),
       pch    = c(NA, NA, NA, 16, 17, 15, 18),
       lwd    = 2, bty = "n", cex = 0.85)
