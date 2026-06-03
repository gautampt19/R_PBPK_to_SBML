#####pregnancy pbpk model
library(deSolve)
library(FME)
library(coda)
library(rootSolve)
# Generic PBPK model file for pregnant rats - Flutamide
#######################################################################

States = unlist(c(data.frame(
  Agut          = 0,   # amount of Flutamide gut
  Aliver        = 0,   # amount of Flutamide liver
  Aliver_met    = 0,   # flutamide metabolite
  Alung         = 0,   # amount of Flutamide in lung
  Akidney       = 0,   # amount of Flutamide in kidney
  Afat          = 0,   # amount of Flutamide fat
  Agonad        = 0,   # amount of Flutamide gonads
  Amam          = 0,   # amount of Flutamide mammary gland
  Askin         = 0,   # amount of Flutamide skin
  Arestbody     = 0,   # amount of Flutamide rest of body
  Aplasma       = 0,   # amount of Flutamide blood plasma
  Aurine        = 0,   # amount excreted in urine
  Aplacenta     = 0,   # amount in placenta
  Aliver_fetus  = 0,   # amount in fetal liver
  Arestbody_fetus = 0, # amount in fetal rest of body
  Aamniotic_fluid = 0, # amount in amniotic fluid
  Aplasma_fetus = 0    # amount in fetal plasma
)))

States

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Physiological parameters - Pregnant rat
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

GD = 20  # Gestational day

# Pre-pregnancy body weight
BW0 = 0.225  # kg (before gestation)

# Fractional organ volumes (of BW)
VLivC   = 0.035
VlungC  = 0.0064
VKidC   = 0.0084
VFatC   = 0.07       # initial (pre-pregnancy) fat fraction
VgonC   = 0.0089
VmamC   = 0.01
VskinC  = 0.16
VPlasC  = 0.0466

# Hematocrit
Htc = 0.46

# Fractional blood flows (of cardiac output)
QLivC   = 0.183
QLungC  = 0.1
QKidC   = 0.141
QFatC   = 0.07
QGonC   = 0.01
QMamC   = 0.002
QSkinC  = 0.1357
QCI0    = 24.56  # baseline cardiac index (L/h/kg), non-pregnant

# Fetal/litter constants
N       = 13      # number of fetuses
PupBW   = 4500    # pup birth weight (mg)
VfetD18 = 1051.74 # volume of one fetus on GD18 (mg)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Partition coefficients - Flutamide in rats
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

k_liver_plasma        = 3.91
k_lung_plasma         = 2.77
k_kidney_plasma       = 2.14
k_fat_plasma          = 13.06
k_gonad_plasma        = 2.61
k_mam_plasma          = 1.0
k_skin_plasma         = 6.66
k_restbody_plasma     = 0.07

# Pregnancy-specific partition coefficients
k_placenta_plasma     = 5.6    # fitted
k_liverfetus_plasma   = 3.91   # assumed same as maternal liver
k_restbodyfetus_plasma = 0.07  # assumed same as maternal rest body

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# PK / elimination parameters - Flutamide
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

kgutC   = 0.47
kurineC = 0.4
frac    = 2.99
frac_sc = 0.3
fu      = 0.164
Cl_hep  = 2.50
fu_fetal = 0.39   # fetal free fraction (placeholder)

# Placental transfer rate constants
FK_t1 = 0.2325   # mother plasma -> fetus (via placenta)
FK_t2 = 0.4      # fetus -> mother plasma
FK_t3 = 0.2325   # fetal tissue -> amniotic fluid
FK_t4 = 1.8      # amniotic fluid -> fetal tissue

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Time-dependent pregnancy physiology (functions of GD)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# --- Mammary gland volume (L) ---
VmamI <- VmamC * BW0
Vmam  <- if (GD < 3) VmamI else VmamI * (1.0 + 0.27 * GD)

# --- Fat volume (L), grows during pregnancy ---
VFatI <- VFatC * BW0
VFat  <- VFatI * (1.0 + 0.0165 * GD)

# --- Fetal volume per fetus (kg), O'Flaherty 1992 ---
VFet1 <- ifelse(GD < 11,
                ((0.1206 * GD)^4.53) / 1.0e6,
                ifelse(GD < 18,
                       ((1.5 * (GD - 10))^2.8) / 1.0e6,
                       (VfetD18 + ((PupBW - VfetD18) / 4) * (GD - 18)) / 1.0e6))
VFet <- VFet1 * N  # whole litter (kg)

# --- Amniotic fluid volume (L) ---
GD_table   <- c(0, 10, 11, 12, 13, 14, 15, 16, 18, 19, 20, 21)
VAFC_table <- c(0.0, 1.7e-5, 2.89e-5, 8.0e-5, 1.5e-4, 2.22e-4,
                3.3e-4, 5.14e-4, 6.11e-4, 5.2e-4, 3.5e-4, 1.9e-4)
VAFX <- approx(GD_table, VAFC_table, xout = GD, rule = 2)$y
VAF  <- VAFX * N  # whole litter (L)

# --- Placenta volume (L) ---
VPlac <- if (GD <= 6) {
  1.0e-10
} else if (GD <= 10) {
  (N * (8 * (GD - 6))) / 1.0e6
} else {
  (N * ((32 * exp(-0.23 * (GD - 10))) + (40 * (exp(0.28 * (GD - 10)) - 1)))) / 1.0e6
}

# --- Maternal body weight (kg), accounts for gravid uterus ---
BW <- BW0 + (VFat - VFatI) + (Vmam - VmamI)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Organ volumes derived from (potentially gravid) BW
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vliver    <- VLivC  * BW
vlung     <- VlungC * BW
vkidney   <- VKidC  * BW
vplasma   <- VPlasC * BW
vgonad    <- VgonC  * BW
vskin     <- VskinC * BW
vmam      <- Vmam
vfat      <- VFat
vrestbody <- 0.84 * BW - (vliver + vlung + vkidney + vfat + vgonad + vmam + vskin + vplasma + VPlac + VFet + VAF)

# --- Fetal sub-compartment volumes ---
VFLiver  <- 0.3152 * exp(-exp(11.49 - 0.649 * GD)) * N / 1000  # fetal liver (L)
VFPlasma <- 0.0466 * VFet                                        # fetal plasma (L)
VFtis    <- (0.92 * VFet) - (VFLiver + VFPlasma)                # fetal rest tissue (L)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Blood flow rates (L/h)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Cardiac output - changes with GD
QCI <- 24.56 - 0.1323 * GD   # cardiac index (L/h/kg), pregnant
QC1 <- QCI * BW
QC  <- QC1 * (1 - Htc)       # plasma flow (L/h)

# Non-pregnant baseline cardiac output (for fat/mammary scaling)
QC01 <- QCI0 * BW0
QC0  <- QC01 * (1 - Htc)

# Fat and mammary flows scale with their growing volumes
QFatI <- QFatC * QC0
QFat  <- QFatI * (VFat / VFatI)

QmamI <- QMamC * QC0
QMam  <- QmamI * (Vmam / VmamI)

# Other organ flows (proportional to pregnant QC)
QLiv  <- QLivC  * QC0   # liver receives portal + arterial; use non-pregnant base
QKid  <- QKidC  * QC
QGon  <- QGonC  * QC
QLung <- QLungC * QC
QSkin <- QSkinC * QC

# --- Placental blood flow (L/h plasma) ---
QPla_calc <- function(GD_val, N, Htc) {
  if (GD_val <= 6) {
    return(1.0e-10)
  } else if (GD_val <= 10) {
    Qdec <- 0.55 * (GD_val - 6); Qcap <- 0.0
  } else if (GD_val <= 12) {
    Qdec <- 2.2 * exp(-0.23 * (GD_val - 10)); Qcap <- 0.0
  } else {
    Qdec <- 0.0; Qcap <- (0.1207 * (GD_val - 12))^4.36
  }
  N * (0.02 * Qdec + Qcap) / 24 * (1 - Htc)
}
QPla <- QPla_calc(GD, N, Htc)

# --- Fetal cardiac output and sub-flows ---
Qdec_val <- if (GD <= 10) 0.55 * (GD - 6) else if (GD <= 12) 2.2 * exp(-0.23 * (GD - 10)) else 0.0
Qcap_val <- if (GD > 12) (0.1207 * (GD - 12))^4.36 else 0.0
QPla2 <- N * (0.02 * Qdec_val + Qcap_val) * (1 - Htc)  # L/day
QEF   <- (QPla2 / (1 + 20000 * exp(-0.55 * GD))) / 24  # L/h
QFLiv <- 0.061 * QEF                                    # fetal liver (61% of fetal CO)
QFTis <- QEF - QFLiv                                    # fetal rest of body

# --- Maternal rest-of-body flow (residual) ---
QTis <- QC - (QLiv + QLung + QKid + QFat + QGon + QMam + QSkin + QPla + QEF)

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Dosing Parameters
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

anaus <- function(t, t0, t1) {
  y <- (tanh(100 * (t - t0)) - tanh(100 * (t - t1))) / 2
  return(y)
}

# Oral dosing - single dose (as in original adult model)
multiple  <- FALSE
case      <- factor(c("avg", "high"))[1]
D.o       <- c(avg = 60000, high = 5)[case]  # micromole
dose.O    <- D.o
EoA.O     <- 1
n.O       <- ifelse(multiple == TRUE, 3, 1)
uptake.O  <- EoA.O * dose.O / n.O
period.O  <- 3 / 60                             # h
koa       <- uptake.O / period.O                # nmol/h
t0        <- ifelse(multiple == TRUE,
                    c(0, 6, 12) + rep((0:10) * 24, each = n.O),
                    0)
t1 <- t0 + period.O
OD <- data.frame(t0, t1)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Compile parameter vector
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

para <- c(
  # Maternal volumes
  vliver = vliver, vlung = vlung, vkidney = vkidney, vfat = vfat,
  vgonad = vgonad, vmam = vmam, vskin = vskin, vplasma = vplasma,
  vrestbody = vrestbody,
  # Pregnancy volumes
  VPlac = VPlac, vfet = VFet, VAF = VAF, BW = BW,
  # Fetal volumes
  VFLiv = VFLiver, VFPlasma = VFPlasma, VFtis = VFtis,
  # Maternal flows
  QC = QC, QLiv = QLiv, QLung = QLung, QKid = QKid,
  QFat = QFat, QGon = QGon, QMam = QMam, QSkin = QSkin,
  QTis = QTis, QPla = QPla,
  # Fetal flows
  QEF = QEF, QFLiv = QFLiv, QFTis = QFTis,
  # Maternal partition coefficients
  k_liver_plasma = k_liver_plasma, k_lung_plasma = k_lung_plasma,
  k_kidney_plasma = k_kidney_plasma, k_fat_plasma = k_fat_plasma,
  k_gonad_plasma = k_gonad_plasma, k_mam_plasma = k_mam_plasma,
  k_skin_plasma = k_skin_plasma, k_restbody_plasma = k_restbody_plasma,
  # Pregnancy partition coefficients
  k_placenta_plasma = k_placenta_plasma,
  k_liverfetus_plasma = k_liverfetus_plasma,
  k_restbodyfetus_plasma = k_restbodyfetus_plasma,
  # PK parameters
  kgutC = kgutC, kurineC = kurineC, frac = frac, frac_sc = frac_sc,
  fu = fu, fu_fetal = fu_fetal, Cl_hep = Cl_hep, koa = koa,
  # Placental transfer constants
  FK_t1 = FK_t1, FK_t2 = FK_t2, FK_t3 = FK_t3, FK_t4 = FK_t4
)

para

########################################################################
# PBPK model ODEs
########################################################################

PBTKmod <- function(t, y, para) {
  with(as.list(c(y, para)), {
    
    ANAUS.O <- sum(apply(OD, 1, function(x) anaus(t, x[1], x[2])))
    Input   <- koa * ANAUS.O                          # oral dosing rate
    
    # --- Maternal concentrations ---
    cliver    <- Aliver    / vliver
    clung     <- Alung     / vlung
    ckidney   <- Akidney   / vkidney
    cfat      <- Afat      / vfat
    cgonad    <- Agonad    / vgonad
    cmam      <- Amam      / vmam
    cskin     <- Askin     / vskin
    crestbody <- Arestbody / vrestbody
    cplasma   <- Aplasma   / vplasma
    cplacenta <- Aplacenta / (VPlac + 1.0e-10)
    
    # --- Fetal concentrations ---
    cliver_fetus    <- Aliver_fetus    / (VFLiv    + 1.0e-33)
    crestbody_fetus <- Arestbody_fetus / (VFtis    + 1.0e-33)
    camnioticfluid  <- Aamniotic_fluid / (VAF      + 1.0e-33)
    cplasma_fetus   <- Aplasma_fetus   / (VFPlasma + 1.0e-7)
    
    # --- Allometrically scaled clearances ---
    kgut   <- kgutC   * (BW^0.25)
    kurine <- kurineC * (BW^0.25)
    Cl     <- Cl_hep  * (BW^0.25)
    
    # --- Placental transfer scaling with fetal mass ---
    K_t1 <- FK_t1 * (vfet^0.75)   # mother plasma -> placenta -> fetus
    K_t2 <- FK_t2 * (vfet^0.75)   # fetus -> mother plasma
    K_t3 <- FK_t3 * (vfet^0.75)   # fetal tissue -> amniotic fluid
    K_t4 <- FK_t4 * (vfet^0.75)   # amniotic fluid -> fetal tissue
    
    # ---------------------------------------------------------------
    # Maternal compartments (unchanged from adult model structure)
    # ---------------------------------------------------------------
    dAgut      <- -kgut * Agut + Input * frac * BW
    dAliver    <- kgut * Agut + QLiv * (cplasma - cliver / k_liver_plasma) - Cl * cliver * fu
    dAliver_met <- Cl * cliver * fu
    
    dAlung     <- QLung * (cplasma - clung    / k_lung_plasma)
    dAkidney   <- QKid  * (cplasma - ckidney  / k_kidney_plasma) - kurine * Akidney
    dAfat      <- QFat  * (cplasma - cfat     / k_fat_plasma)
    dAgonad    <- QGon  * (cplasma - cgonad   / k_gonad_plasma)
    dAmam      <- QMam  * (cplasma - cmam     / k_mam_plasma)
    dAskin     <- QSkin * (cplasma - cskin    / k_skin_plasma)
    dArestbody <- QTis  * (cplasma - crestbody / k_restbody_plasma)
    dAurine    <- kurine * Akidney
    
    # ---------------------------------------------------------------
    # Placenta
    # ---------------------------------------------------------------
    dAplacenta <- QPla * (cplasma - cplacenta / k_placenta_plasma) -
      K_t1 * (cplacenta / k_placenta_plasma) +
      K_t2 * cplasma_fetus
    
    # ---------------------------------------------------------------
    # Fetal compartments
    # ---------------------------------------------------------------
    dAliver_fetus    <- QFLiv * (cplasma_fetus - cliver_fetus / k_liverfetus_plasma)
    
    dArestbody_fetus <- QFTis * (cplasma_fetus - crestbody_fetus / k_restbodyfetus_plasma) -
      K_t3 * crestbody_fetus +
      K_t4 * camnioticfluid
    
    dAamniotic_fluid <- K_t3 * crestbody_fetus - K_t4 * camnioticfluid
    
    dAplasma_fetus   <- QFLiv * (cliver_fetus    / k_liverfetus_plasma) +
      QFTis * (crestbody_fetus / k_restbodyfetus_plasma) -
      QEF   * cplasma_fetus +
      K_t1  * (cplacenta / k_placenta_plasma) -
      K_t2  * cplasma_fetus
    
    # ---------------------------------------------------------------
    # Maternal plasma (venous mixing)
    # ---------------------------------------------------------------
    dAplasma <- QLiv  * (cliver    / k_liver_plasma)   +
      QLung * (clung     / k_lung_plasma)    +
      QKid  * (ckidney   / k_kidney_plasma)  +
      QFat  * (cfat      / k_fat_plasma)     +
      QGon  * (cgonad    / k_gonad_plasma)   +
      QMam  * (cmam      / k_mam_plasma)     +
      QSkin * (cskin     / k_skin_plasma)    +
      QTis  * (crestbody / k_restbody_plasma) +
      QPla  * (cplacenta / k_placenta_plasma) -
      QC    * cplasma
    
    dydt <- c(dAgut, dAliver, dAliver_met, dAlung, dAkidney, dAfat,
              dAgonad, dAmam, dAskin, dArestbody, dAplasma, dAurine,
              dAplacenta, dAliver_fetus, dArestbody_fetus,
              dAamniotic_fluid, dAplasma_fetus)
    
    conc <- c(cplasma = cplasma, cliver = cliver, clung = clung,
              ckidney = ckidney, cfat = cfat, cgonad = cgonad,
              cmam = cmam, cskin = cskin, crestbody = crestbody,
              cplacenta = cplacenta, cplasma_fetus = cplasma_fetus,
              cliver_fetus = cliver_fetus, crestbody_fetus = crestbody_fetus)
    
    return(list(dydt, conc))
  })
}

times <- seq(0, 24, 1)

v <- ode(y = States, func = PBTKmod, times = times, parms = para,
         method = "lsoda", rtol = 1e-4, atol = 1e-6)
head(v)
v1 <- data.frame(v)

plot(v1$time,v1$cplasma, type="l")

#blood to plasma ratio assumed 1 for vinclozolin
# Vinclozolin - Maternal blood concentrations (µM)

maternal_blood_M1 <- c(4, 5, 5, 6, 6, 7, 8, 9, 10)
maternal_blood_M2 <- c(1, 1.5, 2, 3, 4, 5)

MW_vinclozolin <- 286.11  # g/mol

# Conversion: ng/mL / MW → µM
cplasma_uM <- v1$cplasma / MW_vinclozolin

# --- Time points for observed data (FILL THESE IN) ---
time_M1 <- c(1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5,1.5)  # 9 time points
time_M2 <- c(1.5,1.5,1.5,1.5,1.5,1.5)  # 6 time points

# --- Plot ---
ylim_range <- range(c(cplasma_uM, maternal_blood_M1, maternal_blood_M2), na.rm = TRUE)

plot(v1$time, cplasma_uM,
     type = "l", lwd = 2, col = "steelblue",
     xlab = "Time (h)", ylab = "Plasma Concentration (µM)",
     main = "Vinclozolin - Maternal Plasma",
     ylim = ylim_range)

points(time_M1, maternal_blood_M1, pch = 16, col = "tomato",    cex = 1.2)
points(time_M2, maternal_blood_M2, pch = 17, col = "darkorange", cex = 1.2)

legend("topright",
       legend = c("Simulated (PBPK)", "Observed M1", "Observed M2"),
       col    = c("steelblue", "tomato", "darkorange"),
       lty    = c(1, NA, NA),
       pch    = c(NA, 16, 17),
       lwd    = c(2, NA, NA))
