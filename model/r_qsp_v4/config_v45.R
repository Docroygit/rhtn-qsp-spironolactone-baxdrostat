# ==================================================================================================
# CONFIGURATION 4.5 (candidate, NOT locked). Sourced INSTEAD of config_v43.R (it sources that file first).
#
# One structural addition to 4.3: pulse pressure is carried by pressure-dependent arterial compliance
# [V4-20] (model/r_qsp_v4/proto_v45.R), which replaces the sodium-intake stiffness arm (eNaCmp = 0).
# Identification run: runs/r_qsp_v4/20261111T140940_v45_identify. No drug datum and no amiloride datum used.
#   eP_cmp 1.043 and salt slope 4.555 from the two salt pressures (Pimenta 2009); Kp_CO kept at 0.397;
#   eF_distal 1.587 (Young, total exponent 0.76); lever 0.386 by the 4.3 adrenalectomy rule.
# ==================================================================================================

source("model/r_qsp_v4/config_v43.R"); source("model/r_qsp_v4/proto_v45.R")
V42_VERSION <- "4.5.0-candidate"
V42_CFG[c("eF_distal", "aldo_CD_scale", "pn_slope_multiplier")] <- c(1.587, 0.386, 4.555)
V42_CFG <- c(V42_CFG, eNaCmp = 0, eP_cmp = 1.043, P_cmp_ref = 100)
cat("config_v45 loaded:", V42_VERSION, "\n")
