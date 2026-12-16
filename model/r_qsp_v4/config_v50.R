# ==================================================================================================
# DISEASE MODEL, CONFIGURATION 5.0 (candidate, NOT locked). Workflow step 5, option B.
# Sourced after harness_v4.R and proto_v42.R. Loads config_v45.R (pressure-dependent compliance), then
# proto_v50.R and disease_v50.R, and sets the identified values from their recorded runs:
#   reports/r_qsp_v4/v50_identify_split_pointer.json   eight parameters on eight drug-free observations
#   reports/r_qsp_v4/v50_sodium_pointer.json           volume drive to vasopressin (amiloride sodium)
# No study-drug datum is used anywhere in these values.
# ==================================================================================================

source("model/r_qsp_v4/config_v45.R"); source("model/r_qsp_v4/proto_v50.R"); source("model/r_qsp_v4/disease_v50.R")
V42_VERSION <- "5.0.0-candidate"
.d50 <- jsonlite::fromJSON(file.path(jsonlite::fromJSON("reports/r_qsp_v4/v50_identify_split_pointer.json")$run, "disease_v50.json"))
V50_KMODE <- .d50$mode; V50_TH <- unlist(.d50$theta)
V50_KVP <- jsonlite::fromJSON(file.path(jsonlite::fromJSON("reports/r_qsp_v4/v50_sodium_pointer.json")$run, "sodium_v50.json"))$k_vp_vol
cat(sprintf("config_v50 loaded: %s | %s | k_vp_vol %.3f\n", V42_VERSION, paste(sprintf("%s %.3g", names(V50_TH), V50_TH), collapse = ", "), V50_KVP))
