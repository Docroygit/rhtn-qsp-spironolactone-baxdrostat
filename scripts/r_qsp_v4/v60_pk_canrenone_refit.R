# ==================================================================================================
# WORKFLOW STEP 6a, repair: the canrenone kernel failed the day-1 profile check (6 of 10 inside 1 SD;
# peak 157 against 134 observed; accumulation 1.24). Its steady-state peak (181) and half-life (16.5 h)
# were right, so the fault is the split between the fast and slow phases.
# Re-fitted here: absorption rate, fast-phase rate, slow-phase fraction and scale; slow-phase rate fixed at
# ln 2 / 16.5 h. Data: the ten Gardiner 1989 day-1 concentrations (weights 1/SD^2, SD floor 7 ng/mL), the
# day-15 peak 181 ng/mL and the time of peak 4.3 h. Pharmacokinetics only.
#
#   Rscript --vanilla scripts/r_qsp_v4/v60_pk_canrenone_refit.R
# ==================================================================================================

setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages({ library(rxode2); library(jsonlite) })
source("model/r_qsp_v3/model_v3.R"); source("model/r_qsp_v3/parameters_v3.R")
source("scripts/r_qsp_v3/common.R"); source("model/r_qsp_v4/structure_v4.R")
source("model/r_qsp_v4/harness_v4.R"); source("model/r_qsp_v4/proto_v42.R")
source("model/r_qsp_v4/config_v50.R")

H <- v4h_init("v60_pk_canrenone_refit", seed = 20261111, cfg_override = V42_CFG, note = "step 6a repair: canrenone kernel re-fitted to the Gardiner day-1 profile")
A <- v4h_anchors(H); hv <- v50_healthy(H, A, V50_TH); N <- hv$N
G <- read.csv("Evidence/Gardiner1989_spiro_PK.csv"); g <- G[G$Drug == "canrenone" & G$Day == 1, ]; sdv <- pmax(g$SD, 7)
ev1 <- v3_regimen("spiro", data.frame(day = 0, dose = 100), 1) |> et(time = seq(0, 1440, by = 10))
ev15 <- v3_regimen("spiro", data.frame(day = 0, dose = 100), 15) |> et(time = c(0, seq(14*1440, 15*1440, by = 10)))
y0 <- N$b$state; y0[grep("^cum_", names(y0))] <- 0
sim <- function(x) { p <- N$p; p[c("ka_cn", "alpha_cn", "f_cn", "gain_cn")] <- exp(x); p[["f_cn"]] <- plogis(x[3])
  a <- v3_solve(v4h_model(), p, y0, ev1, rtol = V4H_RTOL_WORK, method = V4H_METHOD); b <- v3_solve(v4h_model(), p, y0, ev15, rtol = V4H_RTOL_WORK, method = V4H_METHOD)
  b <- b[b$time >= 14*1440, ]
  list(m = approx(a$time, a$C_cn, xout = g$Time_min)$y, pk15 = max(b$C_cn), tmax = a$time[which.max(a$C_cn)]/60, pk1 = max(a$C_cn), p = p[c("ka_cn", "alpha_cn", "beta_cn", "f_cn", "gain_cn")],
       acc = sum(b$C_cn)/sum(a$C_cn[a$time <= 1430])) }
obj <- function(x) { s <- tryCatch(sim(x), error = function(e) NULL); if (is.null(s) || any(!is.finite(s$m))) return(1e9)
  sum(((s$m - g$Conc_ng_ml)/sdv)^2) + ((s$pk15 - 181)/9)^2 + ((s$tmax - 4.3)/0.5)^2 }
x0 <- c(log(N$p[["ka_cn"]]), log(N$p[["alpha_cn"]]), qlogis(N$p[["f_cn"]]), log(N$p[["gain_cn"]]))
s0 <- sim(x0); cat(sprintf("\nbefore: objective %.2f | day-1 peak %.0f at %.1f h | day-15 peak %.0f | accumulation %.2f\n", obj(x0), s0$pk1, s0$tmax, s0$pk15, s0$acc))
f <- optim(x0, obj, method = "Nelder-Mead", control = list(maxit = 400, reltol = 1e-7)); s <- sim(f$par)
cat(sprintf("after:  objective %.2f | day-1 peak %.0f at %.1f h | day-15 peak %.0f | accumulation %.2f\n", f$value, s$pk1, s$tmax, s$pk15, s$acc))
cat(sprintf("  time h   %s\n  observed %s\n  SD       %s\n  model    %s\n", paste(sprintf("%5.1f", g$Time_min/60), collapse = " "), paste(sprintf("%5.0f", g$Conc_ng_ml), collapse = " "),
            paste(sprintf("%5.0f", g$SD), collapse = " "), paste(sprintf("%5.0f", s$m), collapse = " ")))
cat(sprintf("  inside mean +/- 1 SD (floor 1): %d of %d\n", sum(abs(s$m - g$Conc_ng_ml) <= pmax(g$SD, 1)), nrow(g)))
cat(sprintf("  kernel: ka %.4f, alpha %.4f, beta %.5f (fixed), f %.5f, gain %.3f per hour\n", s$p[["ka_cn"]], s$p[["alpha_cn"]], s$p[["beta_cn"]], s$p[["f_cn"]], s$p[["gain_cn"]]))
v4h_save(H, as.list(s$p), "canrenone_kernel.json")
v4h_finish(H, list(before = list(obj = obj(x0), pk1 = s0$pk1, pk15 = s0$pk15, acc = s0$acc), after = list(obj = f$value, pk1 = s$pk1, tmax = s$tmax, pk15 = s$pk15, acc = s$acc), kernel = as.list(s$p)))
cat("\ndone\n")
