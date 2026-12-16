# ==================================================================================================
# STEP 9 CHECK: correlations among baseline characteristics of the virtual population (13 Nov 2026).
# Question (investigator, 13 Nov): would a copula be needed? Inputs are sampled independently (only pulse pressure is tied to
# systolic pressure); the measured characteristics are predicted by the physiology. This script reports the correlations that
# EMERGE, for comparison with published values. No new simulation: it reads the step 9 pool and re-uses the populations of
# v90_analysis.R (same entry rules, same weights, same seed for the single-sample noise of aldosterone and renin).
# PAIRS FIXED BEFORE THE NUMBERS WERE SEEN (header written first):
#   urinary sodium - urinary potassium | aldosterone - renin | aldosterone - potassium | renin - potassium
#   aldosterone - systolic | renin - systolic | urinary sodium - aldosterone | urinary sodium - renin | urinary potassium - aldosterone
#   eGFR - systolic | eGFR - potassium | beta-blocker - renin | urinary sodium - systolic | urinary potassium - potassium
# Hormones on the log scale; "measured" = with single-sample noise (P11) or screening noise; weighted Pearson correlation.
#   Rscript --vanilla scripts/r_qsp_v4/v90_correlations.R
# ==================================================================================================
setwd(Sys.getenv("RHTN_ROOT", getwd()))
suppressPackageStartupMessages(library(jsonlite))
OUT <- file.path("runs/r_qsp_v4", paste0(format(Sys.time(), "%Y%m%dT%H%M%S"), "_v90_correlations")); dir.create(OUT, recursive = TRUE)
pf <- Sys.glob("reports/r_qsp_v4/v90_pool_c*_pointer.json"); PL <- list(); AL <- list()
for (f in pf) { k <- as.integer(sub(".*_c([0-9]+)_pointer.json", "\\1", f)); r <- fromJSON(f)$run; if (!file.exists(file.path(r, "pool_arms.csv"))) next
  p <- read.csv(file.path(r, "pool_baseline.csv")); a <- read.csv(file.path(r, "pool_arms.csv")); p$id <- p$id + 10000*k; a$id <- a$id + 10000*k; PL[[f]] <- p; AL[[f]] <- a }
P <- do.call(rbind, PL); AR <- do.call(rbind, AL); ARMS <- c("sp25", "sp50", "bx1", "bx2", "sp25t50", "bx1t2")
ok <- as.integer(names(which(table(AR$id[AR$arm %in% ARMS]) == length(ARMS)))); P <- P[P$id %in% ok, ]; P <- P[order(P$id), ]; N <- nrow(P)
set.seed(20261114)
P$off_scr <- P$SBP0 + P$wce + P$e_off; P$home_scr <- P$SBP0 + P$home + P$e_home; P$abpm_scr <- P$SBP0 + P$e_abpm
P$aldo_m <- P$aldo0*exp(rnorm(N, 0, 0.29)); P$renin_m <- P$renin0*exp(rnorm(N, 0, 0.39))
match_pop <- function(el, mu, sg = list()) { i <- which(el); X <- cbind(sapply(names(mu), function(k) (P[[k]][i] - mu[[k]])/sd(P[[k]][i])),
    if (length(sg)) sapply(names(sg), function(k) ((P[[k]][i] - mu[[k]])^2 - sg[[k]]^2)/sd(P[[k]][i])^2))
  f <- function(l) log(mean(exp(X %*% l))); gr <- function(l) { e <- as.numeric(exp(X %*% l)); colSums(X*e)/sum(e) }
  o <- optim(rep(0, ncol(X)), f, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-13)); e <- as.numeric(exp(X %*% o$par)); w <- rep(0, N); w[i] <- e/sum(e); w }
kok <- function(lo, hi) P$K_scr >= lo & P$K_scr < hi
MA <- match_pop(P$off_scr >= 140 & P$home_scr >= 130 & kok(3.5, 5.4) & P$eGFR0 >= 45 & P$bb == 0, list(home_scr = 147.6, K_scr = 4.1, eGFR0 = 91.1), list(home_scr = 13.2, K_scr = 0.5))
MB <- match_pop(P$off_scr >= 140 & P$off_scr <= 170 & P$abpm_scr >= 130 & kok(3.5, 5.0) & P$eGFR0 >= 45, list(abpm_scr = 140.5, K_scr = 4.14, eGFR0 = 86.3, bb = 0.45), list(abpm_scr = 8.4, K_scr = 0.42))
POP <- list(pool = rep(1/N, N), A = MA, B = MB, C = (MA + MB)/2)
V <- data.frame(uNa = P$na, uK = P$kin, aldo = log(P$aldo_m), renin = log(P$renin_m), K = P$K_scr, SBP = P$SBP0, office = P$off_scr, eGFR = P$eGFR0, bb = P$bb,
                aldo_true = log(P$aldo0), renin_true = log(P$renin0), K_true = P$K0)
wcor <- function(x, y, w) { w <- w/sum(w); mx <- sum(w*x); my <- sum(w*y); sum(w*(x - mx)*(y - my))/sqrt(sum(w*(x - mx)^2)*sum(w*(y - my)^2)) }
PAIRS <- list(c("uNa", "uK"), c("aldo", "renin"), c("aldo", "K"), c("renin", "K"), c("aldo", "SBP"), c("renin", "SBP"), c("uNa", "aldo"), c("uNa", "renin"), c("uK", "aldo"),
              c("eGFR", "SBP"), c("eGFR", "K"), c("bb", "renin"), c("uNa", "SBP"), c("uK", "K"),
              c("aldo_true", "renin_true"), c("aldo_true", "K_true"), c("renin_true", "K_true"), c("aldo", "office"), c("renin", "office"))
R <- do.call(rbind, lapply(PAIRS, function(p) data.frame(x = p[1], y = p[2], t(sapply(POP, function(w) round(wcor(V[[p[1]]], V[[p[2]]], w), 3))))))
cat(sprintf("pool %d patients; effective sizes A %.0f, B %.0f, C %.0f\n", N, 1/sum(MA^2), 1/sum(MB^2), 1/sum(POP$C^2)))
cat("weighted Pearson correlation (hormones on the log scale; _true = without measurement noise)\n"); print(R, row.names = FALSE)
write.csv(R, file.path(OUT, "baseline_correlations.csv"), row.names = FALSE)
cat("written:", OUT, "\n")

# ==================================================================================================
# 2. SENSITIVITY (written after section 1 was seen; post hoc, never the main analysis).
# Section 1 found aldosterone against renin at about -0.54 (log scale, measured); PATHWAY-2 substudy reports no linear
# correlation (r2 0.0026, slope -0.019, 126 patients; r about -0.05). Test WITHOUT new simulation: re-weight each population so
# that the correlation equals -0.05 while the means and spreads of log aldosterone and log renin and all the original
# matching targets are kept; then compare the step 9 results under both sets of weights.
# ==================================================================================================
g <- function(arm, col) { a <- AR[AR$arm == arm, ]; a[[col]][match(P$id, a$id)] }
la <- log10(P$aldo_m); lr <- log10(P$renin_m); arr <- la - lr
dS <- sapply(c("sp25", "sp50", "bx1", "bx2"), function(a) g(a, "w12.S24") - P$SBP0); dK <- sapply(c("sp25", "sp50", "bx1", "bx2"), function(a) g(a, "w12.K") - P$K0)
wm <- function(x, w) sum(x*w)/sum(w); wq <- function(x, w, p) { o <- order(x); cw <- cumsum(w[o])/sum(w); sapply(p, function(q) x[o][which(cw >= q)[1]]) }
wslope <- function(y, x, w) { w <- w/sum(w); mx <- sum(w*x); sum(w*(x - mx)*(y - sum(w*y)))/sum(w*(x - mx)^2) }
rew <- function(w0, rho) { i <- which(w0 > 0); b <- w0[i]/sum(w0[i]); s <- function(x) (x - sum(b*x))/sqrt(sum(b*(x - sum(b*x))^2)); a <- s(la[i]); r <- s(lr[i])
  X <- cbind(a, r, a^2 - 1, r^2 - 1, a*r - rho, s(P$SBP0[i]), s(P$K_scr[i]), s(P$eGFR0[i]), s(P$SBP0[i])^2 - 1, s(P$K_scr[i])^2 - 1, P$bb[i] - sum(b*P$bb[i]))
  X <- X[, apply(X, 2, function(z) sum(b*z^2) > 1e-12), drop = FALSE]
  f <- function(l) log(sum(b*exp(X %*% l))); gr <- function(l) { e <- b*as.numeric(exp(X %*% l)); colSums(X*e)/sum(e) }
  o <- optim(rep(0, ncol(X)), f, gr, method = "BFGS", control = list(maxit = 2000, reltol = 1e-13)); e <- b*as.numeric(exp(X %*% o$par)); w <- rep(0, N); w[i] <- e/sum(e); w }
rep1 <- function(nm, w) { t3 <- wq(lr, w, c(1/3, 2/3)); lo <- w*(lr <= t3[1]); hi <- w*(lr > t3[2]); a3 <- wq(arr, w, c(1/3, 2/3)); alo <- w*(arr <= a3[1]); ahi <- w*(arr > a3[2])
  data.frame(weights = nm, ess = round(1/sum(w^2)), r_aldo_renin = round(wcor(la, lr, w), 3), sp25 = wm(dS[, "sp25"], w), sp50 = wm(dS[, "sp50"], w), bx1 = wm(dS[, "bx1"], w), bx2 = wm(dS[, "bx2"], w),
    bx2_minus_sp50 = wm(dS[, "bx2"] - dS[, "sp50"], w), bx1_minus_sp25 = wm(dS[, "bx1"] - dS[, "sp25"], w), K_sp50 = wm(dK[, "sp50"], w), K_bx2 = wm(dK[, "bx2"], w),
    sp50_lowrenin_minus_high = wm(dS[, "sp50"], lo) - wm(dS[, "sp50"], hi), bx2_lowrenin_minus_high = wm(dS[, "bx2"], lo) - wm(dS[, "bx2"], hi),
    sp50_higharr_minus_low = wm(dS[, "sp50"], ahi) - wm(dS[, "sp50"], alo), bx2_higharr_minus_low = wm(dS[, "bx2"], ahi) - wm(dS[, "bx2"], alo),
    diff_lowrenin = wm(dS[, "bx2"] - dS[, "sp50"], lo), diff_highrenin = wm(dS[, "bx2"] - dS[, "sp50"], hi), Kbx2_lowrenin = wm(dK[, "bx2"], lo), Kbx2_highrenin = wm(dK[, "bx2"], hi),
    slope_renin = wslope(dS[, "sp50"], lr, w), slope_aldo = wslope(dS[, "sp50"], la, w), slope_arr = wslope(dS[, "sp50"], arr, w)) }
WA <- rew(MA, -0.05); WB <- rew(MB, -0.05)
S <- rbind(rep1("A original", MA), rep1("A r=-0.05", WA), rep1("B original", MB), rep1("B r=-0.05", WB), rep1("C original", (MA + MB)/2), rep1("C r=-0.05", (WA + WB)/2))
cat("\n=== 2. step 9 results under weights that remove the aldosterone-renin correlation (post hoc sensitivity) ===\n"); print(t(format(S, digits = 3)), quote = FALSE)
cat("  observed slopes of the spironolactone response (PATHWAY-2 substudy, home pressure): renin +6.86 [3.5, 10.2]; aldosterone -9.85 [-19.1, -0.6]; ratio -6.87 [-9.9, -3.8]\n")
write.csv(S, file.path(OUT, "reweight_sensitivity.csv"), row.names = FALSE)
