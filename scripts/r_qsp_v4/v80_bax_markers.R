P <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_baseline.csv"); AR <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_arms.csv"); P <- P[order(P$id), ]
g <- function(arm, col) { a <- AR[AR$arm == arm, ]; a[[col]][match(P$id, a$id)] }
P$off <- P$SBP0 + P$wce + P$e_off; P$ab <- P$SBP0 + P$e_abpm; P$off0 <- P$SBP0 + P$wce
mt <- function(el, tg) { i <- which(el); X <- sapply(names(tg), function(k) (P[[k]][i] - tg[[k]])/sd(P[[k]][i])); f <- function(l) log(mean(exp(X %*% l)))
  o <- optim(rep(0, ncol(X)), f, method = "BFGS"); e <- as.numeric(exp(X %*% o$par)); w <- rep(0, nrow(P)); w[i] <- e/sum(e); w }
wq <- function(x, w, p = .5) { o <- order(x); x[o][which(cumsum(w[o])/sum(w) >= p)[1]] }
TR <- list(BrigHTN = list(w = mt(P$off >= 130 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 45, list(off0 = 148, K0 = 4.10, eGFR0 = 83.6, bb = 0.58)), arms = c("bx05", "bx1", "bx2")),
  BaxHTN = list(w = mt(P$off >= 140 & P$off < 170 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 45, list(off0 = 149.1, eGFR0 = 85, bb = 0.34)), arms = c("bx1", "bx2")),
  Bax24 = list(w = mt(P$off >= 140 & P$off <= 170 & P$ab >= 130 & P$K_scr >= 3.5 & P$K_scr < 5 & P$eGFR0 >= 45, list(SBP0 = 140.5, K0 = 4.11, eGFR0 = 86.3, bb = 0.45)), arms = "bx2"))
for (t in names(TR)) { w <- TR[[t]]$w; cat(sprintf("%s: baseline aldosterone median %.0f pmol/L (%.1f ng/dL), renin median %.2f of normal\n", t, wq(P$aldo0, w), wq(P$aldo0, w)/27.74, wq(P$renin0, w)/21))
  for (a in TR[[t]]$arms) { al <- g(a, "w12.aldo"); rn <- 1.67*g(a, "w12.renin")
    cat(sprintf("  %-5s K %+.2f | Na %+.2f | aldosterone: median change %+.0f pmol/L (%+.1f ng/dL), mean change %+.0f pmol/L, median %% %+.0f | renin: median fold %.2f, median change %+.2f of normal, mean fold-of-means %.2f | eGFR %+.1f\n", a,
      sum(w*(g(a, "w12.K") - P$K0)), sum(w*(g(a, "w12.Na") - P$Na0)), wq(al - P$aldo0, w), wq(al - P$aldo0, w)/27.74, sum(w*(al - P$aldo0)), 100*(wq(al/P$aldo0, w) - 1),
      wq(rn/P$renin0, w), wq((rn - P$renin0)/21, w), sum(w*rn)/sum(w*P$renin0), sum(w*(g(a, "w12.GFR") - P$eGFR0)))) } }
