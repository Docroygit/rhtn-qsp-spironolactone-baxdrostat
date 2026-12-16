# test only: draw-level potassium error one-sided (exponential, same SD 0.279 as D4-24) against the symmetric D4-24 form. Nothing is fitted.
P <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_baseline.csv"); AR <- read.csv("runs/r_qsp_v4/20261112_v80_pool_merged/pool_arms.csv"); P <- P[order(P$id), ]
arm <- function(n) { a <- AR[AR$arm == n, ]; as.matrix(a[match(P$id, a$id), paste0("K", c(7, 14, 28, 56, 84))]) }
P$off <- P$SBP0 + P$wce + P$e_off; P$ab <- P$SBP0 + P$e_abpm; P$off0 <- P$SBP0 + P$wce
vis <- function(n) rnorm(n, 0, .186) + rbinom(n, 1, .11)*rexp(n, 1/.32)
dr <- list(symmetric = function(n) rnorm(n, 0, .279), `one-sided` = function(n) rexp(n, 1/.279)); bias <- c(symmetric = 0.035, `one-sided` = 0.035 + 0.279)
mt <- function(el, tg) { i <- which(el); X <- sapply(names(tg), function(k) (P[[k]][i] - tg[[k]])/sd(P[[k]][i])); f <- function(l) log(mean(exp(X %*% l)))
  o <- optim(rep(0, ncol(X)), f, method = "BFGS"); e <- as.numeric(exp(X %*% o$par)); w <- rep(0, nrow(P)); w[i] <- e/sum(e); w }
ev <- function(TK, w, D, R = 300) { n <- nrow(TK); v <- ncol(TK); wm <- function(x) sum(x*w); r <- replicate(R, { dl <- matrix(vis(n*v), n); k1 <- TK + dl + D(n*v); k2 <- TK + dl + D(n*v)
  c(wm(rowSums(k1 > 5.5) > 0), wm(rowSums(k1 > 6) > 0), wm(rowSums(k1 > 6 & k2 > 6) > 0), wm(rowSums(k1 > 6.5) > 0), wm(rowSums(k1 < 3.5) > 0)) }); 100*rowMeans(r) }
cat("OBSERVED  BaxHTN 2 mg: >5.5 11.1 [7.6-15.6] | >6.0 3.0 [1.3-5.9] | confirmed 1.1 | >6.5 0.4 [0.0-2.1] | <3.5 1.2 [0.2-3.5]\n")
cat("OBSERVED  Bax24 2 mg:  >5.5 12.1 [6.6-19.9] | >6.0 4.6 [1.5-10.5] | confirmed 2.8 [0.6-7.9] | >6.5 0.9 [0.0-5.1] | <3.5 1.9 [0.2-6.8]; placebo <3.5 10.6 [5.4-18.1], >5.5 2.8\n\n")
for (nm in names(dr)) { set.seed(7); D <- dr[[nm]]; scr <- P$K0 + vis(nrow(P)) + D(nrow(P)); b <- bias[[nm]]
  TR <- list(BaxHTN = list(el = P$off >= 140 & P$off < 170 & scr >= 3.5 & scr < 5 & P$eGFR0 >= 45, tg = list(off0 = 149.1, K0 = 4.20 - b, eGFR0 = 85, bb = 0.34)),
             Bax24 = list(el = P$off >= 140 & P$off <= 170 & P$ab >= 130 & scr >= 3.5 & scr < 5 & P$eGFR0 >= 45, tg = list(SBP0 = 140.5, K0 = 4.14 - b, eGFR0 = 86.3, bb = 0.45)))
  for (t in names(TR)) { w <- mt(TR[[t]]$el, TR[[t]]$tg); i <- w > 0; ww <- w[i]; e2 <- ev(arm("bx2")[i, ], ww, D); e0 <- ev(matrix(P$K0[i], sum(i), 5), ww, D)
    cat(sprintf("%-9s %-6s | eligible %3d, ESS %3.0f, true K %.2f | 2 mg: >5.5 %4.1f | >6.0 %4.1f | confirmed %4.1f | >6.5 %3.1f | <3.5 %4.1f || no drug: <3.5 %4.1f, >5.5 %4.1f\n", nm, t, sum(i), 1/sum(ww^2), sum(ww*P$K0[i]), e2[1], e2[2], e2[3], e2[4], e2[5], e0[5], e0[1])) } }
