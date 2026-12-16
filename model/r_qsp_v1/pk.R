# All rates per hour. Apparent positive dose-equivalent modes, not drug mass.
pk_kernel <- function(t,ka,k) {
 delta <- ka-k
 if(abs(delta)<1e-5) return(ka^2*t^2/2*exp(-ka*t))
 pmax(0,ka^2/delta^2*(exp(-k*t)-exp(-ka*t)*(1+delta*t)))
}
pk_curve <- function(t,dose,p,days=20) {
 ans <- rep(0,length(t))
 for(j in 0:(days-1)) {tt<-t+24*j;ans<-ans+dose*p$gain*((1-p$f)*pk_kernel(tt,p$ka,p$alpha)+p$f*pk_kernel(tt,p$ka,p$beta))}
 ans
}
pk_metrics <- function(dose,p) {
 grid <- seq(0,24,length.out=241);cc <- pk_curve(grid,dose,p);j<-which.max(cc)
 peak <- optimize(function(t)-pk_curve(t,dose,p),c(max(0,grid[j]-.2),min(24,grid[j]+.2)))
 c(Cmax=-peak$objective,Ctrough=pk_curve(24,dose,p),Tmax=peak$minimum,AUC=dose*p$gain*((1-p$f)/p$alpha+p$f/p$beta))
}
pk_states <- unlist(lapply(c('spiro','canrenone','TMS','HTMS','bax'),function(n) paste(n,c('D1','D2','F','S'),sep='_')))
pk_rhs <- function(y,pk) {
 d<-setNames(rep(0,length(pk_states)),pk_states);conc<-c()
 for(n in names(pk)) {p<-pk[[n]];v<-y[paste(n,c('D1','D2','F','S'),sep='_')];ka<-p$ka/60
  d[names(v)]<-c(-ka*v[1],ka*(v[1]-v[2]),(1-p$f)*ka*v[2]-p$alpha/60*v[3],p$f*ka*v[2]-p$beta/60*v[4]);conc[n]<-p$gain*sum(v[3:4])}
 list(d=d,C=conc)
}
