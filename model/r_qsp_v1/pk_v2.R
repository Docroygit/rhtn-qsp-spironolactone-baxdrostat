source('model/r_qsp_v1/pk.R')
pk_curve <- function(t,dose,p,days=20) {
 lag<-if(is.null(p$lag)) 0 else p$lag;ans<-rep(0,length(t))
 for(j in 0:(days-1)) {tt<-t+24*j-lag;ok<-tt>=0;tt<-pmax(tt,0);ans<-ans+ok*dose*p$gain*((1-p$f)*pk_kernel(tt,p$ka,p$alpha)+p$f*pk_kernel(tt,p$ka,p$beta))}
 ans
}
