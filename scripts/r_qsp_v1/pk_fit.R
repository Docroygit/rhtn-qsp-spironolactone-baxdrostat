# Pharmacokinetic kernels of spironolactone, its three metabolites and baxdrostat.
# Standalone form of the two original fitting steps (pk.R, then pk_refine.R): the fitting code is unchanged, only the
# run-recording layer of the early project infrastructure is replaced by two plain file writes.
#   step 1  each spironolactone moiety: absorption rate and slow fraction from the reported peak and time of peak
#           (terminal half-life and exposure fixed to the reported values); baxdrostat: four parameters from the
#           phase 1 peak, trough, exposure and time of peak at each dose
#   step 2  spironolactone parent re-fitted with an absorption lag (absorption rate fixed at 2 per hour)
# Inputs:  parameters/r_qsp_v1/spiro_PK.csv, parameters/r_qsp_v1/bax_PK.csv
# Output:  runs/r_qsp_v1/20261023T173957_pk_refine/PK_parameters.json (the path the model reads)
#   Rscript --vanilla scripts/r_qsp_v1/pk_fit.R
options(stringsAsFactors = FALSE)
library(jsonlite)
OUT <- 'runs/r_qsp_v1/20261023T173957_pk_refine'
if (file.exists(file.path(OUT, 'PK_parameters.json'))) stop('Refusing overwrite: ', OUT)

# ---- step 1 (pk.R) -----------------------------------------------------------------------------
source('model/r_qsp_v1/pk.R')
sp<-read.csv('parameters/r_qsp_v1/spiro_PK.csv');bx<-read.csv('parameters/r_qsp_v1/bax_PK.csv');fits<-list()
for(i in seq_len(nrow(sp))) {
 z<-sp[i,];make<-function(x) {p<-list(ka=exp(x[1]),alpha=log(2)/.5,beta=log(2)/z$half_life,f=plogis(x[2]));p$gain<-z$AUC/(100*((1-p$f)/p$alpha+p$f/p$beta));p}
 fun<-function(x) {v<-pk_metrics(100,make(x));sum(c(log(v[['Cmax']]/z$Cmax),log(v[['Tmax']]/z$Tmax))^2)}
 opt<-optim(c(log(.8),qlogis(.1)),fun,method='Nelder-Mead',control=list(maxit=600,reltol=1e-11));fits[[z$analyte]]<-make(opt$par)
 cat('PK',z$analyte,'loss',opt$value,'\n');flush.console()
}
makeb<-function(x) list(ka=exp(x[1]),alpha=exp(x[2])+log(2)/29,beta=log(2)/29,f=plogis(x[3]),gain=exp(x[4]))
funb<-function(x) {p<-makeb(x);sum(vapply(seq_len(nrow(bx)),function(i) {v<-pk_metrics(bx$dose[i],p);sum(c((v[['Cmax']]-bx$Cmax[i])/bx$Cmax_SD[i],(v[['Ctrough']]-bx$Ctrough[i])/bx$Ctrough_SD[i],(v[['AUC']]-bx$AUC[i])/bx$AUC_SD[i],(v[['Tmax']]-bx$Tmax[i])/bx$Tmax_SD[i])^2)},numeric(1)))}
opt<-optim(c(log(.8),log(.2),qlogis(.3),log(10)),funb,method='Nelder-Mead',control=list(maxit=1000,reltol=1e-10));fits$bax<-makeb(opt$par)
cat('PK bax loss',opt$value,'\n')

# ---- step 2 (pk_refine.R) ------------------------------------------------------------------------
source('model/r_qsp_v1/pk_v2.R')
pk<-fits;z<-read.csv('parameters/r_qsp_v1/spiro_PK.csv')[1,]
make<-function(x) {p<-list(ka=2,alpha=log(2)/.5,beta=log(2)/1.4,f=plogis(x[1]),lag=exp(x[2]));p$gain<-z$AUC/(100*((1-p$f)/p$alpha+p$f/p$beta));p}
fn<-function(x) {v<-pk_metrics(100,make(x));sum(log(v[c('Cmax','Tmax')]/c(z$Cmax,z$Tmax))^2)}
opt<-optim(c(qlogis(.4),log(1.2)),fn,method='Nelder-Mead',control=list(maxit=600,reltol=1e-11));pk$spiro<-make(opt$par)
cat('PK spiro (with lag) loss',opt$value,'\n')

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_json(pk, file.path(OUT, 'PK_parameters.json'), auto_unbox = TRUE, pretty = TRUE, digits = 16, null = 'null', na = 'null')
cat('written:', file.path(OUT, 'PK_parameters.json'), '\n')
