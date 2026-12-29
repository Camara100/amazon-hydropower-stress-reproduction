# MIT | Cláudio da Silva Câmara | Historical methods for inspection only.
# Selected fixed regressors, distinct from the earlier automatic variants.
fixed_adjustment <- function(u, lev, ln) {
  stopifnot(u %in% c("SA","BM"))
specs<-list(T_LOG_NONE=list(v=ln$LN_T_REPRO,reg=if(u=='SA')c('const','ls2023.Jul')else'const',ar=if(u=='SA')'(0 0 0)(0 1 1)'else'(2 0 0)(0 1 1)'),
  T_C_NONE=list(v=lev$T_REPRO,reg=if(u=='SA')c('const','ls2023.Jul')else'const',ar=if(u=='SA')'(0 0 0)(0 1 1)'else'(2 0 0)(0 1 1)'))
if(u=='BM')specs$N_LOG_NONE<-list(v=ln$LN_V2_N_SA_ou_PI,reg=c('const','ao2018.Dec','ls2023.Nov'),ar='(2 0 0)(0 1 1)')
  lapply(specs, function(s) {
    mod<-seasonal::seas(x=stats::ts(s$v,start=c(2016,4),frequency=12),regression.variables=s$reg,
  arima.model=s$ar,regression.aictest=NULL,outlier=NULL,transform.function='none')
as.numeric(seasonal::final(mod))
  })
}

temperature_check <- function(u, raw) {
  stopifnot(u %in% c("SA","BM"))
  arima<-if(u=='SA')'(0 0 0)(0 1 1)'else'(2 0 0)(0 1 1)';reg<-if(u=='SA')c('const','ls2023.Jul')else'const';xfit<-function(x)seasonal::seas(stats::ts(x,start=c(2016,4),frequency=12),transform.function='none',arima.model=arima,regression.variables=reg,regression.aictest=NULL,outlier=NULL,automdl=NULL)
  as.numeric(seasonal::final(xfit(raw)))
}

# x is the complete aligned regression data frame with a column named y.
diagnostics <- function(x) {
  m<-lm(y~.,x)
  stage<-'Diagnosticos';bg4<-lmtest::bgtest(m,order=4)$p.value;bg12<-lmtest::bgtest(m,order=12)$p.value
bp<-lmtest::bptest(m)$p.value;j<-tseries::jarque.bera.test(resid(m));jb<-unname(j$statistic);jbp<-j$p.value
cu<-strucchange::sctest(strucchange::efp(y~.,data=x,type='OLS-CUSUM'))$p.value
cr<-strucchange::sctest(strucchange::efp(y~.,data=x,type='Rec-CUSUM'))$p.value
  list(bg4=bg4,bg12=bg12,bp=bp,jb=jb,jbp=jbp,ols=cu,recursive=cr)
}

integration_checks <- function(vec,delta) {
  stopifnot(delta %in% 0:2)
  v<-if(delta==0)vec else diff(vec,differences=delta)
  ad<-urca::ur.df(v,type='drift',lags=4,selectlags='AIC');kp<-urca::ur.kpss(v,type='mu',lags='short')
ast<-as.numeric(ad@teststat[1,'tau2']);ac<-as.numeric(ad@cval['tau2','5pct']);kst<-as.numeric(kp@teststat);kc<-as.numeric(kp@cval[1,'5pct'])
  list(ADF=ast,ADF_cv5=ac,KPSS=kst,KPSS_cv5=kc)
}
