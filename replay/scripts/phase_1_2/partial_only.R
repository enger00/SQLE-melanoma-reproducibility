library(survival);set.seed(20261201);o<-'phase_1_2/results';d<-readRDS(file.path(o,'tcga_locked.rds'));out<-list()
# rank-residual correlations and patient bootstrap on fixed complete-case set.
partial<-function(x,y){design<-model.matrix(~purity+age+sex+stage+site,x);q<-qr(design);a<-qr.resid(q,rank(x$sqle));b<-qr.resid(q,rank(x[[y]]));cor(a,b)}
# Continuous covariates are rank transformed for partial Spearman.
a<-d[complete.cases(d[,c('sqle','immune','chol15','purity','age','sex','stage','site')]),];a$purity<-rank(a$purity);a$age<-rank(a$age)
for(y in c('immune','chol15')){r<-partial(a,y);bs<-replicate(2000,{ii<-sample(nrow(a),replace=T);tryCatch(partial(a[ii,],y),error=function(e)NA_real_)});ci<-quantile(bs,c(.025,.975),na.rm=T);df<-nrow(a)-ncol(model.matrix(~purity+age+sex+stage+site,a))-1;out[[y]]<-data.frame(analysis=paste0('partial_',y),n=nrow(a),estimate=r,low=ci[1],high=ci[2],p=2*pt(-abs(r*sqrt(df/(1-r*r))),df),bootstrap_success=sum(is.finite(bs)))}
write.csv(do.call(rbind,out),file.path(o,'partial_bootstrap2000.csv'),row.names=F)
