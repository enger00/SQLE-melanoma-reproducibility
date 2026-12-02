set.seed(20261201);o<-'phase_2';out<-list();fit<-read.csv('phase_2/results/Hugo_EPIC_fit_diagnostics.csv',row.names=1,check.names=F);valid<-rownames(fit)[fit$convergeCode==0]
for(co in c('GSE65904','Hugo')){
 if(co=='GSE65904'){m<-read.csv('audit_20261201/data_reaudit/GSE65904_metadata.csv',check.names=F);e<-read.csv('phase_1_2/resources/GSE65904_full_log2.csv',row.names=1,check.names=F);m$sqle<-as.numeric(e['SQLE',m$GSM]);m$age<-as.numeric(m$age);m$sex<-factor(m$gender);m$stage<-factor(m[['tumor stage']]);m$tissue<-factor(m$tissue);ids<-m$GSM;methods<-list(MCPcounter=t(as.matrix(read.csv('phase_1_2/results/MCP_GSE65904_scores.csv',row.names=1,check.names=F))));covars<-c('age','sex','stage','tissue')}
 else{m<-read.csv('phase_1_2/results/hugo_raw_patient_manifest.csv',check.names=F);m<-m[m$include=='True',];m$sqle<-log2(m$SQLE+1);m$age<-as.numeric(m[['age (yrs)']]);m$sex<-factor(m$gender);ids<-m$FPKM_column;methods<-list(MCPcounter=t(as.matrix(read.csv('phase_1_2/results/MCP_Hugo_scores.csv',row.names=1,check.names=F))),EPIC=as.matrix(read.csv('phase_1_2/results/EPIC_Hugo_fractions.csv',row.names=1,check.names=F)));covars<-c('age','sex')}
 for(method in names(methods)){a<-methods[[method]][match(ids,rownames(methods[[method]])),,drop=F];for(k in colnames(a)){
 d<-data.frame(sqle=m$sqle,y=a[,k],m[,covars,drop=F]);if(method=='EPIC')d<-d[ids%in%valid,];d<-d[complete.cases(d),];
 for(model in c('crude','clinical')){
 stat<-function(q){if(model=='crude')return(cor(q$sqle,q$y,method='spearman'));q$age<-rank(q$age);des<-model.matrix(reformulate(covars),q);qr<-qr(des);cor(qr.resid(qr,rank(q$sqle)),qr.resid(qr,rank(q$y)))}
 r<-stat(d);bs<-replicate(2000,{ii<-sample(nrow(d),replace=T);tryCatch(stat(d[ii,]),error=function(e)NA_real_)});ci<-quantile(bs,c(.025,.975),na.rm=T);df<-nrow(d)-if(model=='clinical')ncol(model.matrix(reformulate(covars),d))+1 else 2
 out[[length(out)+1]]<-data.frame(cohort=co,method=method,celltype=k,model=model,n=nrow(d),rho=r,low=ci[1],high=ci[2],p=2*pt(-abs(r*sqrt(df/(1-r*r))),df),CI_method='2000 patient bootstrap percentile',bootstrap_success=sum(is.finite(bs)),note=if(method=='EPIC')'converged fit only;3 failures excluded' else 'normalized score;not cell fraction',purity='not available')
 }}}
}
a<-do.call(rbind,out);a$FDR<-ave(a$p,interaction(a$cohort,a$method,a$model),FUN=function(v)p.adjust(v,'BH'));write.csv(a,'phase_2/results/external_immune_CI.csv',row.names=F)
