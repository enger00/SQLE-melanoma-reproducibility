# Phase3.2: frozen-result visualization only. No cor.test, Cox/logistic model,
# bootstrap, enrichment, cutoff selection or embedding is run here.
suppressPackageStartupMessages({library(ggplot2);library(cowplot);library(patchwork);library(ragg);library(svglite);library(systemfonts);library(grid)})
options(stringsAsFactors=FALSE)
invisible(try(Sys.setlocale('LC_CTYPE','C'),silent=TRUE))
OUT<-Sys.getenv('SQLE_PHASE32_OUT',unset='phase_3_2');D<-file.path(OUT,'figure_data');Q<-file.path(OUT,'quality')
cowplot::set_null_device('agg')
PT<-72.27/25.4
COL<-c(red='#C45A49',blue='#3C78A8',gold='#D8A34F',green='#398B7C',purple='#8064A2',gray='#7E8991')
th<-theme_classic(base_size=9,base_family='Arial')+theme(
 axis.text=element_text(size=9,color='#252A2E'),axis.title=element_text(size=9),
 axis.line=element_line(linewidth=.25,color='#4B5358'),axis.ticks=element_line(linewidth=.25),
 axis.ticks.length=unit(1,'mm'),plot.title=element_text(size=10.5,face='bold',margin=margin(b=4)),
 plot.subtitle=element_text(size=8.2,margin=margin(b=4)),plot.margin=margin(5,6,5,6),
 strip.background=element_blank(),strip.text=element_text(size=9,face='bold'),
 legend.title=element_text(size=8.5),legend.text=element_text(size=8.5),legend.position='bottom',
 legend.key.size=unit(3,'mm'),panel.spacing=unit(2,'mm'))
fonts<-systemfonts::match_fonts(c('Arial','Arial'),weight=c('normal','bold'))
stopifnot(all(file.exists(fonts$path)),all(grepl('arial',basename(fonts$path),ignore.case=TRUE)))
write.csv(data.frame(weight=c('normal','bold'),path=fonts$path,index=fonts$index),file.path(Q,'Arial_resolved.csv'),row.names=FALSE)
rd<-function(f)read.csv(file.path(D,f),fileEncoding='UTF-8-BOM',check.names=FALSE,na.strings=c('','NA','NaN'))
num<-function(d){for(k in intersect(c('n','effect','low','high','P','q','min_cells','responders','events'),names(d)))d[[k]]<-as.numeric(d[[k]]);d}
fP<-function(x)ifelse(is.na(x),'NR',ifelse(x<.001,formatC(x,format='e',digits=2),formatC(x,format='fg',digits=4)))
fN<-function(x)ifelse(is.na(x),'NR',formatC(x,format='f',digits=0))
fE<-function(x)ifelse(is.na(x),'NR',sprintf('%.3f',x))
tag<-function(p,letter)ggdraw(p)+draw_label(tolower(letter),x=.008,y=.995,hjust=0,vjust=1,fontfamily='Arial',fontface='bold',size=13)
headed<-function(object,title,subtitle=NULL,header=if(is.null(subtitle)).055 else .08){
 h<-ggdraw()+draw_label(title,x=.045,y=if(is.null(subtitle)).5 else .74,hjust=0,vjust=.5,fontfamily='Arial',fontface='bold',size=10.5)
 if(!is.null(subtitle))h<-h+draw_label(subtitle,x=.045,y=.24,hjust=0,fontfamily='Arial',size=8.2,color='#505A61')
 plot_grid(h,object,ncol=1,rel_heights=c(header,1))
}
exports<-list();panels<-list();annotations<-list()
record<-function(fig,panel,d,source,method){
 if('result_id'%in%names(d))annotations[[length(annotations)+1]]<<-cbind(figure=fig,panel=panel,d)
 panels[[length(panels)+1]]<<-data.frame(figure=fig,panel=panel,data=source,result_ids=if('result_id'%in%names(d))paste(d$result_id,collapse=';')else'',method=method,n=if('n'%in%names(d))paste(d$n,collapse=';')else nrow(d))
}
export<-function(object,stem,w=180,h=220){
 wi<-w/25.4;hi<-h/25.4
 cairo_pdf(paste0(stem,'.pdf'),width=wi,height=hi,family='Arial',fallback_resolution=600);print(object);dev.off()
 svglite::svglite(paste0(stem,'.svg'),width=wi,height=hi,system_fonts=list(sans='Arial'));print(object);dev.off()
 if(Sys.getenv('SQLE_PUBLIC_PDF_ONLY')=='1')return(invisible(NULL))
 nx<-round(wi*600);ny<-round(hi*600)
 ragg::agg_png(paste0(stem,'.png'),width=nx,height=ny,units='px',res=600,background='white');print(object);dev.off()
 ragg::agg_tiff(paste0(stem,'.tiff'),width=nx,height=ny,units='px',res=600,compression='lzw',background='white');print(object);dev.off()
 exports[[length(exports)+1]]<<-data.frame(stem=stem,width_mm=w,height_mm=h,pixels_x=nx,pixels_y=ny,dpi=600,pdf_device='cairo_pdf',svg_device='svglite',raster_device='ragg',font='Arial',TIFF_compression='LZW')
}
panel_pdf<-function(p,fig,letter,w=180,h=55){cairo_pdf(file.path(OUT,'panels',paste0(fig,'_',letter,'.pdf')),width=w/25.4,height=h/25.4,family='Arial');print(tag(p,letter));dev.off()}
# Full-width forest: shared row positions in native text and vector CI columns.
forest<-function(d,title,xlab='Spearman rho (95% CI)',log=FALSE,limits=NULL,subtitle=NULL){
 d<-num(d);stopifnot(all(is.finite(d$effect)),all(d$low<=d$effect),all(d$effect<=d$high))
 d$yy<-nrow(d):1;d$col<-if('color'%in%names(d))d$color else COL['red']
 top<-nrow(d)+1.15;bottom<-.1
 base<-function()ggplot(d)+scale_y_continuous(limits=c(bottom,top),expand=c(0,0))+theme_void(base_family='Arial')+theme(plot.margin=margin(2,1,2,1))
 left<-base()+geom_text(aes(x=0,y=yy,label=label),hjust=0,size=8.3/PT,lineheight=.98)+
  annotate('text',x=0,y=top-.25,label='Cohort / model',hjust=0,fontface='bold',size=8.3/PT,family='Arial')+xlim(0,1)
 xp<-ggplot(d,aes(effect,yy))+geom_vline(xintercept=if(log)1 else 0,linetype=2,color='#989FA4',linewidth=.3)+
  geom_segment(aes(x=low,xend=high,yend=yy,color=col),linewidth=.5)+geom_point(aes(color=col),size=1.8)+
  scale_color_identity()+scale_y_continuous(limits=c(bottom,top),expand=c(0,0))+labs(x=xlab,y=NULL)+th+
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line.y=element_blank(),plot.margin=margin(2,3,2,0),axis.title.x=element_text(size=8.2))
 if(log)xp<-xp+scale_x_log10(limits=limits,breaks=if(!is.null(limits)&&limits[1]>=.5&&limits[2]<=2)c(.75,1,1.5)else c(.25,.5,1,2,4)) else xp<-xp+scale_x_continuous(limits=limits)
 d$effect_text<-paste0(fE(d$effect),' [',fE(d$low),', ',fE(d$high),']')
 right<-base()+geom_text(data=d,aes(x=.01,y=yy,label=effect_text),hjust=0,size=8.1/PT)+
  geom_text(data=d,aes(x=.68,y=yy,label=fP(P)),hjust=.5,size=8.1/PT)+
  geom_text(data=d,aes(x=.94,y=yy,label=fP(q)),hjust=1,size=8.1/PT)+
  annotate('text',x=c(.01,.68,.94),y=top-.25,label=c('Effect [95% CI]','P','BH q'),hjust=c(0,.5,1),fontface='bold',family='Arial',size=8.1/PT)+xlim(0,1)
 body<-plot_grid(left,xp,right,nrow=1,rel_widths=c(.30,.24,.46),align='h',axis='tb')
 headed(body,title,subtitle,header=if(is.null(subtitle)).12 else .18)
}
# Narrow panel: one vector confidence interval and two full statistical lines per row.
compact<-function(d,title,xlab,log=FALSE,limits=NULL,color=COL['red']){
 d<-num(d);d$yy<-rev(seq_len(nrow(d)))*3
 d$label1<-paste0(d$label,'; n=',fN(d$n))
 d$label2<-paste0(fE(d$effect),' [',fE(d$low),', ',fE(d$high),']; P=',fP(d$P),'; q=',fP(d$q))
 if(is.null(limits)){limits<-range(c(d$low,d$high,if(log)1 else 0));limits<-if(log)c(limits[1]*.8,limits[2]*1.1)else limits+c(-.06,.06)*diff(limits)}
 p<-ggplot(d,aes(effect,yy))+geom_vline(xintercept=if(log)1 else 0,linetype=2,color='#9BA2A7',linewidth=.3)+
  geom_segment(aes(x=low,xend=high,yend=yy),color=color,linewidth=.5)+geom_point(color=color,size=1.7)+
  geom_text(aes(x=limits[1],y=yy+.80,label=label1),hjust=0,size=8.2/PT,family='Arial')+
  geom_text(aes(x=limits[1],y=yy-.72,label=label2),hjust=0,size=8/PT,family='Arial')+
  scale_y_continuous(limits=c(1,max(d$yy)+1.5),expand=c(0,0))+labs(title=title,x=xlab,y=NULL)+th+
  theme(axis.text.y=element_blank(),axis.line.y=element_blank(),axis.ticks.y=element_blank(),plot.title=element_text(size=10),plot.margin=margin(14,7,5,17),axis.title.x=element_text(size=8.3))
 if(log)p+scale_x_log10(limits=limits,breaks=if(limits[1]>=.5&&limits[2]<=2)c(.75,1,1.5)else c(.25,.5,1,2,4)) else p+scale_x_continuous(limits=limits)
}
# FIGURE 1 ---------------------------------------------------------------
f1<-num(rd('Figure01_results.csv'));get1<-function(id)f1[f1$result_id==id,]
nodes<-data.frame(x=c(.29,.79,.17,.49,.82),y=c(.77,.77,.23,.23,.23),w=c(.54,.39,.29,.29,.31),h=c(.36,.36,.33,.33,.33),
 label=c('Bulk melanoma transcriptomes\nTCGA: 443 specimens / 441 patients\nGSE65904: 214; GSE54467: 79; Hugo: 25',
 'Single-cell expression mapping\nDiscovery: 4,645 cells / 19 tumors\nNew-derived: 2,987 cells / 17 labels',
 '15-gene cholesterol score\nSQLE excluded\n441 TCGA patients',
 'Immune features / GSEA\n384 adjusted / 441 ranked\nParallel analysis populations',
 'Exploratory clinical analysis\nTCGA: 382 patients / 189 events\nBaseline anti-PD-1: 49 / 25 / 115'),color=c(COL['blue'],COL['purple'],COL['gold'],COL['green'],COL['gray']))
arrows<-data.frame(x=c(.17,.29,.42),y=.58,xend=c(.17,.49,.82),yend=.405)
p1A<-ggplot()+geom_segment(data=arrows,aes(x=x,y=y,xend=xend,yend=yend),arrow=arrow(length=unit(1.5,'mm')),linewidth=.4,color='#879198')+
 geom_rect(data=nodes,aes(xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2,color=color),fill='white',linewidth=.6)+
 geom_text(data=nodes,aes(x,y,label=label),size=8.2/PT,family='Arial',lineheight=1.1)+scale_color_identity()+
 coord_cartesian(xlim=c(0,1.02),ylim=c(0,1.02),clip='off')+labs(title='Study design and parallel analysis framework')+theme_void(base_family='Arial')+
 theme(plot.title=element_text(size=10.5,face='bold',margin=margin(b=5)),plot.margin=margin(12,6,2,17))
write.csv(nodes,file.path(D,'Figure01_A_framework_nodes.csv'),row.names=FALSE)
record('Figure01','A',data.frame(),'Figure01_A_framework_nodes.csv; sources/S2c_cohort_flow.csv','descriptive framework; parallel overlapping populations')
points<-rd('Figure01_B_patient_points.csv');stopifnot(nrow(points)==441,!anyDuplicated(points$patient))
stat<-get1('P12_0022')
scatter<-ggplot(points,aes(sqle_log2_RSEM1,chol15))+geom_point(size=1.1,alpha=.62,color=COL['blue'])+
 geom_smooth(method='lm',formula=y~x,se=FALSE,linewidth=.65,color=COL['red'])+
 labs(x='SQLE, log2(RSEM + 1)',y='15-gene cholesterol score',title='SQLE and cholesterol transcription')+th+theme(plot.margin=margin(15,8,3,17))
box<-ggdraw()+draw_label(paste0('TCGA-SKCM\nn = 441\n\nSpearman rho = ',fE(stat$effect),'\n95% bootstrap CI\n',fE(stat$low),' to ',fE(stat$high),'\n\nP = ',fP(stat$P),'\nBH q = ',fP(stat$q),'\n\n15 genes; SQLE excluded'),x=.04,y=.55,hjust=0,vjust=.5,fontfamily='Arial',size=9,lineheight=1.2)
p1B<-plot_grid(scatter,box,nrow=1,rel_widths=c(.69,.31))
record('Figure01','B',stat,'Figure01_B_patient_points.csv; Figure01_results.csv','Frozen Spearman result; descriptive ordinary least-squares line without inference')
c<-f1[match(c('P12_0022','P12_0010','P12_0011'),f1$result_id),];c$label<-c('TCGA-SKCM; n=441','GSE65904; n=214','GSE54467; n=79');c$color<-COL['gold']
p1C<-forest(c,'Cross-cohort cholesterol-score associations',limits=c(0,.8))
record('Figure01','C',c,'Figure01_results.csv','Spearman with frozen2000-unit bootstrap CI; no meta-analysis')
d<-f1[match(c('P12_0022','P12_0031','P12_0040','P12_0050'),f1$result_id),];d$label<-c('Primary priority; n=441','Metastatic priority; n=441','Exclude repeat patients; n=439','Clinical + purity; n=384');d$color<-c(rep(COL['gold'],3),COL['red'])
p1D<-forest(d,'Selection and clinical-adjustment sensitivities',limits=c(0,.8),subtitle='Adjusted n=384 is a separate complete-case set; it is not identical to the selection sets.')
record('Figure01','D',d,'Figure01_results.csv','First3: Spearman; last: partial Spearman; frozen bootstrap CI')
fig1<-plot_grid(tag(p1A,'A'),tag(p1B,'B'),tag(p1C,'C'),tag(p1D,'D'),ncol=1,rel_heights=c(52,70,47,58))
fig1<-headed(fig1,'SQLE expression is associated with cholesterol-biosynthesis','transcriptional programs across melanoma cohorts.')
export(fig1,file.path(OUT,'Final_Figures/Figure01_final'),180,238)
for(k in LETTERS[1:4])panel_pdf(get(paste0('p1',k)),'Figure01',k,h=c(A=52,B=70,C=47,D=58)[k])
# FIGURE 4 ---------------------------------------------------------------
a<-num(rd('Figure04_A.csv'));a$label<-c('Unadjusted','Clinical covariates','Clinical + purity','Clinical + purity + immune');a$color<-COL['red']
p4A<-forest(a,'TCGA common-set Cox models','HR per SD (95% CI)',TRUE,c(.7,1.7),subtitle='Same 382 patients /189 events; clinical = age, sex, stage and primary/metastatic sample type.')
record('Figure04','A',a,'Figure04_A.csv','Continuous SQLE per SD; four frozen Cox models in same set')
b<-num(rd('Figure04_B.csv'));b$label<-paste0(b$cohort,'; n=',fN(b$n),'\nResponses: ',b$responders);b$color<-COL['blue']
p4B<-forest(b,'Baseline anti-PD-1 response','OR per SD (95% CI)',TRUE,c(.25,3.2),subtitle='Single-exposure Logistic models; treated-only associations do not establish treatment prediction.')
record('Figure04','B',b,'Figure04_B.csv','Baseline continuous SQLE Logistic; Wald CI; source correction retained')
fig4<-headed(plot_grid(tag(p4A,'A'),tag(p4B,'B'),ncol=1,rel_heights=c(1,.95)),
 'Exploratory associations of SQLE expression with survival','and anti-PD-1 response. Exploratory clinical associations only.')
export(fig4,file.path(OUT,'Final_Figures/Figure04_final'),180,172)
panel_pdf(p4A,'Figure04','A',h=83);panel_pdf(p4B,'Figure04','B',h=79)
# S1: cohort populations and score sensitivity ----------------------------
flow<-read.csv(file.path(OUT,'sources/S2c_cohort_flow.csv'),fileEncoding='UTF-8-BOM')
flow<-flow[flow$rule=='primary_first',]
node_n<-function(key)as.integer(flow$n[match(key,flow$node)])
fn<-data.frame(x=c(.5,.085,.25,.415,.58,.745,.91),y=c(.84,rep(.30,6)),w=c(.85,rep(.15,6)),h=c(.22,rep(.36,6)),label=c(
 paste0('TCGA input: ',node_n('raw_expression_samples'),' expression specimens / ',node_n('unique_raw_patients'),' patients'),
 paste0('Selected\nexpression\n',node_n('selected_expression_patients'),' patients'),
 paste0('Purity\navailable\n433 specimens\n',node_n('selected_purity_patients'),' patients'),
 paste0('Complete\ncorrelations\n',node_n('same_set_correlation'),' patients'),
 paste0('Positive-time\nsurvival\n',node_n('positive_OS_patients'),' patients'),
 paste0('Clinical\ncomplete\nsurvival\n',node_n('clinical_complete_OS'),' patients'),
 paste0('Common Cox\nset\n',node_n('all_adjustment_complete_OS'),' patients\n189 events')))
fa<-data.frame(x=c(.5,.085,fn$x[-1]),y=c(.73,.61,rep(.61,6)),xend=c(.5,.91,fn$x[-1]),yend=c(.61,.61,rep(.48,6)))
pS1A<-ggplot()+geom_segment(data=fa,aes(x,y,xend=xend,yend=yend),color='#A1A8AD',linewidth=.3)+
 geom_rect(data=fn,aes(xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2),fill='white',color=COL['blue'],linewidth=.5)+
 geom_text(data=fn,aes(x,y,label=label),size=8.5/PT,family='Arial')+coord_cartesian(xlim=c(0,1),ylim=c(0,1),clip='off')+
 labs(title='Parallel, overlapping TCGA analysis populations',subtitle='Branches are analysis requirements, not sequential exclusions or mutually exclusive groups.')+
 theme_void(base_family='Arial')+theme(plot.title=element_text(size=10.5,face='bold'),plot.subtitle=element_text(size=8.2),plot.margin=margin(15,6,4,17))
write.csv(fn,file.path(D,'S1_A_nodes.csv'),row.names=FALSE);record('Supplementary_S1','A',data.frame(),'S1_A_nodes.csv; sources/S2c_cohort_flow.csv','Descriptive frozen counts; no cohort reselection')
sc<-num(rd('S1_score.csv'));sc<-sc[sc$analysis%in%c('Spearman_chol15','Spearman_chol16'),]
rulelabel<-c(primary_first='Primary priority',metastatic_first='Metastatic priority',exclude_duplicate_patients='Exclude repeat patients')
sc<-sc[order(match(sc$rule,names(rulelabel)),sc$analysis),];sc$label<-paste0(unname(rulelabel[sc$rule]),'\n',ifelse(grepl('chol15',sc$analysis),'15 genes; ','16 genes; '),'n=',fN(sc$n));sc$color<-ifelse(grepl('chol15',sc$analysis),COL['gold'],COL['blue'])
pS1B<-forest(sc,'SQLE-excluded primary score versus SQLE-including sensitivity',limits=c(0,.8),subtitle='Gold:15 genes, primary. Blue:16 genes including SQLE, sensitivity only.')
record('Supplementary_S1','B',sc,'S1_score.csv','Frozen Spearman/bootstrap; source q families unchanged')
figS1<-headed(plot_grid(tag(pS1A,'A'),tag(pS1B,'B'),ncol=1,rel_heights=c(.85,1)),'TCGA cohort selection and cholesterol-score sensitivity analyses')
export(figS1,file.path(OUT,'Supplementary_Figures/Supplementary_FigureS1'),180,183)
panel_pdf(pS1A,'SupplementaryS1','A',h=79);panel_pdf(pS1B,'SupplementaryS1','B',h=94)
# S2: real tissue-level values and every original tissue test ---------------
tissue<-function(co){
 x<-rd(paste0(co,'_tissue_source.csv'));x$category<-factor(x$group,levels=c('Normal skin','Nevus','Primary','Metastasis'))
 if(co=='GSE15605')x$category<-factor(x$group,levels=c('Normal skin','Primary','Metastasis'))
 stopifnot(!anyNA(x$category),!anyDuplicated(x$sample))
 counts<-as.data.frame(table(x$category));names(counts)<-c('category','n');counts$y<-max(x$SQLE)+.18
 p<-ggplot(x,aes(category,SQLE))+geom_boxplot(aes(fill=category),width=.6,outlier.shape=NA,linewidth=.4,alpha=.2)+
  geom_point(aes(color=category),position=position_jitter(width=.12,height=0,seed=20261201),size=1.15,alpha=.7)+
  geom_text(data=counts,aes(x=category,y=y,label=paste0('n=',n)),inherit.aes=FALSE,family='Arial',size=8.3/PT)+
  scale_fill_manual(values=setNames(unname(COL[c('gray','gold','red','blue')]),c('Normal skin','Nevus','Primary','Metastasis')))+
  scale_color_manual(values=setNames(unname(COL[c('gray','gold','red','blue')]),c('Normal skin','Nevus','Primary','Metastasis')))+
  scale_x_discrete(labels=c('Normal skin'='Normal\nskin',Nevus='Nevus',Primary='Primary',Metastasis='Metastasis'))+
  labs(title=co,x=NULL,y=if(co=='GSE46517')'SQLE, log2(intensity + 1)'else'SQLE, stored log intensity')+th+
  theme(legend.position='none',axis.text.x=element_text(size=8.2),plot.margin=margin(15,6,5,17))
 s<-num(rd('S2_tissue_statistics.csv'));s<-s[s$cohort==co,];s$y<-nrow(s):1
 s$comparison<-ifelse(s$analysis=='SQLE_Kruskal_all_groups','Overall (H)',s$comparison)
 s$comparison<-gsub(' vs ',' - ',s$comparison,fixed=TRUE)
 st<-ggplot(s)+geom_text(aes(x=0,y=y,label=comparison),hjust=0,size=8/PT,family='Arial')+
  geom_text(aes(x=.56,y=y,label=fE(effect)),hjust=.5,size=8/PT,family='Arial')+
  geom_text(aes(x=.75,y=y,label=fP(P)),hjust=.5,size=8/PT,family='Arial')+
  geom_text(aes(x=.98,y=y,label=fP(q)),hjust=1,size=8/PT,family='Arial')+
  annotate('text',x=c(0,.56,.75,.98),y=nrow(s)+.9,label=c('Comparison','Effect','P','BH q'),hjust=c(0,.5,.5,1),fontface='bold',family='Arial',size=8/PT)+
  xlim(0,1)+ylim(.2,nrow(s)+1.5)+theme_void()+theme(plot.margin=margin(1,5,3,17))
 list(p=plot_grid(p,st,ncol=1,rel_heights=c(1,.65)),s=s)
}
tA<-tissue('GSE46517');tB<-tissue('GSE15605');pS2A<-tA$p;pS2B<-tB$p
record('Supplementary_S2','A',tA$s,'GSE46517_tissue_source.csv; S2_tissue_statistics.csv','Boxplots + real specimen values, x-only jitter; frozen omnibus and all pairwise tests')
record('Supplementary_S2','B',tB$s,'GSE15605_tissue_source.csv; S2_tissue_statistics.csv','Boxplots + real specimen values; all frozen negative results retained')
figS2<-headed(plot_grid(tag(pS2A,'A'),tag(pS2B,'B'),nrow=1),'SQLE expression across normal skin and melanocytic lesion categories','Whole-tissue comparisons; incomplete donor crosswalks; no normal-melanocyte specificity claim.')
export(figS2,file.path(OUT,'Supplementary_Figures/Supplementary_FigureS2'),180,162)
panel_pdf(pS2A,'SupplementaryS2','A',w=90,h=153);panel_pdf(pS2B,'SupplementaryS2','B',w=90,h=153)
# S5 sheet1: all18 dataset/metric/threshold contrasts -----------------------
sc<-num(rd('S5_compartments.csv'));flags<-num(rd('S5_identity_flags.csv'));flags$metric<-flags$analysis
metric_titles<-c(positive='SQLE detection',sqle_expr='Mean SQLE expression',chol15='15-gene cholesterol program')
metric_axis<-function(metric,co)if(metric=='positive')'Median paired difference (percentage points)'else if(co=='GSE72056')'Median difference, log2(TPM/10 + 1)'else'Median difference, log1p(CPM)'
pan5<-list();i<-0
for(metric in names(metric_titles))for(co in c('GSE72056','GSE115978_New')){
 i<-i+1;z<-sc[sc$metric==metric&sc$cohort==co,];z<-z[order(z$min_cells),]
 if(metric=='positive')for(k in c('effect','low','high'))z[[k]]<-100*z[[k]]
 z$label<-paste0('Min ',fN(z$min_cells),' cells')
 pan5[[LETTERS[i]]]<-compact(z,paste0(if(co=='GSE72056')'Discovery: 'else'New-derived: ',metric_titles[metric]),metric_axis(metric,co),color=if(co=='GSE72056')COL['red']else COL['blue'])
 record('Supplementary_S5',LETTERS[i],z,'S5_compartments.csv','Frozen paired Wilcoxon / bootstrap; detection display x100 only')
 panel_pdf(pan5[[LETTERS[i]]],'SupplementaryS5',LETTERS[i],90,62)
}
figS5a<-headed(plot_grid(plotlist=Map(tag,pan5,names(pan5)),ncol=2),'Single-cell compartment comparison sensitivities','a-f: every 5/10/20-cell threshold. Native expression/score scales remain dataset-specific.')
export(figS5a,file.path(OUT,'Supplementary_Figures/Supplementary_FigureS5_sheet1'),180,212)
# S5 sheet2: name flags, malignant means and all frozen paired observations.
pan52<-list()
for(i in seq_along(metric_titles)){
 metric<-names(metric_titles)[i];z<-flags[flags$metric==metric,];z<-z[order(z$min_cells),]
 if(metric=='positive')for(k in c('effect','low','high'))z[[k]]<-100*z[[k]]
 z$label<-paste0('Min ',fN(z$min_cells),' cells; name flags excluded')
 letter<-LETTERS[6+i]
 pan52[[letter]]<-compact(z,paste0('Name-flag check: ',metric_titles[metric]),metric_axis(metric,'GSE115978_New'),color=COL['blue'])
 record('Supplementary_S5',letter,z,'S5_identity_flags.csv','Frozen sensitivity only; naming does not establish duplicate or independent donors')
}
z<-num(rd('S5_malignant_means.csv'));z$label<-c('Discovery','New-derived','New-derived; name-flag check')
pan52$J<-compact(z,'Malignant-compartment mean associations','Spearman rho (95% bootstrap CI)',limits=c(-.45,1.05),color=COL['gold'])
record('Supplementary_S5','J',z,'S5_malignant_means.csv','Frozen exploratory correlations across tumor/sample means')
paired<-read.csv(file.path(OUT,'sources/S5d_frozen_paired_observations.csv'),fileEncoding='UTF-8-BOM')
pairedplot<-function(metric){
 ids<-if(metric=='positive')c('P2_79b802c140d0','P2_d66335a4374b')else c('P2_e97e603a4886','P2_6ae5e82cd461')
 x<-paired[paired$result_id%in%ids,];stopifnot(nrow(x)==72/2)
 x$display_value<-if(metric=='positive')100*x$value else x$value
 x$compartment<-ifelse(x$group=='Malignant','Malignant',ifelse(x$cohort=='GSE72056','Annotated T','CD8+ T'))
 x$compartment<-factor(x$compartment,levels=c('Annotated T','CD8+ T','Malignant'))
 x$cohort_label<-ifelse(x$cohort=='GSE72056','Discovery; 10 tumors','New-derived; 8 samples')
 p<-ggplot(x,aes(compartment,display_value,group=unit))+geom_line(color='#CFD4D8',linewidth=.35)+geom_point(aes(color=group,shape=group),size=1.7)+
  facet_wrap(~cohort_label,nrow=1,scales='free')+scale_color_manual(values=setNames(unname(COL[c('red','blue')]),c('Malignant','T cells')))+
  scale_shape_manual(values=c('Malignant'=16,'T cells'=17))+labs(title=if(metric=='positive')'All frozen detection pairs'else'All frozen 15-gene program pairs',x=NULL,y=if(metric=='positive')'SQLE detection (%)'else'Native mean program expression')+th+
  theme(legend.position='none',axis.text.x=element_text(size=8),strip.text=element_text(size=8.2),plot.margin=margin(15,5,3,17))
 # Statistical rows remain exact in the source; no paired statistic is recomputed.
 src<-sc[sc$result_id%in%ids,]
 p<-p+labs(subtitle=paste0('P=',fP(src$P[1]),' / ',fP(src$P[2]),'; q=',fP(src$q[1]),' / ',fP(src$q[2])))
 list(p=p,source=src)
}
k<-pairedplot('positive');l<-pairedplot('chol15');pan52$K<-k$p;pan52$L<-l$p
record('Supplementary_S5','K',k$source,'sources/S5d_frozen_paired_observations.csv','All18 frozen compartment pairs; no cell-level inference')
record('Supplementary_S5','L',l$source,'sources/S5d_frozen_paired_observations.csv','All18 frozen score pairs; separate dataset axes; New negative retained')
figS5b<-headed(plot_grid(plotlist=Map(tag,pan52,names(pan52)),ncol=2),'Single-cell sensitivity checks and paired observations','g-l: name flags are not donor verification; the tumor/sample is the unit of inference.')
export(figS5b,file.path(OUT,'Supplementary_Figures/Supplementary_FigureS5_sheet2'),180,220)
for(letter in names(pan52))panel_pdf(pan52[[letter]],'SupplementaryS5',letter,90,65)
# A single two-page true-vector PDF is provided in addition to per-sheet four formats.
cairo_pdf(file.path(OUT,'Supplementary_Figures/Supplementary_FigureS5.pdf'),width=180/25.4,height=220/25.4,family='Arial');print(figS5a);print(figS5b);dev.off()
# S6: frozen clinical sensitivities and diagnostics ------------------------
sx<-num(rd('S6_Cox.csv'));sx<-sx[order(match(sx$rule,names(rulelabel)),sx$result_id),]
ss<-sx[!grepl('RCS_',sx$analysis),]
model_names<-c('Unadjusted, per SD','Clinical, per SD','Clinical + purity, per SD','Clinical + purity + immune, per SD','Median split, auxiliary')
ss$label<-paste0(rep(c('Primary','Metastatic','Exclude repeats'),each=5),': ',rep(c('Unadjusted','Clinical','+ purity','+ immune','Median split (aux)'),3))
ss$color<-rep(c(COL['red'],COL['blue'],COL['gray']),each=5)
pS6A<-forest(ss,'Continuous and auxiliary median-split Cox results','HR (95% CI)',TRUE,c(.65,1.85),subtitle='Primary/metastatic priority: n=382, 189 events; exclude-repeat sensitivity: n=380, 187 events.')
record('Supplementary_S6','A',ss,'S6_Cox.csv','All 15 frozen continuous/median Cox results; original correction family')
sens<-num(rd('S6_sensitivity.csv'));sens<-sens[sens$result_id%in%c('P12_0012','P12_2459'),]
base<-num(rd('Figure04_A.csv'));base<-base[base$result_id=='P12_0028',]
base$label<-'Complete-case full model';sens$label<-ifelse(sens$result_id=='P12_0012','Immune x log(time)','MAR multiple imputation')
common<-intersect(names(base),names(sens));v<-rbind(base[,common],sens[,common]);v$label<-c('Complete-case full model','Immune x log(time)','MAR multiple imputation')
pS6B<-compact(v,'Clinical/purity/immune model sensitivity','HR per SD (95% CI)',TRUE,c(.75,1.5))
record('Supplementary_S6','B',v,'Figure04_A.csv; S6_sensitivity.csv','Frozen SQLE coefficients; imputation n not recorded')
u<-num(rd('S6_response.csv'));u<-u[u$cohort=='Hugo',];u$label<-ifelse(u$result_id=='P12_0052','TPM primary; 13 responses','FPKM sensitivity; 13 responses')
pS6C<-compact(u,'Hugo normalization sensitivity','OR per SD (95% CI)',TRUE,c(.22,3.2),color=COL['blue'])
record('Supplementary_S6','C',u,'S6_response.csv','Frozen TPM/FPKM response OR; no model refit')
ph<-read.csv(file.path(OUT,'sources/S6d_PH_diagnostics.csv'),fileEncoding='UTF-8-BOM');ph$term<-factor(ph$term,levels=c('z','age','sex','stage','site','purity','immune','GLOBAL'))
ph$model_label<-factor(ph$model,levels=4:1,labels=c('Clinical + purity + immune','Clinical + purity','Clinical','Unadjusted'))
pS6D<-ggplot(ph,aes(term,model_label,fill=-log10(p)))+geom_tile(color='white',linewidth=.4)+geom_text(aes(label=sprintf('%.3f',p)),family='Arial',size=8.2/PT)+
 scale_fill_gradient(low='white',high='#BED3E2',na.value='#E3E5E7',guide='none')+
 scale_x_discrete(labels=c(z='SQLE',age='Age',sex='Sex',stage='Stage',site='Sample type',purity='Purity',immune='Immune',GLOBAL='Global'))+
 labs(title='Proportional-hazards diagnostics',subtitle='Numbers are original nominal P values; absent model terms are blank, not zero.',x=NULL,y=NULL)+th+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),plot.margin=margin(15,6,3,17),axis.text.x=element_text(size=8.2))
record('Supplementary_S6','D',data.frame(),'sources/S6d_PH_diagnostics.csv','Frozen cox.zph diagnostic P values; no assigned original result IDs')
nl<-sx[grepl('RCS_',sx$analysis),];nl$label<-paste0(unname(rulelabel[nl$rule]),'; n=',fN(nl$n));nl$yy<-3:1
pS6E<-ggplot(nl)+geom_text(aes(x=0,y=yy,label=label),hjust=0,size=8.3/PT,family='Arial')+
 geom_text(aes(x=.57,y=yy,label=paste0('LR=',fE(effect),'; df=2')),hjust=.5,size=8.3/PT,family='Arial')+
 geom_text(aes(x=.80,y=yy,label=paste0('P=',fP(P))),hjust=.5,size=8.3/PT,family='Arial')+
 geom_text(aes(x=1,y=yy,label=paste0('q=',fP(q))),hjust=1,size=8.3/PT,family='Arial')+
 xlim(0,1)+ylim(.5,3.7)+labs(title='Frozen nonlinearity tests; no stored prediction curve',subtitle='Three-degree-of-freedom natural spline versus linear clinical + purity model; no new spline fit.')+
 theme_void(base_family='Arial')+theme(plot.title=element_text(size=10.5,face='bold'),plot.subtitle=element_text(size=8.2),plot.margin=margin(15,6,3,17))
record('Supplementary_S6','E',nl,'S6_Cox.csv','Frozen2-df spline likelihood-ratio tests; no prediction data available')
figS6<-headed(plot_grid(tag(pS6A,'A'),plot_grid(tag(pS6B,'B'),tag(pS6C,'C'),nrow=1),tag(pS6D,'D'),tag(pS6E,'E'),ncol=1,rel_heights=c(86,65,44,35)),'Sensitivity analyses of exploratory clinical associations')
export(figS6,file.path(OUT,'Supplementary_Figures/Supplementary_FigureS6'),180,238)
for(k in LETTERS[1:5])panel_pdf(get(paste0('pS6',k)),'SupplementaryS6',k,w=if(k%in%c('B','C'))90 else 180,h=c(A=86,B=65,C=65,D=44,E=35)[k])
write.csv(do.call(rbind,exports),file.path(OUT,'export_manifest.csv'),row.names=FALSE)
write.csv(do.call(rbind,panels),file.path(OUT,'new_panel_manifest.csv'),row.names=FALSE)
# Annotation rows have unequal auxiliary columns; union their names without losing fields.
fields<-unique(unlist(lapply(annotations,names)));ann<-lapply(annotations,function(d){for(k in setdiff(fields,names(d)))d[[k]]<-NA;d[,fields]})
write.csv(do.call(rbind,ann),file.path(D,'annotation_display_ledger.csv'),row.names=FALSE)
saveRDS(list(Figure01=fig1,Figure04=fig4,S1=figS1,S2=figS2,S5_sheet1=figS5a,S5_sheet2=figS5b,S6=figS6),file.path(OUT,'plot_objects.rds'))
capture.output(sessionInfo(),file=file.path(Q,'R_sessionInfo.txt'));capture.output(warnings(),file=file.path(Q,'R_warnings.txt'))
cat('Finished new figures from frozen observations/results; no inferential model was fitted.\n')
