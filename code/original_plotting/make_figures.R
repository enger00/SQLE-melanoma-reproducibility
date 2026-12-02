# Phase 2.1.1: final editorial refinement only. No statistical fitting or UMAP calculation.
# Run from the project root: Rscript phase_2_1_1_figures/make_figures.R
suppressPackageStartupMessages({
 library(ggplot2); library(cowplot); library(patchwork); library(ggrepel)
 library(scales); library(ragg); library(svglite); library(systemfonts); library(ggtext); library(grid)
})
options(stringsAsFactors=FALSE)
cowplot::set_null_device('agg') # system-font metrics; no PostScript font substitution
set.seed(20261201) # ggrepel labels only; frozen cell coordinates never move.
OUT <- 'phase_2_1_1_figures'
for(d in c('data','panels','quality'))dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
font_table <- systemfonts::system_fonts()
font_table <- font_table[tolower(font_table$family)=='arial',]
stopifnot(nrow(font_table)>0,any(file.exists(font_table$path)))
write.csv(font_table,file.path(OUT,'quality','Arial_installed.csv'),row.names=FALSE)
fonts <- systemfonts::match_fonts(c('Arial','Arial'),weight=c('normal','bold'))
stopifnot(all(file.exists(fonts$path)),all(grepl('arial',basename(fonts$path),ignore.case=TRUE)))
write.csv(data.frame(weight=c('normal','bold'),path=fonts$path,index=fonts$index),file.path(OUT,'quality','Arial_resolved.csv'),row.names=FALSE)
inputs <- c(paste0('Figure02_',LETTERS[1:5],'.csv'),
 'GSE72056_plot_cells.csv','GSE115978_New_plot_cells.csv',
 'Figure03_E.csv','Figure03_F_panel_data.csv','Figure03_G_panel_data.csv')
manifest <- list()
for(f in inputs){
 src<-file.path('phase_2_1_figures','data',f);dst<-file.path(OUT,'data',f)
 stopifnot(file.copy(src,dst,overwrite=TRUE))
 manifest[[length(manifest)+1]]<-data.frame(source=src,frozen_copy=dst,
 sha256=digest::digest(file=src,algo='sha256'),copy_sha256=digest::digest(file=dst,algo='sha256'))
}
for(metric in c('positive','chol15')){
 f<-paste0('GSE115978_New_',metric,'_min10_pairs.csv')
 src<-file.path('phase_2_1_figures','data',f);dst<-file.path(OUT,'data',f)
 file.copy(src,dst,overwrite=TRUE)
 manifest[[length(manifest)+1]]<-data.frame(source=src,frozen_copy=dst,sha256=digest::digest(file=src,algo='sha256'),copy_sha256=digest::digest(file=dst,algo='sha256'))
}
write.csv(do.call(rbind,manifest),file.path(OUT,'input_hashes.csv'),row.names=FALSE)
rd<-function(f)read.csv(file.path(OUT,'data',f),check.names=FALSE)
# Verify New-source comparator against the unambiguous original T.CD8 columns.
proof<-list()
for(k in c('F','G')){
 metric<-if(k=='F')'positive' else 'chol15'
 wide<-rd(paste0('GSE115978_New_',metric,'_min10_pairs.csv'))
 stopifnot('T.CD8'%in%names(wide))
 long<-rd(paste0('Figure03_',k,'_panel_data.csv'))
 q<-long[long$cohort=='GSE115978_New'&long$group=='T cells',]
 stopifnot(setequal(q$unit,wide$unit),isTRUE(all.equal(q$value,wide[['T.CD8']][match(q$unit,wide$unit)],tolerance=1e-12)))
 proof[[k]]<-data.frame(panel=k,cohort='GSE115978_New',original_column='T.CD8',plot_comparator='CD8+ T cells',n_pairs=nrow(q),values_identical=TRUE)
}
write.csv(do.call(rbind,proof),file.path(OUT,'quality','New_comparator_verification.csv'),row.names=FALSE)
COL<-c(Malignant='#C45A49',T='#3C78A8',CAF='#E39B76',Immune='#398B7C',Checkpoint='#8064A2',NK='#A39552')
PT<-2.845276
th<-theme_classic(base_size=9,base_family='Arial')+theme(
 axis.text=element_text(size=9,color='#222222'),axis.title=element_text(size=9),
 axis.line=element_line(linewidth=.25,color='#444444'),axis.ticks=element_line(linewidth=.25),
 axis.ticks.length=unit(1,'mm'),
 plot.title=element_text(size=10.5,face='bold',margin=margin(b=3)),
 plot.subtitle=element_text(size=8.5,margin=margin(b=3)),
 plot.margin=margin(4,4,3,19,'pt'),
 legend.title=element_text(size=8.5),legend.text=element_text(size=8.5),
 legend.key.size=unit(3,'mm'),legend.spacing=unit(1,'mm'),
 strip.background=element_blank(),strip.text=element_text(size=9,face='bold'),
 panel.spacing=unit(2,'mm'))
fmt<-function(x)ifelse(x<.001,formatC(x,format='e',digits=1),formatC(x,format='f',digits=3))
short_cells<-c('CD8 T cells'='CD8 T','CD8+ T-cells'='CD8 T','CD8_Tcells'='CD8 T',
 'NK cells'='NK','NKcells'='NK','Cytotoxic lymphocytes'='Cytotoxic',
 'Monocytic lineage'='Monocytic','Fibroblasts'='Fibroblasts','Macrophages'='Macrophages','CAFs'='CAFs')
# FIGURE 2 --------------------------------------------------------------
a<-rd('Figure02_A.csv')
a$model_label<-factor(a$model,levels=c('clinical_purity','purity','crude'),labels=c('Clinical + purity','Purity','Crude'))
a$signature<-factor(ifelse(a$celltype=='immune','Immune','Checkpoint'),levels=c('Immune','Checkpoint'))
p2A<-ggplot(a,aes(model_label,rho,color=signature,shape=signature))+
 geom_hline(yintercept=0,linetype=2,color='#8D9297',linewidth=.3)+
 geom_pointrange(aes(ymin=low,ymax=high),position=position_dodge(.48),linewidth=.4,size=.35)+
 coord_flip(ylim=c(-.36,.04))+scale_y_continuous(breaks=c(-.3,-.2,-.1,0))+
 scale_color_manual(values=COL[c('Immune','Checkpoint')],name=NULL)+
 scale_shape_manual(values=c(Immune=16,Checkpoint=17),name=NULL)+
 labs(title='TCGA signature associations',subtitle=paste0('Same patient set; n = ',unique(a$n)),x=NULL,y='Spearman / partial rho')+
 th+theme(legend.position='bottom',legend.margin=margin(0,0,0,0),legend.box.spacing=unit(0,'mm'))
b<-rd('Figure02_B.csv');b$target<-unname(short_cells[b$celltype]);b$method_label<-factor(b$method,levels=c('MCPcounter','xCell'),labels=c('MCP-counter','xCell'))
b$target<-factor(b$target,levels=rev(c('CD8 T','Cytotoxic','NK','Monocytic','Macrophages','Fibroblasts')))
p2B<-ggplot(b,aes(rho,target))+
 geom_vline(xintercept=0,linetype=2,color='#8D9297',linewidth=.3)+
 geom_segment(aes(x=low,xend=high,yend=target),linewidth=.4,color='#65717B')+
 geom_point(shape=16,size=1.5,color='#303B44')+
 facet_grid(method_label~.,scales='free_y',space='free_y',switch='y')+
 scale_x_continuous(limits=c(-.36,.20),breaks=c(-.3,-.15,0,.15))+
 labs(title='TCGA immune-cell estimates',subtitle=paste0('Clinical + purity; n = ',unique(b$n)),x='Partial rho (95% CI)',y=NULL)+
 th+theme(strip.placement='outside',strip.text.y.left=element_text(angle=90,size=9,face='bold'),panel.spacing.y=unit(1.5,'mm'),plot.margin=margin(4,6,13,19,'pt'))
c<-rd('Figure02_C.csv');c$target<-unname(short_cells[c$celltype]);c$column<-paste0(c$cohort,'/',c$method)
 columns<-c('GSE65904/MCPcounter','Hugo/MCPcounter','Hugo/EPIC')
 targets<-c('CD8 T','NK','Cytotoxic','Monocytic','Macrophages','Fibroblasts','CAFs')
 gridc<-expand.grid(column=columns,target=targets,stringsAsFactors=FALSE)
c<-merge(gridc,c,by=c('column','target'),all.x=TRUE,sort=FALSE)
c$column<-factor(c$column,levels=columns);c$target<-factor(c$target,levels=rev(targets))
c$text<-ifelse(is.na(c$rho),'NA',paste0(sprintf('%.2f',c$rho),ifelse(c$FDR<.05,'*','')))
p2C<-ggplot(c,aes(column,target,fill=rho))+geom_tile(color='white',linewidth=.4)+
 geom_text(aes(label=text),size=8.5/PT,family='Arial')+
 scale_fill_gradient2(low='#3C78A8',mid='white',high='#C45A49',midpoint=0,limits=c(-.8,.8),na.value='#D9DDE1',name='rho')+
 scale_x_discrete(labels=c('65904\nMCP\nn=214','Hugo\nMCP\nn=25','Hugo\nEPIC\nn=22'))+
 guides(fill=guide_colourbar(display='rectangles',barheight=unit(21,'mm'),barwidth=unit(3,'mm')))+
 labs(title='External immune associations',subtitle='* q < 0.05\nGrey NA: not returned by the method',x=NULL,y=NULL)+
 th+theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.position='right')
d<-rd('Figure02_D.csv');d$target<-factor(ifelse(grepl('CD8',d$celltype),'CD8 T','NK'),levels=c('CD8 T','NK'))
d$label<-paste0(ifelse(d$cohort=='GSE65904','65904',d$cohort),' / ',ifelse(d$method=='MCPcounter','MCP',d$method),' (',d$n,')')
d$label<-factor(d$label,levels=rev(unique(d$label)));d$y<-as.numeric(d$label)+ifelse(d$target=='CD8 T',.14,-.14)
p2D<-ggplot(d,aes(rho,y,color=target,shape=target))+
 geom_vline(xintercept=0,linetype=2,color='#8D9297',linewidth=.3)+
 geom_segment(aes(x=low,xend=high,yend=y),linewidth=.4)+geom_point(size=1.5)+
 scale_y_continuous(breaks=seq_along(levels(d$label)),labels=levels(d$label),expand=expansion(add=.45))+
 scale_x_continuous(breaks=c(-.5,0,.5))+
 scale_color_manual(values=c('CD8 T'='#3C78A8','NK'='#A39552'),name=NULL)+scale_shape_manual(values=c('CD8 T'=16,'NK'=15),name=NULL)+
 labs(title='Cross-cohort CD8 / NK effects',subtitle='TCGA: clinical + purity\nExternal: clinical covariates only',x='Partial rho (95% CI)',y=NULL)+
 th+theme(legend.position='bottom',legend.margin=margin(0,0,0,0),legend.box.spacing=unit(0,'mm'))
e<-rd('Figure02_E.csv');stopifnot(all(e$FDR>0),all(e$FDR<=1),nrow(e)==12)
paths<-c('HALLMARK_CHOLESTEROL_HOMEOSTASIS','REACTOME_CHOLESTEROL_BIOSYNTHESIS','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_INFLAMMATORY_RESPONSE')
e$path_label<-factor(e$pathway,levels=rev(paths),labels=rev(c('Cholesterol homeostasis (H)','Cholesterol biosynthesis (R)','IFN-gamma response (H)','Inflammatory response (H)')))
e$cohort_label<-factor(e$cohort,levels=c('TCGA','GSE65904','Hugo'),labels=c('TCGA\nn=441','GSE65904\nn=214','Hugo\nn=25'))
e$logq<- -log10(e$FDR);e$direction_label<-ifelse(e$NES>0,'+','-');e$significance<-ifelse(e$FDR>=.05,'ns','')
p2E<-ggplot(e,aes(cohort_label,path_label))+
 geom_point(aes(size=logq,fill=NES),shape=21,color='#535B60',stroke=.25)+
 geom_text(aes(label=direction_label),size=8.5/PT,family='Arial',color='#26323A')+
 geom_text(data=e[e$FDR>=.05,],aes(label='ns'),nudge_x=.22,hjust=0,size=8.5/PT,family='Arial')+
 scale_fill_gradient2(low='#3C78A8',mid='white',high='#C45A49',midpoint=0,limits=c(-4,4),name='NES')+
 scale_size_area(max_size=7.2,limits=c(0,max(e$logq)),breaks=c(1,3,5),name='-log10(q)')+
 scale_x_discrete(expand=expansion(add=c(.45,.65)))+
 guides(fill=guide_colourbar(display='rectangles',barheight=unit(20,'mm'),barwidth=unit(3,'mm')),size=guide_legend(override.aes=list(fill='#C9CED2')))+
 labs(title='Cholesterol and immune programmes',subtitle='Continuous-SQLE GSEA; H: Hallmark, R: Reactome; ns: q >= 0.05',x=NULL,y=NULL)+
 th+theme(legend.position='right',legend.box='vertical')
# FIGURE 3 --------------------------------------------------------------
short<-c('Mal'='Malignant','T'='T cells','T.CD8'='CD8 T','T.CD4'='CD4 T','T.cell'='Other T','B'='B cells','B.cell'='B cells','CAF'='CAF','Endothelial'='Endothelial','Endo.'='Endothelial','Macrophage'='Macrophages','NK'='NK','?'='Unclassified','Unclassified non-malignant'='Uncl. NM','Unresolved malignant status'='Unres. MS')
pal<-c('Malignant'='#C45A49','T cells'='#3C78A8','CD8 T'='#3C78A8','CD4 T'='#6E9CB9','Other T'='#8AADB9','CAF'='#E39B76','B cells'='#8064A2','Macrophages'='#9A816C','NK'='#A39552','Endothelial'='#398B7C','Unclassified'='#D9DDE1','Uncl. NM'='#D9DDE1','Unres. MS'='#B8BDC2')
shapes<-setNames(rep(16,length(pal)),names(pal));shapes[c('T cells','CD8 T','CD4 T','Other T')]<-17;shapes['CAF']<-15;shapes[c('Unclassified','Uncl. NM')]<-1;shapes['Unres. MS']<-4
umap_pairs<-list();cell_checks<-list()
for(co in c('GSE72056','GSE115978_New')){
 m<-rd(paste0(co,'_plot_cells.csv'));stopifnot(!anyDuplicated(m$cell),!anyNA(m$type_label))
 m$display<-unname(short[m$type_label]);stopifnot(!anyNA(m$display));m$display<-factor(m$display,levels=names(pal))
 if(co=='GSE72056')stopifnot(nrow(m)==4645,sum(m$type_label=='Unclassified non-malignant')==416) else stopifnot(nrow(m)==2987)
 xr<-range(m$UMAP1);yr<-range(m$UMAP2);xr<-xr+c(-1,1)*diff(xr)*.04;yr<-yr+c(-1,1)*diff(yr)*.04
 pbase<-theme_void(base_family='Arial',base_size=9)+theme(plot.title=element_text(size=10.5,face='bold',margin=margin(b=2)),plot.margin=margin(4,4,1,19,'pt'),legend.title=element_text(size=8.5),legend.text=element_text(size=8.5))
 core<-if(co=='GSE72056')c('Malignant','T cells','CAF') else c('Malignant','CD8 T','CAF')
 lab<-aggregate(cbind(UMAP1,UMAP2)~display,m[m$display%in%core,],median)
 u<-ggplot(m,aes(UMAP1,UMAP2,color=display,shape=display))+
 geom_point(size=.43,alpha=.8,stroke=.15)+scale_color_manual(values=pal,drop=FALSE)+scale_shape_manual(values=shapes,drop=FALSE)+
 geom_label_repel(data=lab,aes(label=display),color='#222222',fill=alpha('white',.85),size=9/PT,family='Arial',fontface='plain',label.size=0,box.padding=.25,point.padding=.12,min.segment.length=0,segment.color='#606971',segment.size=.2,seed=20261201,max.overlaps=Inf,show.legend=FALSE)+
 coord_equal(xlim=xr,ylim=yr,expand=FALSE)+labs(title=if(co=='GSE72056')'GSE72056 (4,645 cells)' else 'New-derived (2,987 cells)')+pbase+theme(legend.position='none')
 m<-m[order(m$sqle_expr),];unit<-if(co=='GSE72056')'log2(TPM/10 + 1)' else 'log1p(CPM)'
 f<-ggplot(m,aes(UMAP1,UMAP2))+
 geom_point(data=m[m$sqle_expr==0,],color='#E3E5E7',size=.43,shape=16)+
 geom_point(data=m[m$sqle_expr>0,],aes(color=sqle_expr),size=.48,alpha=1,shape=16)+
 scale_color_gradientn(colours=c('#E3E5E7','#E8D8F0','#B284C5','#762A83','#3F0F52'),values=c(0,.02,.35,.7,1),limits=c(0,max(m$sqle_expr)),name='SQLE')+
 guides(color=guide_colourbar(display='rectangles',barheight=unit(26,'mm'),barwidth=unit(3,'mm')))+
 coord_equal(xlim=xr,ylim=yr,expand=FALSE)+labs(title=paste('SQLE:',unit))+pbase+theme(legend.position='right',legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0))
 umap_pairs[[co]]<-list(u=u,f=f)
 cell_checks[[co]]<-data.frame(cohort=co,n=nrow(m),x_min=min(m$UMAP1),x_max=max(m$UMAP1),y_min=min(m$UMAP2),y_max=max(m$UMAP2),zero=sum(m$sqle_expr==0),positive=sum(m$sqle_expr>0))
}
write.csv(do.call(rbind,cell_checks),file.path(OUT,'quality','cell_display_counts.csv'),row.names=FALSE)
legend_data<-data.frame(x=1,y=seq_along(pal),label=factor(names(pal),levels=names(pal)))
legend_plot<-ggplot(legend_data,aes(x,y,color=label,shape=label))+geom_point(size=1.5)+scale_color_manual(values=pal,drop=FALSE,name=NULL)+scale_shape_manual(values=shapes,drop=FALSE,name=NULL)+guides(color=guide_legend(nrow=2,byrow=TRUE,override.aes=list(alpha=1,size=1.4)),shape=guide_legend(nrow=2,byrow=TRUE))+theme_void(base_family='Arial')+theme(legend.position='bottom',legend.text=element_text(size=8.5),legend.margin=margin(0,0,0,0),legend.key.width=unit(2.7,'mm'),legend.key.height=unit(3,'mm'),legend.spacing.x=unit(1,'mm'))
type_legend<-cowplot::get_legend(legend_plot)
DOT<-rd('Figure03_E.csv');DOT$display<-unname(short[DOT$type]);stopifnot(!anyNA(DOT$display))
# Five fixed representative genes in the main layout. All eight frozen genes are provided separately.
main_genes<-c('SQLE','HMGCR','FDFT1','LSS','DHCR24')
all_genes<-c('SQLE','HMGCR','HMGCS1','FDFT1','LSS','MSMO1','DHCR7','DHCR24')
make_dot<-function(co,genes=main_genes,show_y=TRUE){
 z<-DOT[DOT$cohort==co&DOT$gene%in%genes,];z$gene<-factor(z$gene,levels=genes);z$display<-factor(z$display,levels=rev(names(pal)))
 p<-ggplot(z,aes(gene,display,size=percent,color=mean))+geom_point()+
 scale_y_discrete(drop=FALSE)+scale_x_discrete(labels=function(x)ifelse(x=='SQLE',"<b style='color:#C45A49'>SQLE</b>",x))+
 scale_size_area(max_size=3.3,limits=c(0,100),breaks=c(25,50,100),guide='none')+
 scale_color_gradient(low='#E6E0ED',high='#5A226E',name='Mean')+
 guides(color=guide_colourbar(display='rectangles',barheight=unit(17,'mm'),barwidth=unit(2.7,'mm')))+
 labs(title=if(co=='GSE72056')'GSE72056: log2(TPM/10 + 1)' else 'New-derived: log1p(CPM)',x=NULL,y=NULL)+th+
 theme(plot.title=element_text(size=10,face='bold'),axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=ggtext::element_markdown(size=9,angle=0,hjust=.5),legend.position='right',plot.margin=margin(3,2,1,if(show_y)19 else 1,'pt'),legend.margin=margin(0,0,0,0))
 if(!show_y)p<-p+theme(axis.text.y=element_blank())
 p
}
size_dummy<-ggplot(DOT,aes(gene,type,size=percent))+geom_point(color='#68636D')+scale_size_area(max_size=3.3,limits=c(0,100),breaks=c(25,50,100),name='Detected cells (%)')+guides(size=guide_legend(nrow=1,title.position='left'))+theme_void(base_family='Arial')+theme(legend.position='bottom',legend.title=element_text(size=8.5),legend.text=element_text(size=8.5),legend.margin=margin(0,0,0,0),legend.key.width=unit(4,'mm'),legend.key.height=unit(3,'mm'))
size_legend<-get_legend(size_dummy)
dot_row<-plot_grid(make_dot('GSE72056'),make_dot('GSE115978_New',show_y=FALSE),nrow=1,rel_widths=c(.56,.44),align='h',axis='tb')
p3E<-plot_grid(dot_row,ggdraw()+draw_grob(size_legend),ncol=1,rel_heights=c(1,.11))
paired<-function(panel){
 q<-rd(paste0('Figure03_',panel,'_panel_data.csv'));s<-unique(q[,c('cohort','n','p','FDR','estimate','low','high','result_id')]);metric<-if(panel=='F')'positive' else 'chol15'
 q$compartment<-ifelse(q$group=='Malignant','Malignant',ifelse(q$cohort=='GSE72056','T cells','CD8+ T\ncells'))
 q$compartment<-factor(q$compartment,levels=c('T cells','CD8+ T\ncells','Malignant'))
 if(metric=='positive'){q$value<-100*q$value;s$estimate<-100*s$estimate;s$low<-100*s$low;s$high<-100*s$high}
 s$display_unit<-if(metric=='positive')'percentage points' else 'native normalized score';s$P_label<-fmt(s$p);s$q_label<-fmt(s$FDR);write.csv(s,file.path(OUT,'quality',paste0('Panel_',panel,'_annotation_values.csv')),row.names=FALSE)
 lab<-setNames(paste0(ifelse(s$cohort=='GSE72056','GSE72056','New-derived'),' (n=',s$n,')\nP=',fmt(s$p),'; q=',fmt(s$FDR),'\ndelta=',sprintf(if(metric=='positive')'%.1f pp' else '%.2f',s$estimate)),s$cohort)
 q$cohort<-factor(q$cohort,levels=c('GSE72056','GSE115978_New'))
 p<-ggplot(q,aes(compartment,value,group=unit))+geom_line(color='#D0D3D6',linewidth=.35)+geom_point(aes(color=group,shape=group),size=1.3)+
 scale_color_manual(values=c('Malignant'='#C45A49','T cells'='#3C78A8'),guide='none')+
 scale_shape_manual(values=c('Malignant'=16,'T cells'=17),guide='none')+
 facet_wrap(~cohort,nrow=1,scales=if(panel=='F')'free_x' else 'free',labeller=labeller(cohort=lab))+
 labs(title=if(panel=='F')'SQLE detection' else '15-gene cholesterol score',x=NULL,y=if(panel=='F')'Detected cells (%)' else 'Programme expression')+
 th+theme(strip.text=element_text(size=8.5,face='plain',lineheight=1.05),panel.spacing.x=unit(4,'mm'),plot.margin=margin(4,3,2,19,'pt'),axis.text.x=element_text(size=9),axis.title.y=element_text(size=9))
 if(panel=='F')p<-p+scale_y_continuous(limits=c(0,100),breaks=c(0,50,100),expand=expansion(mult=c(.02,.06))) else p<-p+scale_y_continuous(expand=expansion(mult=c(.08,.12)))
 p
}
p3F<-paired('F');p3G<-paired('G')
# Physical-layout assembly avoids inherited gtable alignment shrinking UMAP panels.
tagged<-function(p,label){ggdraw(p)+draw_plot_label(label,x=.006,y=.98,hjust=0,vjust=1,size=12.5,fontface='bold',family='Arial')}
page<-function(height,title,title_size=11.5){ggdraw()+theme(plot.background=element_rect(fill='white',color=NA))+draw_label(title,x=2/180,y=1-1.5/height,hjust=0,vjust=1,fontfamily='Arial',fontface='bold',size=title_size)}
put<-function(canvas,p,label,x,top,width,height,total){canvas+draw_plot(if(is.null(label))p else tagged(p,label),x=x/180,y=1-(top+height)/total,width=width/180,height=height/total)}
fig2<-page(225,'Context-dependent associations between SQLE and the immune microenvironment')
fig2<-put(fig2,p2A,'A',0,8,89,67,225);fig2<-put(fig2,p2B,'B',91,8,89,67,225)
fig2<-put(fig2,p2C,'C',0,77,89,79,225);fig2<-put(fig2,p2D,'D',91,77,89,79,225)
fig2<-put(fig2,p2E,'E',0,159,180,65,225)
make_fig3<-function(score_main=TRUE){
 H<-if(score_main)238 else 228
 p<-page(H,'Single-cell mapping of SQLE expression across malignant, stromal and immune cell populations.',title_size=10.5)
 p<-put(p,umap_pairs$GSE72056$u,'A',0,8,89,53,H);p<-put(p,umap_pairs$GSE72056$f,'B',91,8,89,53,H)
 p<-put(p,umap_pairs$GSE115978_New$u,'C',0,62,89,53,H);p<-put(p,umap_pairs$GSE115978_New$f,'D',91,62,89,53,H)
 p<-put(p,ggdraw()+draw_grob(type_legend),NULL,0,115,180,9,H)
 p<-put(p,p3E,'E',0,126,180,55,H)
 if(score_main){p<-put(p,p3F,'F',0,183,89,54,H);p<-put(p,p3G,'G',91,183,89,54,H)} else p<-put(p,p3F,'F',0,183,180,44,H)
 p
}
fig3<-make_fig3(FALSE) # Selected main-text layout: A-F only; same 180 x 228 mm panels.
# All devices receive the identical R object; no image is used as a plot input.
export_manifest<-list()
export<-function(object,stem,width_mm,height_mm){
 width_in<-width_mm/25.4;height_in<-height_mm/25.4
 cairo_pdf(paste0(stem,'.pdf'),width=width_in,height=height_in,family='Arial',onefile=TRUE);print(object);dev.off()
 svglite::svglite(paste0(stem,'.svg'),width=width_in,height=height_in,system_fonts=list(sans='Arial'));print(object);dev.off()
 nx<-round(width_in*600);ny<-round(height_in*600)
 ragg::agg_png(paste0(stem,'.png'),width=nx,height=ny,units='px',res=600,background='white');print(object);dev.off()
 ragg::agg_tiff(paste0(stem,'.tiff'),width=nx,height=ny,units='px',res=600,background='white',compression='lzw');print(object);dev.off()
 export_manifest[[length(export_manifest)+1]]<<-data.frame(stem=stem,width_mm=width_mm,height_mm=height_mm,pixels_x=nx,pixels_y=ny,dpi=600,pdf_device='cairo_pdf',svg_device='svglite',bitmap_device='ragg',font='Arial')
}

# Approved Figure 2 and supplementary score exports are preserved byte-for-byte.
preserve<-function(stem,width_mm,height_mm){
 for(ext in c('pdf','svg','png','tiff')){
  src<-file.path('phase_2_1_figures',paste0(stem,'.',ext));dst<-file.path(OUT,paste0(stem,'.',ext))
  stopifnot(file.copy(src,dst,overwrite=TRUE),identical(digest::digest(file=src,algo='sha256'),digest::digest(file=dst,algo='sha256')))
 }
 export_manifest[[length(export_manifest)+1]]<<-data.frame(stem=file.path(OUT,stem),width_mm=width_mm,height_mm=height_mm,pixels_x=round(width_mm/25.4*600),pixels_y=round(height_mm/25.4*600),dpi=600,pdf_device='cairo_pdf',svg_device='svglite',bitmap_device='ragg',font='Arial')
}
preserve('Figure02_final',180,225)
export(fig3,file.path(OUT,'Figure03_final'),180,228)
preserve('Supplementary_Figure03_cholesterol',180,70)
P2<-list(A=p2A,B=p2B,C=p2C,D=p2D,E=p2E)
P3<-list(A=umap_pairs$GSE72056$u,B=umap_pairs$GSE72056$f,C=umap_pairs$GSE115978_New$u,D=umap_pairs$GSE115978_New$f,E=p3E,F=p3F)
# Keep approved standalone panel PDFs; no unnecessary regeneration.
for(n in names(P2))file.copy(file.path('phase_2_1_figures','panels',paste0('Figure02_',n,'.pdf')),file.path(OUT,'panels',paste0('Figure02_',n,'.pdf')),overwrite=TRUE)
for(n in names(P3))file.copy(file.path('phase_2_1_figures','panels',paste0('Figure03_',n,'.pdf')),file.path(OUT,'panels',paste0('Figure03_',n,'.pdf')),overwrite=TRUE)

# Auditable display tables: only labels, missing-category layout, or visual unit conversions.
for(n in names(P2))write.csv(P2[[n]]$data,file.path(OUT,'data',paste0('Figure02_',n,'_display.csv')),row.names=FALSE)
write.csv(DOT[DOT$gene%in%main_genes,],file.path(OUT,'data','Figure03_E_display.csv'),row.names=FALSE)
write.csv(p3F$data,file.path(OUT,'data','Figure03_F_display_percent.csv'),row.names=FALSE)
write.csv(p3G$data,file.path(OUT,'data','Figure03_G_display_native.csv'),row.names=FALSE)
saveRDS(list(Figure02=fig2,Figure03=fig3,Supplementary_cholesterol=tagged(p3G,'A'),panels02=P2,panels03=P3),file.path(OUT,'plot_objects.rds'))

write.csv(do.call(rbind,export_manifest),file.path(OUT,'export_manifest.csv'),row.names=FALSE)
writeLines(c('Main DotPlot display genes:',paste(main_genes,collapse=', '),'Full frozen gene panel supplied separately:',paste(all_genes,collapse=', ')),file.path(OUT,'DotPlot_display_selection.txt'))

# Panel provenance and exact frozen test rows used in annotations.
source_manifest<-read.csv('phase_2/figure_data_manifest.csv',check.names=FALSE)
source_manifest<-source_manifest[source_manifest$style=='A',]
source_manifest$style<-NULL
source_manifest$display_variant<-'final'
source_manifest$local_source<-source_manifest$source
source_manifest$display_table<-ifelse(source_manifest$figure=='Figure02',paste0('data/Figure02_',source_manifest$panel,'_display.csv'),source_manifest$source)
source_manifest$display_table[source_manifest$figure=='Figure03'&source_manifest$panel=='E']<-'data/Figure03_E_display.csv'
source_manifest$display_table[source_manifest$figure=='Figure03'&source_manifest$panel=='F']<-'data/Figure03_F_display_percent.csv'
source_manifest$display_table[source_manifest$figure=='Figure03'&source_manifest$panel=='G']<-'data/Figure03_G_display_native.csv'

source_manifest$source_panel<-source_manifest$panel
sup<-source_manifest[source_manifest$figure=='Figure03'&source_manifest$panel=='G',]
sup$figure<-'Supplementary_Figure03_cholesterol';sup$panel<-'A';sup$display_variant<-'supplementary'
source_manifest<-source_manifest[!(source_manifest$figure=='Figure03'&source_manifest$panel=='G'),]
source_manifest<-rbind(source_manifest,sup)
write.csv(source_manifest,file.path(OUT,'figure_data_manifest.csv'),row.names=FALSE)

ids<-unique(unlist(strsplit(source_manifest$result_ids,';',fixed=TRUE)));ids<-ids[grepl('^P2_',ids)]
claims<-read.csv('phase_2/claim_level_results.csv',check.names=FALSE)
stopifnot(all(ids%in%claims$result_id))
write.csv(claims[claims$result_id%in%ids,],file.path(OUT,'data','annotation_results.csv'),row.names=FALSE)

writeLines(c(paste('LC_ALL environment:',Sys.getenv('LC_ALL')),paste('Effective locale:',Sys.getlocale())),file.path(OUT,'quality','locale_status.txt'));capture.output(sessionInfo(),file=file.path(OUT,'R_sessionInfo.txt'));capture.output(warnings(),file=file.path(OUT,'quality','R_warnings.txt'))
cat('Editorial refinement exported; Figure2 and supplementary figure preserved byte-for-byte. No new statistics.\n')
