# Original approved plotting definitions, isolated paths and export wrapper.
# No correlation test, Cox/Logistic model, bootstrap, GSEA or UMAP is recomputed.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
repo<-normalizePath(args[1],winslash='/',mustWork=TRUE)
dest<-normalizePath(args[2],winslash='/',mustWork=TRUE)
required<-c('ggplot2','cowplot','patchwork','ggrepel','scales','ragg','svglite','systemfonts','ggtext','digest')
missing<-required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))stop(paste('Install required R plotting packages:',paste(missing,collapse=', ')))
workspace<-file.path(dest,'workspace');dir.create(workspace,recursive=TRUE)
stage<-function(from,to){dir.create(to,recursive=TRUE,showWarnings=FALSE);fs<-list.files(from,full.names=TRUE);stopifnot(all(file.copy(fs,to,overwrite=FALSE,recursive=TRUE)))}
stage(file.path(repo,'data/phase211'),file.path(workspace,'phase_2_1_figures/data'))
stage(file.path(repo,'data/phase32'),file.path(workspace,'phase_3_2/figure_data'))
stage(file.path(repo,'results'),file.path(workspace,'phase_3_2/sources'))
for(d in c('Final_Figures','Supplementary_Figures','panels','quality'))dir.create(file.path(workspace,'phase_3_2',d),recursive=TRUE,showWarnings=FALSE)
previous<-getwd();on.exit(setwd(previous));setwd(workspace)
source(file.path(repo,'code/plotting/phase211_definitions.R'),local=TRUE)
full_dot<-plot_grid(make_dot('GSE72056',all_genes),make_dot('GSE115978_New',all_genes),ncol=1,rel_heights=c(1,1),align='v',axis='lr')
full_dot<-plot_grid(full_dot,ggdraw()+draw_grob(size_legend),ncol=1,rel_heights=c(1,.05))
export_public<-function(object,name,height){
 stem<-file.path(dest,name);w<-180/25.4;h<-height/25.4
 cairo_pdf(paste0(stem,'.pdf'),width=w,height=h,family='Arial');print(object);dev.off()
 if(Sys.getenv('SQLE_PUBLIC_PDF_ONLY')!='1'){
  svglite::svglite(paste0(stem,'.svg'),width=w,height=h,system_fonts=list(sans='Arial'));print(object);dev.off()
  ragg::agg_png(paste0(stem,'.png'),width=round(w*600),height=round(h*600),units='px',res=600,background='white');print(object);dev.off()
  ragg::agg_tiff(paste0(stem,'.tiff'),width=round(w*600),height=round(h*600),units='px',res=600,background='white',compression='lzw');print(object);dev.off()
 }
}
export_public(fig2,'Figure02_reproduced',225)
export_public(fig3,'Figure03_reproduced',228)
export_public(tagged(p3G,'A'),'SupplementaryS3_cholesterol_reproduced',70)
export_public(tagged(full_dot,'A'),'SupplementaryS4_full_DotPlot_reproduced',140)
# The Phase3.2 script exports Figure1/4 and S1/S2/S5/S6 from the same frozen CSVs.
Sys.setenv(SQLE_PHASE32_OUT=file.path(workspace,'phase_3_2'))
source(file.path(repo,'code/plotting/phase32_frozen_plots.R'),local=TRUE)
capture.output(sessionInfo(),file=file.path(dest,'R_sessionInfo.txt'))
capture.output(warnings(),file=file.path(dest,'R_warnings.txt'))
cat('All requested displays built from frozen CSVs. Models and coordinates were not refitted.\n')
