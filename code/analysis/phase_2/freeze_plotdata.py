from pathlib import Path
import pandas as pd,numpy as np,hashlib
O=Path('phase_2');R=O/'results';D=O/'data';claims=[]
def add(df,source,family,grade):
 df=df.copy();df['source_file']=source;df['analysis_family']=family;df['grade']=grade
 keys=[c for c in ['cohort','method','celltype','model','pathway','analysis','metric','min_cells','sensitivity','comparison'] if c in df]
 df['result_id']=['P2_'+hashlib.sha256(('field:'+family+'|'+ '|'.join(str(row.get(c,'')) for c in keys)).encode()).hexdigest()[:12] for _,row in df.iterrows()]
 claims.append(df);return df
T=add(pd.read_csv(R/'TCGA_immune_results.csv'),'results/TCGA_immune_results.csv','TCGA_immune','B')
X=add(pd.read_csv(R/'external_all_available_CI.csv'),'results/external_all_available_CI.csv','external_all_immune','B')
Y=add(pd.read_csv(R/'external_immune_CI.csv'),'results/external_immune_CI.csv','external_same_set_immune','B')
A=T[T.method.eq('signature')].copy();A.to_csv(D/'Figure02_A.csv',index=False)
targets={'MCPcounter':['CD8 T cells','NK cells','Cytotoxic lymphocytes','Fibroblasts','Monocytic lineage'],'xCell':['CD8+ T-cells','NK cells','Fibroblasts','Macrophages']}
B=T[(T.model=='clinical_purity')&T.apply(lambda r:r.celltype in targets.get(r.method,[]),axis=1)].copy();B.to_csv(D/'Figure02_B.csv',index=False)
ct=['CD8 T cells','NK cells','Cytotoxic lymphocytes','Fibroblasts','Monocytic lineage','CD8_Tcells','NKcells','CAFs','Macrophages']
C=X[X.celltype.isin(ct)].copy();C.to_csv(D/'Figure02_C.csv',index=False)
Dr=Y[(Y.model=='clinical')&Y.celltype.isin(['CD8 T cells','NK cells','CD8_Tcells','NKcells'])].copy()
Dt=T[(T.model=='clinical_purity')&((T.method.eq('MCPcounter')&T.celltype.isin(['CD8 T cells','NK cells']))|(T.method.eq('xCell')&T.celltype.isin(['CD8+ T-cells','NK cells'])))].copy();pd.concat([Dt,Dr],ignore_index=True).to_csv(D/'Figure02_D.csv',index=False)
gseas=[]
for co,path in [('TCGA',R/'GSEA_TCGA.csv'),('GSE65904',Path('phase_1_2/results/GSEA_GSE65904.csv')),('Hugo',Path('phase_1_2/results/GSEA_Hugo.csv'))]:
 q=pd.read_csv(path);q['cohort']=co;q['p']=q.pval;q['FDR']=q.padj;q=add(q,str(path),'GSEA','C');gseas.append(q)
g=pd.concat(gseas);names=['HALLMARK_CHOLESTEROL_HOMEOSTASIS','REACTOME_CHOLESTEROL_BIOSYNTHESIS','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_INFLAMMATORY_RESPONSE'];g[g.pathway.isin(names)].to_csv(D/'Figure02_E.csv',index=False)
sc=add(pd.read_csv('phase_1_2/results/sc_patient_results.csv'),'phase_1_2/results/sc_patient_results.csv','SC_paired','B');sc[(sc.min_cells==10)&sc.metric.isin(['positive','chol15'])].to_csv(D/'Figure03_pair_stats.csv',index=False)
for co in ['GSE72056','GSE115978_New']:
 m=pd.read_csv(D/f'{co}_cell_metadata.csv');c=pd.read_csv(D/f'{co}_UMAP_coordinates.csv');assert m.cell.equals(c.cell);m['UMAP1']=c.UMAP1;m['UMAP2']=c.UMAP2;m.to_csv(D/f'{co}_plot_cells.csv',index=False)
for file,fam,gr in [('malignant_intrinsic_results.csv','malignant_intrinsic','C'),('tissue_finite_review.csv','tissue_review','B')]:add(pd.read_csv(R/file),'results/'+file,fam,gr)
a=pd.concat(claims,ignore_index=True);assert a.result_id.is_unique;a.to_csv(O/'updated_statistical_results.csv',index=False);a.to_csv(O/'claim_level_results.csv',index=False)
# Every panel has a single frozen source table or a declared source pair; IDs refer to tests, not cell-level P-values.

# Single frozen source file per composite descriptive/paired panel.
dotframes=[]
for co in ['GSE72056','GSE115978_New']:
 q=pd.read_csv(D/f'{co}_dotplot_genes.csv');q['native_unit']='log2(TPM/10+1)' if co=='GSE72056' else 'log1pCPM';dotframes.append(q)
pd.concat(dotframes).to_csv(D/'Figure03_E.csv',index=False)
for panel,metric in [('F','positive'),('G','chol15')]:
 obs=[]
 for co in ['GSE72056','GSE115978_New']:
  q=pd.read_csv(f'phase_1_2/results/{co}_{metric}_min10_pairs.csv');tc='T' if co=='GSE72056' else 'T.CD8';test=sc[(sc.cohort==co)&(sc.metric==metric)&(sc.min_cells==10)].iloc[0]
  for group,col in [('T cells',tc),('Malignant','Mal')]:
   z=pd.DataFrame({'cohort':co,'unit':q.unit,'group':group,'value':q[col]})
   for field in ['result_id','n','estimate','low','high','p','FDR']:z[field]=test[field]
   obs.append(z)
 pd.concat(obs).to_csv(D/f'Figure03_{panel}_panel_data.csv',index=False)

manifest=[]
for fig,panels in [(2,list('ABCDE')),(3,list('ABCDEFG'))]:
 for style in ['A','B']:
  for panel in panels:
   if fig==2:
    path=f'data/Figure02_{panel}.csv';q=pd.read_csv(O/path);ids=';'.join(q.result_id.astype(str));method='partial/Spearman correlation' if panel!='E' else 'continuous-SQLE pre-ranked GSEA;MSigDB2025.1.Hs';n=';'.join(map(str,sorted(q.n.unique())))
   elif panel in 'ABCD':
    co='GSE72056' if panel in 'AB' else 'GSE115978_New';path=f'data/{co}_plot_cells.csv';ids='DESCRIPTIVE_COORDINATES_NO_TEST';method='frozen real UMAP coordinates;published annotation' if panel in 'AC' else 'same coordinates;observed SQLE native normalized scale';n=str(len(pd.read_csv(O/path)))
   elif panel=='E':path='data/Figure03_E.csv';ids='DESCRIPTIVE_DOT_MEANS_NO_TEST';method='all cells by annotated type;area=detection percentage;color=native mean';n='4645;2987'
   else:
    metric='positive' if panel=='F' else 'chol15';path=f'data/Figure03_{panel}_panel_data.csv';q=sc[(sc.min_cells==10)&(sc.metric==metric)];ids=';'.join(q.result_id);method='paired Wilcoxon;>=10 cells each compartment;2000-unit bootstrap;BH over18 tests';n='10;8'
   manifest.append(dict(figure=f'Figure{fig:02}',style=style,panel=panel,source=path,result_ids=ids,method=method,n=n))
pd.DataFrame(manifest).to_csv(O/'figure_data_manifest.csv',index=False)
print('claims',len(a),'panels',len(manifest))
