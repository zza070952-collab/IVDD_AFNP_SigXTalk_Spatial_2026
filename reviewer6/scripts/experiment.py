"""Batch-level numerical analysis of supplied Ct/OD, source status independent."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

STATUS='INTERNAL_REVIEW_SOURCE_UNRESOLVED'
def adjust(p,method):
 p=np.asarray(p,float);order=np.argsort(p);out=np.empty(len(p));q=p[order];n=len(p)
 if method=='Holm':v=np.maximum.accumulate(q*(n-np.arange(n)))
 else:v=np.minimum.accumulate((q*n/np.arange(1,n+1))[::-1])[::-1]
 out[order]=np.minimum(1,v);return out
def summarize(vals):
 v=np.asarray(vals,float);v=v[np.isfinite(v)];n=len(v);mean=float(v.mean());se=float(stats.sem(v));ci=stats.t.interval(.95,n-1,loc=mean,scale=se);p=float(stats.ttest_1samp(v,0).pvalue)
 return dict(n_batches=n,mean_deltaCt_contrast=mean,deltaCt_CI95_low=ci[0],deltaCt_CI95_high=ci[1],fold_ratio=2**(-mean),fold_CI95_low=2**(-ci[1]),fold_CI95_high=2**(-ci[0]),p_two_sided=p,df=n-1)

import openpyxl,sys,hashlib,scipy,platform,time
start=time.monotonic()
cleaned,rawsource,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
print(platform.python_version(),pd.__version__,scipy.__version__,np.__version__,openpyxl.__version__,sys.argv)
def save(t,name):
 pd.DataFrame(t).to_csv(out/name,index=False,sep='\t',na_rep='NA')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
files=[cleaned,rawsource]
hashes=[sha(f) for f in files]
w,rawbook=[openpyxl.load_workbook(f,read_only=True,data_only=True) for f in files]
def table(s,n):
 rows=list(w[s].values);header=[v for v in rows[4] if v]
 return pd.DataFrame([dict(zip(header,row)) for row in rows[5:] if len(row)>n and row[0] and row[n]])
q=table('Raw_qPCR_Ct',13);cells=table('Raw_CCK8_OD450',12)
original=table('Batch_Results_Statistics',7)
original=original[original.Record_type.str.contains('qPCR_|CCK8_',na=False)]
audit=[]
def check(k,x):
 audit.append(dict(check=k,observed=str(x),status='PASS'))
assert q.Sample_type.value_counts().to_dict()=={'Sample':576,'NTC':24,'NoRT':32}
assert cells.Well_type.value_counts().to_dict()=={'Cells':216,'Blank':72}
assert q[q.Sample_type!='Sample'].Raw_Ct.isna().all()
assert (q[q.Sample_type!='Sample'].Cq_status=='Undetermined').all()
for frame,col in [(q,'Raw_Ct'),(cells,'Raw_OD450')]:
 assert not frame.duplicated(['Plate_ID','Well']).any()
 assert not frame.duplicated(['Source_sheet','Source_excel_row']).any()
 for sheet,z in frame.groupby('Source_sheet'):
  rows=list(rawbook[sheet].values)
  for item in z.to_dict('records'):
   prior=dict(zip(rows[0],rows[int(item['Source_excel_row'])-1]))
   for field in [col,'Well','Plate_ID','Batch_ID','Group_ID','Tech_rep']:
    a,b=prior[field],item[field]
    assert a==b or ((pd.isna(a) or a in ['Undetermined','NA']) and (pd.isna(b) or b=='NA')),(sheet,field,a,b)
 check(col+' source rows and wells matched',len(frame))
for k,n in q.Sample_type.value_counts().items():check(k,n)
for k,n in cells.Well_type.value_counts().items():check(k,n)
for z,keys in [(q[q.Sample_type=='Sample'],['Batch_ID','Group_ID','Gene']), (cells[cells.Well_type=='Cells'],['Batch_ID','Group_ID','FN_hours']), (cells[cells.Well_type=='Blank'],['Blank_key'])]:
 assert all(set(r.Tech_rep)=={1,2,3} and len(r)==3 for _,r in z.groupby(keys))
sample=q[q.Sample_type=='Sample']
assert sample.Sample_ID.nunique()==24 and sample.groupby(['Batch_ID','Group_ID']).Sample_ID.nunique().max()==1
assert set(sample.Batch_ID)=={'B01','B02','B03','B04'}
assert set(sample.Group_ID)==set('G'+str(i) for i in range(1,7))
assert set(sample.Gene)=={'RPLP0','TBP','PLOD2','ITGB1','PRSS23','CCN2','COL1A1','ACAN'}
assert cells.Raw_OD450.notna().all() and (cells.Actual_read_hours==cells.FN_hours+2).all()
assert cells[cells.Well_type=='Cells'].Culture_ID.nunique()==24
check('distinct batch-group samples, complete triplicates',24)
check('control Ct missing and excluded',56)
# Reuse the numeric V4 implementation. No other workbook content is exported.
def calculate(q,cells):
 def save(frame,name):pass
 s=q[q.Sample_type=='Sample'].copy();s['Ct_numeric']=pd.to_numeric(s.Raw_Ct,errors='coerce');assert s.Ct_numeric.notna().all();assert len(s)==4*6*8*3
 means=s.groupby(['Batch_ID','Group_ID','siRNA','FN_condition','Gene'],as_index=False).agg(mean_Ct=('Ct_numeric','mean'),technical_n=('Ct_numeric','size'),technical_sd=('Ct_numeric','std'),technical_min=('Ct_numeric','min'),technical_max=('Ct_numeric','max'))
 assert means.technical_n.eq(3).all();save(means,'QPCR_TECHNICAL_MEANS.tsv')
 keys=['Batch_ID','Group_ID'];refs=means[means.Gene.isin(['RPLP0','TBP'])].pivot(index=keys,columns='Gene',values='mean_Ct').reset_index();refs['mean_reference_Ct']=(refs.RPLP0+refs.TBP)/2
 d=means[~means.Gene.isin(['RPLP0','TBP'])].merge(refs,on=keys,validate='many_to_one');d['deltaCt']=d.mean_Ct-d.mean_reference_Ct
 g1=d[d.Group_ID=='G1'][['Batch_ID','Gene','deltaCt']].rename(columns={'deltaCt':'same_batch_G1_deltaCt'});d=d.merge(g1,on=['Batch_ID','Gene'],validate='many_to_one');d['deltaDeltaCt']=d.deltaCt-d.same_batch_G1_deltaCt;d['fold_vs_same_batch_G1']=2**(-d.deltaDeltaCt);save(d,'QPCR_BATCH_DELTACt.tsv')
 contrasts=[];batchcontrasts=[]
 for gene,sub in d.groupby('Gene'):
  mat=sub.pivot(index='Batch_ID',columns='Group_ID',values='deltaCt');fn={'FN_siNC':mat.G2-mat.G1,'FN_si1':mat.G4-mat.G3,'FN_si2':mat.G6-mat.G5};fn.update({'interaction_si1':fn['FN_si1']-fn['FN_siNC'],'interaction_si2':fn['FN_si2']-fn['FN_siNC']})
  if gene=='ITGB1':fn.update({'KD_si1_noFN':mat.G3-mat.G1,'KD_si1_FN':mat.G4-mat.G2,'KD_si2_noFN':mat.G5-mat.G1,'KD_si2_FN':mat.G6-mat.G2})
  for name,vals in fn.items():
   kind='primary_Holm2' if gene=='PLOD2' and name.startswith('interaction') else ('secondary_BH20' if gene in ['PRSS23','CCN2','COL1A1','ACAN'] else 'supporting_unadjusted')
   r=dict(gene=gene,contrast=name,family=kind,**summarize(vals));contrasts.append(r)
   for batch,value in vals.items():batchcontrasts.append(dict(gene=gene,contrast=name,Batch_ID=batch,deltaCt_contrast=value,fold_ratio=2**(-value),family=kind))
 c=pd.DataFrame(contrasts);c['p_adjusted']=np.nan;c['adjustment']='none_supporting'
 for family,method in [('primary_Holm2','Holm'),('secondary_BH20','BH')]:
  mask=c.family==family;c.loc[mask,'p_adjusted']=adjust(c.loc[mask,'p_two_sided'],method);c.loc[mask,'adjustment']=method+'_'+str(mask.sum())
 assert (c.family=='primary_Holm2').sum()==2;assert (c.family=='secondary_BH20').sum()==20
 save(c,'QPCR_CONTRASTS_AND_CI.tsv');save(pd.DataFrame(batchcontrasts),'QPCR_BATCH_CONTRASTS.tsv')
 cells['Raw_OD450']=pd.to_numeric(cells.Raw_OD450,errors='raise');blank=cells[cells.Well_type=='Blank'].groupby(['Batch_ID','FN_hours','FN_condition','Plate_ID','Blank_key'],as_index=False).agg(matched_blank_mean_OD450=('Raw_OD450','mean'),blank_n=('Raw_OD450','size'))
 assert len(blank)==24 and blank.blank_n.eq(3).all()
 cc=cells[cells.Well_type=='Cells'].merge(blank,on=['Batch_ID','FN_hours','FN_condition','Plate_ID','Blank_key'],validate='many_to_one');cc['corrected_OD450']=cc.Raw_OD450-cc.matched_blank_mean_OD450;cc['actual_read_hours_after_reseeding']=cc.FN_hours+2;save(cc,'CCK8_BLANK_CORRECTED.tsv');save(blank,'CCK8_MATCHED_BLANKS.tsv')
 cb=cc.groupby(['Batch_ID','Group_ID','siRNA','FN_condition','FN_hours','actual_read_hours_after_reseeding'],as_index=False).agg(mean_corrected_OD450=('corrected_OD450','mean'),tech_n=('corrected_OD450','size'),mean_raw_OD450=('Raw_OD450','mean'),matched_blank_mean_OD450=('matched_blank_mean_OD450','first'))
 ref=cb[cb.Group_ID=='G1'][['Batch_ID','FN_hours','mean_corrected_OD450']].rename(columns={'mean_corrected_OD450':'same_batch_time_G1_corrected_OD450'});cb=cb.merge(ref,on=['Batch_ID','FN_hours'],validate='many_to_one');cb['ratio_vs_same_batch_time_G1']=cb.mean_corrected_OD450/cb.same_batch_time_G1_corrected_OD450
 own4=cb[cb.FN_hours==4][['Batch_ID','Group_ID','mean_corrected_OD450']].rename(columns={'mean_corrected_OD450':'own_group_4h_corrected_OD450'});cb=cb.merge(own4,on=['Batch_ID','Group_ID'],validate='many_to_one');cb['ratio_vs_own_4h']=cb.mean_corrected_OD450/cb.own_group_4h_corrected_OD450
 assert cb.tech_n.eq(3).all();assert len(cb)==72;save(cb,'CCK8_BATCH_SUMMARY.tsv')
 return means,d,c,pd.DataFrame(batchcontrasts),blank,cc,cb
means,d,c,bc,blank,cc,cb=calculate(q,cells)
assert np.max(abs(cc.Matched_blank_mean_OD450-cc.matched_blank_mean_OD450))<1e-12
check('nonpositive corrected OD retained',int((cc.corrected_OD450<=0).sum()))
check('max technical Ct SD',means.technical_sd.max())
check('controls / source IDs / no duplicated plate-well','verified')
c=c.merge(bc.groupby(['gene','contrast']).deltaCt_contrast.std().rename('SD_D').reset_index(),on=['gene','contrast'])
c['SE_D']=c.SD_D/2;c['t']=c.mean_deltaCt_contrast/c.SE_D;c['source_status']=STATUS
primary=c[c.family=='primary_Holm2'].copy()
primary['d_z']=primary.mean_deltaCt_contrast.abs()/primary.SD_D.where(primary.SD_D>0)
# Compare the complete saved numeric statistics sheet by its field keys.
tables={'qPCR_technical_summary':means.set_index(['Batch_ID','Group_ID','Gene']),
 'qPCR_batch_result':d.set_index(['Batch_ID','Group_ID','Gene']),
 'qPCR_batch_contrast':bc.set_index(['Batch_ID','gene','contrast']),
 'qPCR_contrast_statistics':c.set_index(['gene','contrast']),
 'CCK8_batch_result':cb.set_index(['Batch_ID','Group_ID','FN_hours'])}
diff=[]
for row in original.itertuples():
 k=row.Record_type;key=(row.Batch_ID,row.Group_ID,row.Gene)
 if k=='CCK8_batch_result':key=(row.Batch_ID,row.Group_ID,int(row.Contrast.split('_')[1][:-1]))
 if k=='qPCR_batch_contrast':key=(row.Batch_ID,row.Gene,row.Contrast)
 if k=='qPCR_contrast_statistics':key=(row.Gene,row.Contrast)
 ref=tables[k].loc[key];pairs=[(row.Value,ref[row.Measure])]
 if k=='qPCR_contrast_statistics':
  p='fold' if row.Measure=='fold_ratio' else 'deltaCt'
  pairs+= [(row.CI95_low,ref[p+'_CI95_low']),(row.CI95_high,ref[p+'_CI95_high']),(row.P_two_sided,ref.p_two_sided),(row.P_adjusted,ref.p_adjusted)]
 for a,b in pairs:
  if pd.isna(a) or a=='NA':assert pd.isna(b);continue
  diff.append(abs(float(a)-float(b)))
assert len(original)==1660 and max(diff)<1e-10,(len(original),max(diff))
check('original statistics rows compared',len(original));check('largest absolute difference',max(diff))
def power(d,n,alpha):
 crit=stats.t.isf(alpha/2,n-1);nc=d*np.sqrt(n)
 with np.errstate(divide='ignore',invalid='ignore'):
  p=stats.nct.sf(crit,n-1,nc)+stats.nct.cdf(-crit,n-1,nc)
 # T squared is noncentral F. Verify both tails even at near-unit power.
 pf=stats.ncf.sf(crit*crit,1,n-1,nc*nc)
 assert np.isfinite(p) and abs(p-pf)<1e-9
 return p
sizes=[];curves=[]
for label,dz in list(zip(primary.contrast,primary.d_z))+[('fixed_'+str(z),z) for z in [.5,.75,1,1.25,1.5]]:
 for alpha in [.05,.025]:
  if not np.isfinite(dz) or dz==0:continue
  n=2
  while power(dz,n,alpha)<.8:n+=1
  row=dict(effect=label,d_z=dz,alpha=alpha,target_power=.8,n_total=n,achieved_power=power(dz,n,alpha),previous_power=power(dz,n-1,alpha) if n>2 else np.nan)
  assert row['previous_power']<.8<=row['achieved_power']
  sizes.append(row)
  for j in range(4,max(n,60)+1):curves.append(dict(effect=label,d_z=dz,alpha=alpha,n=j,power=power(dz,j,alpha)))
check('minimum planning n verified for both alpha levels',len(sizes))
for name,frame in [('batch_deltaCt_recomputed',d),('technical_Ct',means),('all_batch_contrasts',bc),('PLOD2_primary_batch_contrasts',bc[bc.family=='primary_Holm2']),('PLOD2_primary_statistics',primary),('qPCR_supporting_and_exploratory_statistics',c[c.family!='primary_Holm2']),('power_planning_effect_sizes',primary[['contrast','n_batches','mean_deltaCt_contrast','SD_D','deltaCt_CI95_low','deltaCt_CI95_high','d_z']]),('power_planning_sample_sizes',sizes),('power_curve_data',curves),('cck8_batch_results',cb),('cck8_matched_blanks',blank),('cck8_group_summary',cb.groupby(['Group_ID','actual_read_hours_after_reseeding']).ratio_vs_same_batch_time_G1.agg(['mean','sem','size']).reset_index())]:
 save(frame,name+'.tsv')
assert hashes==[sha(f) for f in files]
check('source hashes unchanged',True)
save(audit,'BASELINE_CHECK.tsv')
for item in ['instrument exports, efficiency and melt curves','validated reference stability','independent ITGB1 c3 amplicon','ITGB1/PLOD2 protein','primary NP donors']:
 audit.append(dict(check=item,observed='NOT_RECEIVED',status='BLOCKED'))
save(audit,'qpcr_source_audit.tsv')
save([dict(path=str(f),bytes=f.stat().st_size,sha256=h,dimensions='632 Ct and 288 OD records') for f,h in zip(files,hashes)],'INPUT_MANIFEST.tsv')
print('PASS',len(original),max(diff),sizes[:4],time.monotonic()-start)

