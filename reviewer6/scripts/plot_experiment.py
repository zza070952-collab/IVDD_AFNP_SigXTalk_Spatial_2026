import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import numpy as np
import pandas as pd
from scipy import stats

NP='NP_matrix_marker_supported'
ST='disc_stromal_marker_supported'
IM='immune_marker_supported'
EN='endothelial_marker_supported'
MI='mixed_lineage_marker_support'
UN='unresolved_low_marker_support'
IDS=[NP,ST,IM,EN,MI,UN]
IDLAB={NP:'NP support',ST:'Disc stromal',IM:'Immune',EN:'Endothelial',MI:'Mixed',UN:'Unresolved'}
PAL={NP:'#168D9C',ST:'#DA9150',IM:'#8A6FA6',EN:'#6E98BD',MI:'#9A9A9A',UN:'#D9D9D9'}
DONS=['SP21.007','SP21.011','SP21.013','SP21.014','SP21.016','SP21.017','SP22.002','SP22.003']
TUD=['Tu_'+str(i) for i in range(1,9)]
MARKERS=['ACAN','COL2A1','SOX9','KRT19','COL1A1','DCN','PTPRC','LST1','CD3D','PECAM1','VWF']
COLORS=['#526578','#1C7F85','#BE6A32']
BATCH_MARKERS=['o','s','^','D']
GROUPS=['G1','G2','G3','G4','G5','G6']
GROUP_LABELS=['NC−','NC+','si1−','si1+','si2−','si2+']
SECONDARY_GENES=['PRSS23','CCN2','COL1A1','ACAN']
SECONDARY_CONTRASTS=['FN_siNC','FN_si1','FN_si2','interaction_si1','interaction_si2']
SOURCE_STATUS='INTERNAL_REVIEW_SOURCE_UNRESOLVED'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def json_value(obj):
    if isinstance(obj, np.ndarray): return [json_value(v) for v in obj.tolist()]
    if isinstance(obj, (np.integer,np.floating)): return json_value(obj.item())
    if isinstance(obj, dict): return {str(k):json_value(v) for k,v in obj.items()}
    if isinstance(obj, (list,tuple)): return [json_value(v) for v in obj]
    if isinstance(obj, float) and not np.isfinite(obj): return None
    return obj


def signature(obj):
    return hashlib.sha256(json.dumps(json_value(obj),sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def setup():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,
        'axes.labelsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,
        'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
        'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,
        'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','figure.facecolor':'white'})


def label(fig, ax, letter, title, xoffset=.055, title_offset=.015):
    box=ax.get_position()
    fig.text(max(.012,box.x0-xoffset),box.y1+title_offset,letter,fontsize=12,fontweight='bold',va='bottom')
    title_artist=fig.text(box.x0,box.y1+title_offset,title,fontsize=9,fontweight='bold',va='bottom')
    title_artist._qa_role='panel_title'


def add_panel(fig,box,letter,title):
    ax=fig.add_axes(box);label(fig,ax,letter,title);return ax


def draw_experiments(source):
    d=source['QPCR_BATCH_DELTACt'];c=source['QPCR_CONTRASTS_AND_CI'];bc=source['QPCR_BATCH_CONTRASTS'];cc=source['CCK8_BATCH_SUMMARY']
    fig=plt.figure(figsize=(180/25.4,203/25.4))
    # Reclaimed schematic height is distributed to six data axes; no empty slot remains.
    gs=fig.add_gridspec(3,2,height_ratios=[1,1,1.15],left=.12,right=.97,top=.94,bottom=.08,hspace=.84,wspace=.63)
    ax=fig.add_subplot(gs[0,0]);label(fig,ax,'A','ITGB1 transcript');x=np.arange(6)
    for i,g in enumerate(GROUPS):
        sub=d[(d.Gene=='ITGB1')&(d.Group_ID==g)].sort_values('Batch_ID');v=np.log2(sub.fold_vs_same_batch_G1.values)
        ax.scatter(i+np.linspace(-.1,.1,4),v,color=COLORS[i//2],marker='o' if i%2==0 else 's',s=15,zorder=3)
        ax.errorbar(i,v.mean(),yerr=stats.t.ppf(.975,3)*stats.sem(v),color='black',fmt='_',capsize=3,lw=.9)
    ax.axhline(0,color='.7',lw=.6);ax.set_xticks(x);ax.set_xticklabels(GROUP_LABELS,rotation=45,ha='right');ax.set_ylabel('log₂(fold vs batch G1)')
    ax=fig.add_subplot(gs[0,1]);label(fig,ax,'B','PLOD2 in all six groups')
    for b,sub in d[d.Gene=='PLOD2'].groupby('Batch_ID'):
        v=sub.set_index('Group_ID').loc[GROUPS,'fold_vs_same_batch_G1'];ax.plot(x,np.log2(v),color='.77',lw=.6,zorder=1)
    for i,g in enumerate(GROUPS):
        v=np.log2(d[(d.Gene=='PLOD2')&(d.Group_ID==g)].fold_vs_same_batch_G1);ax.scatter(np.full(4,i),v,color=COLORS[i//2],marker='o' if i%2==0 else 's',s=15,zorder=3)
    ax.axhline(0,color='.7',lw=.6);ax.set_xticks(x);ax.set_xticklabels(GROUP_LABELS,rotation=45,ha='right');ax.set_ylabel('log₂(fold vs batch G1)')
    ax=fig.add_subplot(gs[1,0]);label(fig,ax,'C','PLOD2 FN response by batch')
    for i,(b,sub) in enumerate(bc[(bc.gene=='PLOD2')&bc.contrast.isin(['FN_siNC','FN_si1','FN_si2'])].groupby('Batch_ID')):
        v=sub.set_index('contrast').loc[['FN_siNC','FN_si1','FN_si2'],'fold_ratio'];ax.plot(range(3),v,marker=BATCH_MARKERS[i],color='.35',lw=.8,ms=4,label=b)
    ax.axhline(1,color='.7',ls='--',lw=.7);ax.set_xticks(range(3));ax.set_xticklabels(['siNC','si1','si2']);ax.set_ylabel('FN / no added FN');ax.legend(ncol=2,handlelength=1,columnspacing=.5,loc='upper right');ax.set_ylim(.5,2.5)
    ax=fig.add_subplot(gs[1,1]);label(fig,ax,'D','Primary PLOD2 interactions')
    pc=c[(c.gene=='PLOD2')&c.contrast.str.startswith('interaction')].sort_values('contrast')
    for i,(_,r) in enumerate(pc.iterrows()):
        ax.errorbar(r.fold_ratio,1-i,xerr=[[r.fold_ratio-r.fold_CI95_low],[r.fold_CI95_high-r.fold_ratio]],fmt='o',color=COLORS[i+1],capsize=3,ms=5,lw=1.2)
        ax.text(.02,.82-i*.42,'Holm P = '+format(r.p_adjusted,'.3f'),transform=ax.transAxes,fontsize=8)
    ax.axvline(1,color='.5',ls='--',lw=.7);ax.set_yticks([1,0]);ax.set_yticklabels(['si1 / siNC','si2 / siNC']);ax.set_ylim(-.65,1.65);ax.set_xlim(.2,1.4);ax.set_xlabel('FN-response ratio of ratios (95% CI)')
    ax=fig.add_axes([.17,.075,.76,.20]);label(fig,ax,'E','Secondary transcript responses')
    sub=c[c.gene.isin(SECONDARY_GENES)];mat=sub.pivot(index='gene',columns='contrast',values='fold_ratio').loc[SECONDARY_GENES,SECONDARY_CONTRASTS];v=np.log2(mat.values)
    im=ax.imshow(v,aspect='auto',cmap='BrBG',norm=colors.TwoSlopeNorm(vmin=-1.5,vcenter=0,vmax=1.5))
    for i in range(4):
        for j in range(5):ax.text(j,i,format(v[i,j],'.2f'),ha='center',va='center',fontsize=8)
    ax.set_yticks(range(4));ax.set_yticklabels(SECONDARY_GENES);ax.set_xticks(range(5));ax.set_xticklabels(['FN NC','FN si1','FN si2','Int si1','Int si2'],rotation=0,ha='center')
    cb=fig.colorbar(im,ax=ax,fraction=.05,pad=.03);cb.set_label('log2 ratio')
    return fig
def cck(fig,ax,cc):
    for i,g in enumerate(GROUPS):
        sub=cc[cc.Group_ID==g];summ=sub.groupby('actual_read_hours_after_reseeding').ratio_vs_same_batch_time_G1.agg(['mean','sem']);ls='-' if i%2 else '--'
        ax.errorbar(summ.index,summ['mean'],yerr=summ['sem'],color=COLORS[i//2],linestyle=ls,lw=1,label=GROUP_LABELS[i],capsize=2)
        for b,q in sub.groupby('Batch_ID'):ax.scatter(q.actual_read_hours_after_reseeding+(int(b[-1])-2.5)*.45,q.ratio_vs_same_batch_time_G1,color=COLORS[i//2],marker='s' if i%2 else 'o',s=8,alpha=.75)
    ax.set_xticks([6,26,50]);ax.set_xlabel('Read time after reseeding (h)');ax.set_ylabel('Matched-blank OD450 / G1');ax.legend(ncol=6,loc='upper center',handlelength=1,columnspacing=.5);ax.set_ylim(.65,1.43)

from plot_depth import export,R
F=R/'06_experiment_power'
def read(name):return pd.read_csv(F/(name+'.tsv'),sep='\t')
if __name__=='__main__':
 setup()
 cc=read('cck8_batch_results')
 c=pd.concat([read('PLOD2_primary_statistics'),read('qPCR_supporting_and_exploratory_statistics')])
 src=dict(CCK8_BATCH_SUMMARY=cc,QPCR_CONTRASTS_AND_CI=c,QPCR_BATCH_CONTRASTS=read('all_batch_contrasts'),QPCR_BATCH_DELTACt=read('batch_deltaCt_recomputed'))
 f=draw_experiments(src)
 export(f,'Figure_6_revision')
 f=plt.figure(figsize=(180/25.4,177/25.4))
 curves=read('power_curve_data');sizes=read('power_planning_sample_sizes')
 for j,alpha in enumerate([.05,.025]):
  a=f.add_axes([.1+.49*j,.58,.37,.32])
  a.axhline(.8,c='#666666',lw=.6,ls='--')
  for i,(eff,z) in enumerate(curves[curves.alpha==alpha].groupby('effect',sort=False)):
   col=['#087F81','#C55B25','#18283D','#476382','#7891AA','#A2AAB4','#7D618D'][i]
   dz=z.d_z.iloc[0]
   a.plot(z.n,z.power,lw=1.7 if i<2 else .95,ls='-' if i<2 else '--',color=col,label=(f'D{i+1} ({dz:.2f})' if i<2 else f'{dz:g}'),zorder=10-i)
   if i<2:
    m=sizes[(sizes.alpha==alpha)&(sizes.effect==eff)].iloc[0]
    a.scatter(m.n_total,m.achieved_power,s=17,c=col,edgecolor='white',linewidth=.4,zorder=11)
  a.set(xlim=(3,60),ylim=(0,1.04),xticks=[4,10,20,30,40,50,60],xlabel='Total independent batches',ylabel='Marginal power')
  a.set_title(('A    Single contrast' if j==0 else 'B    Bonferroni planning')+f'   (α = {alpha:g})',loc='left',pad=10,fontweight='bold')
 f.legend(*a.get_legend_handles_labels(),loc='center',bbox_to_anchor=(.53,.465),ncol=7,frameon=False,columnspacing=1.1,title='Standardized paired effect size',title_fontsize=8)
 a=f.add_axes([.13,.085,.81,.27])
 cck(f,a,cc)
 a.set_title('C    CCK-8 metabolic signal (descriptive assessment)',loc='left',fontweight='bold',pad=10)
 export(f,'Figure_S8')

