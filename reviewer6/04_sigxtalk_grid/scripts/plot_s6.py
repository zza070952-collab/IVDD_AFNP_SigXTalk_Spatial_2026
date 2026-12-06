"""Run with python scripts/plot_s6.py from the directory containing the two grid TSVs.
Figure contract: a quantitative grid for the Frontiers revision. A and B show how
normalization changes the shares of one predicted path. C shows retention and its
rank in the context of overall and candidate path counts. Nine settings of one
pooled model provide no independent biological replicates. 180 x 145 mm, editable
PDF/SVG and 450 dpi PNG/TIFF. Source TSV values are never fitted or smoothed.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from PIL import Image
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
    'font.size':8,'axes.labelsize':8,'axes.linewidth':.75,'axes.spines.top':False,'axes.spines.right':False,
    'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'ytick.major.width':.65,'xtick.major.width':.65})
labels=['pa_cutoff','relative_max_cutoff']
def read(s):return pd.read_csv(s,sep='\t',float_precision='round_trip').set_index(labels,verify_integrity=True).sort_index()
counts=read('grid_summary_9combinations.tsv')
key=read('grid_key_ITGB1_HIF1A_PLOD2.tsv')
assert counts.index.equals(key.index) and len(key)==9 and (counts.key_path_status==key.status).all()
assert (counts.PLOD2_retained==key.filtered_rank_target_n).all() and (counts.n_retained==key.filtered_rank_global_n).all()
pa=[.5,.75,.9];rs=[.005,.01,.05]
colors=['#28738C','#C76530','#5B4E78']
markers=['o','s','^'];dark='#172E3D';mid='#54697B'
fig=plt.figure(figsize=(180/25.4,145/25.4),facecolor='white')
def title(x,y,L,label):
    fig.text(x,y,L,fontsize=11,weight='bold',color=dark,va='center')
    fig.text(x+.032,y,label,fontsize=9.2,weight='bold',color=dark,va='center')
title(.022,.895,'A','Fidelity within PLOD2')
title(.517,.895,'B','Specificity within ITGB1')
fig.text(.022,.959,'Predicted path   ITGB1 / HIF1A / PLOD2',fontsize=10,weight='bold',color=dark,va='center')
handles=[Line2D([0],[0],marker=mark,color=c,markersize=4.8,linewidth=1.1,label=f'PA > {p:.2f}')
         for c,mark,p in zip(colors,markers,pa)]
fig.legend(handles=handles,loc='center right',bbox_to_anchor=(.981,.959),ncol=3,
           borderaxespad=0,columnspacing=1.08,handletextpad=.5,handlelength=1.4,fontsize=8.1)
for x,what in [(.107,'fidelity'),(.606,'specificity')]:
    a=fig.add_axes([x,.604,.349,.234])
    for j,p in enumerate(pa):
        ks=key.loc[p].reindex(rs)
        assert ks['raw_'+what].nunique(dropna=False)==1
        val=np.array([ks['raw_'+what].iloc[0]]+list(ks['filtered_'+what]))*100
        # Categorical offsets separate markers for near-identical shares, with no change to values.
        a.plot(np.arange(4)+(j-1)*.14,val,marker=markers[j],color=colors[j],mec='white',
               mew=.5,ms=5.5,lw=1.12,zorder=3)
    a.set_xticks(np.arange(4),['Positive','0.005','0.01','0.05'])
    a.set(xlim=(-.35,3.35),ylim=(0,a.get_ylim()[1]*1.07),ylabel='Share of PRS sum (%)',
          xlabel='Positive PRS set or relative-max cutoff')
    a.yaxis.set_major_locator(MaxNLocator(4))
    a.grid(axis='y',lw=.5,color='#DAE1E5')
    a.tick_params(axis='both',labelsize=7.5,length=2.7)
title(.022,.488,'C','Retained paths and rank of ITGB1 / HIF1A / PLOD2')
a=fig.add_axes([.018,.070,.964,.38])
a.set_xlim(0,1);a.set_ylim(10.53,-1.9);a.axis('off')
def t(x,y,s,sz=7.55,bold=False,fg=dark,align='center',**kwargs):
    return a.text(x,y,s,fontsize=sz,ha=align,va='center',weight='bold' if bold else 'normal',color=fg,**kwargs)
groups=[(.008,.192,'Cutoff'),(.209,.748,'Retained paths'),(.775,.994,'PRS rank')]
for l,r,s in groups:
    t((l+r)/2,-1.52,s,8.1,True)
    a.plot([l,r],[-.94,-.94],lw=.64,color=mid,clip_on=False)
cols=[.043,.140,.336,.52,.61,.70,.824,.944]
for x,n in zip(cols,['PA >','Rel. max','All targets','PLOD2','CCN2','PRSS23','Overall','PLOD2']):
    t(x,-.24,n,7.4,True,mid)
cmap=LinearSegmentedColormap.from_list("counts",["#EFF5F7","#78B9C6"])
targetkeys=('PLOD2_retained','CCN2_retained','PRSS23_retained')
mx=counts[list(targetkeys)].max().max()
for i,p in enumerate(pa):
    t(cols[0],1.84+i*3.36,f'{p:.2f}',8.3,True,colors[i])
    for j,r in enumerate(rs):
        yy=.78+j*1.06+i*3.36
        row=counts.loc[p,r]; k=key.loc[p,r]
        orig=(p==.75 and r==.01)
        t(cols[1],yy,f'{r:g}'+(' *' if orig else ''),7.7,orig)
        a.add_patch(Rectangle((.212,yy-.278),.161*row.n_retained/counts.n_retained.max(),.556,
                             color=colors[i],alpha=.84,lw=0))
        t(.457,yy,f'{int(row.n_retained):,}',7.75,orig,align='right')
        for h,g in enumerate(targetkeys):
            v=row[g];xx=cols[3+h]
            a.add_patch(Rectangle((xx-.043,yy-.49),.086,.98,lw=0,
                                  facecolor=cmap(v/mx) if pd.notna(v) else '#EDEDED'))
            t(xx,yy,str(int(v)) if pd.notna(v) else 'NA',7.75,orig)
        if k.status=='RETAINED':
            t(cols[6],yy,str(int(k.filtered_rank_global)),7.75,orig)
            t(cols[7],yy,str(int(k.filtered_rank_target)),7.75,orig)
        else:
            t((cols[6]+cols[7])/2,yy,'Not retained',7.6,orig)
    if i!=2:a.plot([.008,.994],[yy+.62,yy+.62],lw=.5,color='#B7C5CE')
n=int(key.status.eq('RETAINED').sum())
fig.text(.026,.043,f'* Original setting.    Key path retained at {n} of 9 settings.    Rank 1 denotes the highest PRS.',color=mid,fontsize=7.8)
for ext in ('pdf','svg','png','tiff'):
    opts={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
    fig.savefig('Figure_S6.'+ext,dpi=450,facecolor='white',**opts)
print(sys.version,'matplotlib',mpl.__version__,'pandas',pd.__version__)
for ext in ('png','tiff'):
    with Image.open('Figure_S6.'+ext) as im:
        print(ext, im.size,im.info.get('dpi'))
        assert min(im.width/180,im.height/145)*25.4>=449
assert '<text' in Path('Figure_S6.svg').read_text(encoding='utf-8')
