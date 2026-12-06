from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[1]
E=R/'05_spatial_depth';G=R/'07_figures'
G.mkdir(exist_ok=True)
def read(name):return pd.read_csv(E/(name+'.tsv'),sep='\t')
freq=read('depth_structure_direction_frequency');ref=read('original_single_seed_reproduction')
summary=read('depth_aggregate_summary').query('scope=="MAIN"').set_index('depth')
def export(fig,name):
 for ext in ['svg','pdf','tiff','png']:
  fig.savefig(G/(name+'.'+ext),dpi=600 if ext=='tiff' else 300,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
 plt.close(fig)
def panel5(ax):
 x=freq.query('depth==100 and main_included').merge(ref[['disc','sampled']],on='disc')
 z=summary.loc[100]
 x=pd.concat([x,pd.DataFrame([dict(disc='Mean',original=z.original,sampled=x.sampled.mean(),mean=z.sampled_mean,sd=z.sampled_sd)])],ignore_index=True)
 x[['disc','original','sampled','mean','sd']].to_csv(E/'Figure5E_plot_data.tsv',sep='\t',index=False)
 y=np.arange(len(x))[::-1]
 ax.axvline(0,lw=.6,color='.6');ax.axhspan(-.45,.45,color='#EEF3F4')
 ax.scatter(x.original,y,marker='D',s=13,c='#55667D',label='Original',zorder=4)
 ax.scatter(x.sampled,y+.18,s=14,marker='^',color='#BB5926',label='Single',zorder=5)
 ax.errorbar(x['mean'],y-.13,xerr=x.sd,fmt='o',ms=3,capsize=1.8,lw=.9,color='#137D78',label='Mean ± SD')
 ax.set(yticks=y,yticklabels=x.disc.str.replace('_',' '),ylim=(-.55,len(y)-.35),xlim=(-.11,.29),xticks=[-.1,0,.1,.2],xlabel='GEP2 NP − AF')
 ax.legend(loc='upper center',bbox_to_anchor=(.45,-.25),ncol=3,columnspacing=.65,handletextpad=.28,handlelength=1.2,frameon=False,fontsize=8)
 ax.spines[['top','right']].set_visible(False)
if __name__=='__main__':
 plt.rcParams.update({'font.size':8,'axes.titlesize':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42,'legend.frameon':False})
 f=plt.figure(figsize=(100/25.4,92/25.4))
 a=f.add_axes([.2,.28,.74,.58]);panel5(a);a.set_title('E    Depth matching at 100 UMI/bin',loc='left',pad=9)
 export(f,'Figure_5E_revision')
 f=plt.figure(figsize=(180/25.4,170/25.4))
 a=f.add_axes([.1,.62,.37,.27]);b=f.add_axes([.64,.62,.33,.27])
 dep=summary.index.to_numpy();i=np.arange(4)
 a.bar(i-.17,summary.eligible_NP,.34,color='#137D78',label='NP core')
 a.bar(i+.17,summary.eligible_AF,.34,color='#CB7637',label='AF cores')
 for x,n,m in zip(i,summary.eligible_NP,summary.eligible_AF):
  for pos,k in [(x-.17,n),(x+.17,m)]:a.text(pos,k+5,str(k),ha='center')
 a.set(xticks=i,xticklabels=dep,xlabel='UMI/bin',ylabel='Bins at or above depth',ylim=(0,290))
 a.legend(ncol=2,loc='upper left',bbox_to_anchor=(-.07,-.28))
 a.set_title('A    Bin eligibility across eight structures',loc='left',pad=10,fontsize=9)
 seeds=read('depth_seed_summary').query('scope=="MAIN"')
 for j,d in enumerate(dep):
  r=summary.loc[d];q=seeds[seeds.depth==d].sampled.dropna()
  if len(q):
   b.scatter(j+.18*np.sin(np.arange(len(q))*2.39996),q,c='#137D78',alpha=.38,s=8,linewidths=0)
   b.hlines(q.mean(),j-.26,j+.26,color='black',lw=1)
   b.scatter(j,r.original,c='#55667D',marker='D',s=22)
  else:b.text(j,.085,'NE',va='center',ha='center',color='#647383')
 b.axhline(0,color='.6',lw=.6,zorder=-1);b.set(xlim=(-.55,3.55),xticks=i,xticklabels=[f'{d}\n({k})' for d,k in zip(dep,summary.local_pairs)],xlabel='UMI/bin (locally eligible pairs)',ylabel='Mean GEP2 NP − AF',ylim=(-.04,.20))
 b.set_title('B    Matched contrasts',loc='left',pad=10)
 b.legend([Line2D([],[],marker='D',ls='',color='#55667D'),Line2D([],[],marker='o',ls='',color='#137D78')],['Original','Each draw'],loc='upper center',bbox_to_anchor=(.46,-.30),ncol=2)
 ax=f.add_axes([.15,.10,.40,.31]);p=freq.pivot(index='disc',columns='depth',values='positive_frequency').loc[:,[50,100]]
 ax.imshow(p.values,cmap='BuGn',vmin=0,vmax=1,aspect='auto')
 for (j,k),v in np.ndenumerate(p.values):ax.text(k,j,'NE' if np.isnan(v) else f'{100*v:.0f}%',ha='center',va='center',color='white' if v>.66 else '#242F3A')
 ax.set(yticks=range(8),yticklabels=p.index.str.replace('_',' '),xticks=range(2),xticklabels=['50 UMI','100 UMI'])
 ax.spines[:].set_visible(False);ax.tick_params(length=0)
 ax.set_title('C    Draws with NP > AF',loc='left',pad=11)
 c=f.add_axes([.66,.10,.31,.31])
 for j,d in enumerate([50,100]):
  q=seeds[seeds.depth==d].attenuation_pct
  c.scatter(j+.20*np.sin(np.arange(100)*2.39996),q,s=8,c='#137D78',alpha=.4,linewidths=0)
  c.hlines(q.mean(),j-.27,j+.27,color='black',lw=1)
  c.text(j,q.max()+2,f'{q.mean():.1f}%',ha='center')
 c.axhline(100,color='.6',lw=.65,ls='--');c.set(xlim=(-.55,1.55),xticks=[0,1],xticklabels=['50 UMI','100 UMI'],ylabel='Attenuation (%)',ylim=(55,120))
 assert seeds.attenuation_pct.min()>55 and seeds.attenuation_pct.max()<116
 c.set_title('D    Attenuation over 100 draws',loc='left',pad=11,fontsize=9)
 export(f,'Figure_S7')
