"""Quantitative grid. Panel data come from donor tables in the sibling task folders."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import pandas as pd, numpy as np
from PIL import Image
import platform
A=Path(__file__).resolve().parents[1]
B=A.parent/'02_annotation_sensitivity'
out=A/'figures'
out.mkdir(exist_ok=True)
def rd(p):return pd.read_csv(p,sep='\t',float_precision='round_trip')
c=rd(A/'donor_rank_concordance.tsv').set_index('cohort')
r=rd(A/'donor_scores_both_methods.tsv')
a=rd(B/'donor_cell_counts_thresholds.tsv').query('min_markers==3').sort_values('donor_id')
d=rd(B/'donor_GEP2_threshold_comparison.tsv').query("method=='AUCell' and immune_definition=='threshold_specific'").set_index(['donor_id','min_markers'])
ink='#223649';blue='#316B98';teal='#00766B';gray='#718495';line='#C9D2D9'
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
    'pdf.fonttype':42,'svg.fonttype':'none','font.size':8,'axes.labelsize':8.5,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':gray,'axes.labelcolor':ink,'axes.linewidth':.62,
    'xtick.color':ink,'ytick.color':ink,'text.color':ink,'xtick.major.size':2.4,'ytick.major.size':2.4})
fig=plt.figure(figsize=(180/25.4,154/25.4))
def head(x,y,label,title):
    fig.text(x,y,label,weight='bold',size=11)
    fig.text(x+.046,y,title,weight='bold',size=9.5)
for co,k,t,x,col in [('GSE230808','A','Discovery cohort · GSE230808',.015,blue),('GSE165722','B','Independent cohort · GSE165722',.515,teal)]:
    head(x,.955,k,t)
    ax=fig.add_axes([x+.075,.583,.383,.336])
    ax.set(xlim=(.35,8.65),ylim=(.35,8.65),xticks=range(1,9),yticks=range(1,9),xlabel='UCell rank',ylabel='AUCell rank')
    ax.plot([1,8],[1,8],ls='--',color=line,lw=1,zorder=0)
    pts=r[r.cohort.eq(co)]
    for row in pts.itertuples():
        xx,yy=row.UCell_rank,row.AUCell_rank
        ax.plot(xx,yy,'o',ms=4.6,color=col)
        align=1 if xx<=4 or yy<xx else -1
        ax.annotate(row.donor_id,(xx,yy),xytext=(align*5,0),textcoords='offset points',
                    ha='left' if align==1 else 'right',va='center',size=7.5)
    rho=c.loc[co,'spearman_rho']
    assert len(pts)==8 and np.isclose(rho,pts.UCell_rank.corr(pts.AUCell_rank))
    ax.text(.038,.95,f'Spearman ρ = {rho:.3f}\n8 donors',transform=ax.transAxes,va='top',linespacing=1.4)
head(.015,.448,'C','NP cells retained at ≥3 markers')
head(.515,.448,'D','NP–immune contrast by NP threshold')
fig.text(.061,.409,f'GSE165722  ·  {a.NP_matrix_marker_supported.sum():,} of 16,688 cells')
ax=fig.add_axes([.09,.086,.383,.29])
bx=fig.add_axes([.59,.086,.383,.29])
for axx in (ax,bx):
    axx.set_ylim(7.67,-.67)
    axx.set_yticks(range(len(a)),a.donor_id)
    axx.spines['left'].set_visible(False)
    axx.tick_params(axis='y',length=0)
    axx.set_axisbelow(True)
    axx.grid(axis='x',color='#E2E7EB',lw=.5)
ax.set(xlim=(0,104),xticks=[0,25,50,75,100],xlabel='Retention relative to ≥2 markers (%)')
bx.set(xlim=(-.003,.325),xticks=[0,.1,.2,.3],xlabel='Difference in median GEP2 AUCell (NP − immune)')
bx.axvline(0,lw=.75,color=gray)
for j,row in enumerate(a.itertuples()):
    p=row.NP_fraction_of_original*100
    ax.barh(j,p,color=teal,height=.62)
    ax.text(p-2,j,f'{p:.1f}',ha='right',va='center',size=7.4,color='white',weight='bold')
    d2,d3=[d.loc[row.donor_id,t] for t in (2,3)]
    if d2.evaluable:
        assert d3.evaluable
        bx.plot([d2.difference,d3.difference],[j-.12,j+.12],color=gray,lw=.9)
        bx.plot(d2.difference,j-.12,'o',ms=4.2,mfc='white',mec=blue,mew=1.2)
        bx.plot(d3.difference,j+.12,'D',ms=3.9,color=teal)
    else:
        assert d3.n_comparator==1 and d2.n_comparator==0
        bx.text(.012,j,'0 immune cells at ≥2, 1 at ≥3',va='center',size=7.1)
        bx.plot(d3.difference,j,'D',ms=3.9,color=teal)
handles=[Line2D([],[],ls='',marker='o',ms=4.2,mfc='white',mec=blue,mew=1.2,label='≥2 markers'),
         Line2D([],[],ls='',marker='D',ms=3.9,color=teal,label='≥3 markers')]
fig.legend(handles=handles,bbox_to_anchor=(.59,.405),loc='center left',borderaxespad=0,frameon=False,ncol=2,
           columnspacing=1.5,handlelength=1.05,handletextpad=.52)
for suffix in ['svg','pdf','png','tiff']:
    opts={'pil_kwargs':{'compression':'tiff_lzw'}} if suffix=='tiff' else {}
    fig.savefig(out/('Figure_S4.'+suffix),dpi=600,**opts)
with Image.open(out/'Figure_S4.png') as img:
    pix=img.size
with Image.open(out/'Figure_S4.tiff') as img:
    assert img.size==pix and min(img.info['dpi'])>=599
assert pix[0]>=4251 and pix[1]>=3637
assert '<text' in (out/'Figure_S4.svg').read_text(encoding='utf-8')
(out/'plot_environment.txt').write_text(f'Python {platform.python_version()}\nMatplotlib {matplotlib.__version__}\nPandas {pd.__version__}\nNumPy {np.__version__}\nPillow {Image.__version__}\nFont {Path(font_manager.findfont(font_manager.FontProperties())).name}\n{pix[0]} x {pix[1]} pixels at 600 dpi. PDF and SVG vector exports.\n',encoding='utf-8')
