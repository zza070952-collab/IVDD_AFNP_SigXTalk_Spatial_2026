import argparse, json, hashlib, os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Polygon, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from PIL import Image

NP='#268C92'; AF='#C97B3A'; CTR='#426D9A'; CKO='#A45A88'; GREY='#77818B'
capcol={'CTR':CTR,'cKO':CKO}; regcol={'NP_CORE':NP,'AF_CORE':AF}
def lab(ax,letter,title):
    ax.set_title(title,loc='left',pad=9,fontweight='bold')
    ax.text(-.13,1.06,letter,transform=ax.transAxes,fontsize=12,fontweight='bold',va='bottom')
def clean(ax):
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0)

def communication(read):
    fig=plt.figure(figsize=(180/25.4,237/25.4))
    a=fig.add_axes([.07,.738,.22,.205]);b=fig.add_axes([.56,.708,.33,.235])
    c=fig.add_axes([.10,.405,.35,.215]);d=fig.add_axes([.59,.405,.35,.215])
    e=fig.add_axes([.12,.095,.33,.20]);f=fig.add_axes([.675,.095,.27,.20])
    edge=read('Figure4_A_sender_receiver_edges.tsv')
    pos={'AF_stromal':(.17,.5),'NP_GEP2_high':(.83,.77),'NP_GEP2_low':(.83,.23)}
    for row in edge.itertuples():
        ar=FancyArrowPatch(pos['AF_stromal'],pos[row.target],arrowstyle='-|>',mutation_scale=14,lw=.6+row.n_algorithm_P005/20,color=GREY,shrinkA=20,shrinkB=20)
        a.add_patch(ar);a.text(.5,.68 if 'high' in row.target else .30,str(row.n_algorithm_P005),ha='center',fontsize=9)
    for node,(xx,yy) in pos.items():
        a.scatter(xx,yy,s=650,c=AF if node=='AF_stromal' else NP,edgecolor='white',zorder=3)
        a.text(xx,yy+(.20 if node!='NP_GEP2_low' else -.20),{'AF_stromal':'AF','NP_GEP2_high':'NP GEP2-high','NP_GEP2_low':'NP background'}[node].replace('NP ','NP\n'),ha='center',va='center')
    a.set(xlim=(0,1),ylim=(-.05,1.1));a.axis('off');lab(a,'A','Pooled LR context')
    a.text(.5,-.20,'LR count by edge\nAlgorithm-derived P < 0.05',ha='center',transform=a.transAxes)
    sel=read('Figure4_B_top18_LR.tsv')
    b.scatter(sel.prob,np.arange(len(sel)),s=sel.prob/sel.prob.max()*58,c=sel.pval,cmap='viridis_r',vmin=0,vmax=1,edgecolors='#444444',linewidths=.3)
    b.set_yticks(np.arange(len(sel)));b.set_yticklabels(sel.display_label,fontsize=8);b.invert_yaxis();b.set_xlabel('CellChat probability');b.set_xlim(-.008,.215);lab(b,'B','Top 18 by probability')
    b.set_axisbelow(True);b.grid(axis='x',lw=.35,color='#dddddd');cb=fig.colorbar(ScalarMappable(norm=colors.Normalize(0,1),cmap='viridis_r'),ax=b,fraction=.035,pad=.03);cb.set_label('Algorithm-derived P',fontsize=8)
    rec=['ITGB1','ITGA3','ITGA5','ITGAV','CD44','SDC4'];tg=['FN1','PLOD2','CCN2','PRSS23','COL1A1']
    hm=read('Figure4_C_receptor_target_max_PRS.tsv')
    mat=hm.pivot(index='Receptor',columns='Target',values='max_returned_positive_PRS').reindex(index=rec,columns=tg)
    cmap=plt.get_cmap('magma').copy();cmap.set_bad('#ebedef');im=c.imshow(mat,cmap=cmap,aspect='auto',vmin=0,vmax=hm.max_returned_positive_PRS.max())
    for j,rr in enumerate(rec):
        for i,gg in enumerate(tg):
            z=hm[(hm.Receptor==rr)&(hm.Target==gg)].iloc[0]
            if z.display_state=='not_tested':c.text(i,j,'×',ha='center',va='center',color='#555555')
            elif z.display_state=='tested_no_positive':c.text(i,j,'NA',ha='center',va='center',color='#555555')
    c.set_xticks(range(len(tg)));c.set_xticklabels(tg,rotation=45,ha='right');c.set_yticks(range(len(rec)));c.set_yticklabels(rec);lab(c,'C','Receptor–target scores')
    cb=fig.colorbar(im,ax=c,fraction=.04,pad=.04);cb.set_label('Max positive PRS',fontsize=8)
    # Twelve paths selected transparently by PRS; one per SSC/target, receptor keys retained.
    paths=read('Figure4_D_representative_paths.tsv')
    cols=[list(dict.fromkeys(paths.Receptor)),list(dict.fromkeys(paths.TF)),list(dict.fromkeys(paths.TG))]
    ymaps=[dict(zip(names,np.linspace(.96,.04,len(names)))) for names in cols]
    for row in paths.itertuples():
        ys=[ymaps[0][row.Receptor],ymaps[1][row.TF],ymaps[2][row.TG]]
        d.plot([0,1,2],ys,lw=.7+1.4*row.PRS/paths.PRS.max(),color='#639AA5',alpha=.5,zorder=1)
    for xx,names in enumerate(cols):
        for name in names:
            yy=ymaps[xx][name];d.scatter(xx,yy,s=16,c=NP if xx==0 else '#657B87',zorder=3)
            d.text(xx+(-.06 if xx==0 else .06),yy,name,ha='right' if xx==0 else 'left',va='center',fontsize=8,bbox={'facecolor':'white','edgecolor':'none','pad':.15})
    d.set(xlim=(-.63,2.63),ylim=(-.03,1.05));d.axis('off');lab(d,'D','Predicted triplets')
    for xx,title in enumerate(['Receptor','SSC','Target']):d.text(xx,1.035,title,ha='center',fontsize=8)
    metrics=read('Figure4_E_official_fidelity_specificity.tsv')
    y=np.arange(len(metrics));e.scatter(metrics.fidelity_target_all,y-.08,c=NP,s=35,label='Fidelity');e.scatter(metrics.specificity_receptor_all,y+.08,c=AF,s=35,label='Specificity',marker='D')
    e.set_yticks(y);e.set_yticklabels(metrics.path_label.str.replace(' / ','\n',regex=False),fontsize=8);e.invert_yaxis();e.set_xlim(0,.14);e.set_xlabel('Share of filtered PRS');e.legend(loc='lower right',bbox_to_anchor=(1.07,-.39),ncol=2,handletextpad=.3,columnspacing=.7);lab(e,'E','Fidelity and specificity')
    statecount=read('Figure4_F_GEP2_target_states.tsv')
    f.barh(range(len(statecount)),statecount.n_genes,color=[CTR,'#D7D9DC',NP,'#B6B8BD',AF],height=.6)
    f.set_yticks(range(len(statecount)));f.set_yticklabels(['Tested','Untested','Positive PRS','PA passed, PRS NA','Retained']);f.invert_yaxis();f.set_xlim(0,25+1);f.set_xticks(np.arange(0,25+1,5));f.set_xlabel('Members (overlapping states)')
    for i,n in enumerate(statecount.n_genes):f.text(n+.4,i,str(n),va='center')
    lab(f,'F','GEP2 target coverage')
    return fig

def panel5(ax,x):
 y=np.arange(len(x))[::-1]
 ax.axvline(0,lw=.6,color='.6');ax.axhspan(-.45,.45,color='#EEF3F4')
 ax.scatter(x.original,y,marker='D',s=13,c='#55667D',label='Original',zorder=4)
 ax.scatter(x.sampled,y+.18,s=14,marker='^',color='#BB5926',label='Fixed draw',zorder=5)
 ax.errorbar(x['mean'],y-.13,xerr=x.sd,fmt='o',ms=3,capsize=1.8,lw=.9,color='#137D78',label='100 draws, mean ± SD')
 ax.set(yticks=y,yticklabels=x.disc.str.replace('_',' '),ylim=(-.55,len(y)-.35),xlim=(-.11,.29),xticks=[-.1,0,.1,.2],xlabel='GEP2 NP − AF')
 ax.legend(loc='upper center',bbox_to_anchor=(.45,-.25),ncol=2,columnspacing=.65,handletextpad=.28,handlelength=1.2,frameon=False,fontsize=8)
 ax.spines[['top','right']].set_visible(False)
def outlines(ax,cap,which=None,numbers=True):
    for i,disc in enumerate(cap['discs']):
        if which and disc['disc_id']!=which:continue
        for reg in disc['regions']:ax.add_patch(Polygon(reg['vertices'],closed=True,fill=False,edgecolor=regcol[reg['region']],linewidth=.9))
        if numbers:
            vv=np.array(disc['regions'][0]['vertices']);ax.text(vv[:,0].mean(),vv[:,1].min()-22,disc['disc_id'].split('_')[-1],fontsize=8,ha='center',va='bottom',bbox={'facecolor':'white','edgecolor':'none','pad':.3})
def mapstyle(ax,cap,window=None,bar=500):
    w,h=cap['source_image_pixels'];x0,x1,y0,y1=window or (-.5,w-.5,-.5,h-.5)
    ax.set(xlim=(x0,x1),ylim=(y1,y0));ax.set_aspect('equal');ax.axis('off')
    start=x0+.07*(x1-x0);yy=y1-.07*(y1-y0);length=bar/cap['microns_per_pixel']
    ax.plot([start,start+length],[yy,yy],color='#222222',lw=1.5)
    ax.text(start+length/2,yy-.02*(y1-y0),str(bar)+' µm',ha='center',va='bottom',fontsize=8,bbox={'facecolor':'white','edgecolor':'none','pad':.3})

def spatial(read,root):
    roi=json.loads((root/'tables'/'frozen_spatial_rois.json').read_text(encoding='utf8'))
    caps=sorted(roi['captures'],key=lambda x:x['genotype']!='CTR')
    images={}
    for cap in caps:
        ip=root/'images'/cap['source_image_filename']
        assert hashlib.sha256(ip.read_bytes()).hexdigest()==cap['source_image_sha256']
        images[cap['capture_id']]=np.asarray(Image.open(ip))
    sp=read('Figure5_B_original_spatial_coordinates.tsv')
    depth=read('Figure5_D_eight_disc_pairs.tsv')
    mg=read('Figure5_C_independent_markers.tsv')
    genes=read('Figure5_F_candidate_orthologs.tsv')
    gg=genes
    fig=plt.figure(figsize=(180/25.4,237/25.4))
    maps=[fig.add_axes([xx,.705,.205,.24]) for xx in [.045,.285,.525,.765]]
    vmax=sp.GEP2_mean_log1p_CP10k.max()
    for i,cap in enumerate(caps):
        aa=maps[i];aa.imshow(images[cap['capture_id']],origin='upper',interpolation='none',resample=False);outlines(aa,cap);mapstyle(aa,cap);aa.set_title(cap['genotype'],fontsize=9,pad=5)
        bb=maps[i+2];ss=sp[sp.capture_id.eq(cap['capture_id'])]
        bb.scatter(ss.x_fullres,ss.y_fullres,c=ss.GEP2_mean_log1p_CP10k,cmap='viridis',vmin=0,vmax=vmax,s=.5,marker='s',linewidths=0,rasterized=True);outlines(bb,cap);mapstyle(bb,cap);bb.set_title(cap['genotype'],fontsize=9,pad=5)
    fig.text(.035,.97,'A',fontweight='bold',fontsize=12);fig.text(.10,.97,'H&E and fixed core regions',fontsize=9,fontweight='bold')
    fig.text(.515,.97,'B',fontweight='bold',fontsize=12);fig.text(.58,.97,'Original GEP2 score',fontsize=9,fontweight='bold')
    fig.legend(handles=[Line2D([0],[0],color=NP,lw=1.5,label='NP core'),Line2D([0],[0],color=AF,lw=1.5,label='AF core')],loc='upper left',bbox_to_anchor=(.07,.697),ncol=2,handlelength=1.2,columnspacing=1.2)
    cax=fig.add_axes([.58,.68,.32,.012]);cb=fig.colorbar(ScalarMappable(norm=colors.Normalize(0,vmax),cmap='viridis'),cax=cax,orientation='horizontal');cb.set_label('Mean log(1 + CP10k)',labelpad=2)
    c=fig.add_axes([.13,.425,.31,.17]);d=fig.add_axes([.61,.425,.32,.17])
    ms=['Krt19','T','Krt8','Acan','Chad','Clec3a'];cols=[('CTR','NP_CORE'),('CTR','AF_CORE'),('cKO','NP_CORE'),('cKO','AF_CORE')]
    for j,g in enumerate(ms):
        for i,(gt,reg) in enumerate(cols):
            q=mg[(mg.genotype==gt)&(mg.histology_core_region==reg)&(mg.marker==g)].iloc[0]
            c.scatter(i,j,s=10+85*q.mean_detected_fraction,c=[q.mean_expression],vmin=0,vmax=mg.mean_expression.max(),cmap='magma',edgecolors='white',linewidths=.3)
    c.set(xticks=range(4),yticks=range(6),ylim=(5.6,-.6));c.set_xticklabels(['CTR\nNP','CTR\nAF','cKO\nNP','cKO\nAF']);c.set_yticklabels(ms,fontstyle='italic');clean(c);lab(c,'C','Structural markers')
    cb=fig.colorbar(ScalarMappable(norm=colors.Normalize(0,mg.mean_expression.max()),cmap='magma'),ax=c,fraction=.04,pad=.04);cb.set_label('Mean log(1 + CP10k)')
    for i,row in enumerate(depth.itertuples()):
        xx=np.array([0,1])+(i%4-1.5)*.055+(0 if row.genotype=='CTR' else .12)
        d.plot(xx,[row.original_all_AF_CORE,row.original_all_NP_CORE],color=capcol[row.genotype],marker='o' if row.genotype=='CTR' else '^',ms=4,lw=.8,alpha=.8)
    d.set(xticks=[0,1],xticklabels=['AF core','NP core'],ylabel='GEP2 mean log(1 + CP10k)',xlim=(-.25,1.35));lab(d,'D','Eight discs in two captures')
    d.legend(handles=[Line2D([0],[0],color=CTR,marker='o',label=f'CTR ({int((depth.genotype=="CTR").sum())})'),Line2D([0],[0],color=CKO,marker='^',label=f'cKO ({int((depth.genotype=="cKO").sum())})')],loc='upper left',bbox_to_anchor=(-.05,-.20),ncol=2,handlelength=1.0,columnspacing=.6,handletextpad=.3)
    e=fig.add_axes([.12,.105,.38,.215]);f=fig.add_axes([.68,.105,.21,.215])
    panel5(e,read('Figure5E_plot_data.tsv'));lab(e,'E','Depth matching at 100 UMI/bin')
    gn=['FN1','ITGB1','PLOD2','CCN2','PRSS23']
    for j,g in enumerate(gn):
        for i,(gt,reg) in enumerate(cols):
            q=gg[(gg.genotype==gt)&(gg.region==reg)&(gg.human_gene==g)].iloc[0]
            if q.mean_detection==0:f.scatter(i,j,s=15,facecolors='white',edgecolors='#888888',lw=.6)
            else:f.scatter(i,j,s=12+110*q.mean_detection,c=[q.mean_expression],vmin=0,vmax=gg.mean_expression.max(),cmap='magma',edgecolors='white',lw=.3)
    f.set(xticks=range(4),yticks=range(5),ylim=(4.7,-.6));f.set_xticklabels(['CTR\nNP','CTR\nAF','cKO\nNP','cKO\nAF']);f.set_yticklabels(gn,fontstyle='italic');clean(f);lab(f,'F','Candidate orthologues')
    cb=fig.colorbar(ScalarMappable(norm=colors.Normalize(0,gg.mean_expression.max()),cmap='magma'),ax=f,fraction=.055,pad=.05);cb.set_label('Mean log(1 + CP10k)')
    f.text(.5,-.25,f'Open symbol = undetected\nPRSS23 = {int(genes.loc[genes.human_gene.eq("PRSS23"),"total_raw_UMI"].sum())} UMI total',ha='center',transform=f.transAxes,fontsize=8)
    return fig
