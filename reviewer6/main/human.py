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
from matplotlib.lines import Line2D
import pandas as pd
from scipy import stats

NP='NP_matrix_marker_supported'
ST='disc_stromal_marker_supported'
IM='immune_marker_supported'
EN='endothelial_marker_supported'
MI='mixed_lineage_marker_support'
UN='unresolved_low_marker_support'
IDS=[NP,ST,IM,EN,MI,UN]
IDLAB={NP:'NP-supported',ST:'Disc stromal',IM:'Immune',EN:'Endothelial',MI:'Mixed',UN:'Unresolved'}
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
def setup():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,
        'axes.labelsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'legend.frameon':False,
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



PAL.update(NP_chondrocyte_like=PAL[NP], other_disc_stromal=PAL[ST])

def draw_human(source):
    b=source['Figure1B']; c=source['Figure1C']; d=source['Figure1D']; e=source['Figure1E']
    fig=plt.figure(figsize=(180/25.4,185/25.4))
    ax=add_panel(fig,[.16,.655,.33,.265],'A','Paired discovery donors')
    for i,row in b.iterrows():
        ax.add_patch(Rectangle((-.5,i-.45),4,.9,facecolor='#E9F3F5' if row.communication_included else '#F1F1F1',edgecolor='white'))
        vals=[str(row.AF_retained_cells),str(row.NP_like_cells),str(row.NP_high_input) if row.communication_included else '—',str(row.NP_low_input) if row.communication_included else '—']
        for j,v in enumerate(vals): ax.text(j,i,v,ha='center',va='center',fontsize=8)
    ax.set_xlim(-.5,3.5);ax.set_ylim(7.5,-.5);ax.set_xticks(range(4),['AF','NP-like','High¹','Low¹'])
    ax.set_yticks(range(8),DONS);ax.tick_params(length=0);ax.spines[:].set_visible(False)
    ax.text(0,-.15,'¹ Selected cells in six eligible pairs (blue).\nGrey pairs had <20 cells in each NP tail.',transform=ax.transAxes,fontsize=8,va='top')
    tu=c.pivot(index='donor_id',columns='identity',values='n_cells').reindex(index=TUD,columns=IDS).fillna(0)
    ax=add_panel(fig,[.62,.655,.335,.265],'B','Independent NP cohort')
    left=np.zeros(8)
    for identity in IDS:
        frac=tu[identity]/tu.sum(axis=1);ax.barh(range(8),frac,left=left,color=PAL[identity],height=.7,label=IDLAB[identity]);left+=frac.to_numpy()
    ax.set_yticks(range(8),TUD);ax.set_ylim(7.6,-.6);ax.set_xlim(0,1)
    ax.set_xticks([0,.5,1],['0','50','100']);ax.set_xlabel('QC cell composition (%)')
    ax.legend(loc='upper left',bbox_to_anchor=(-.10,-.26),ncol=2,handlelength=.9,columnspacing=.7,labelspacing=.35,borderaxespad=0,frameon=False)
    ax=add_panel(fig,[.20,.305,.72,.175],'C','Marker expression by cell annotation')
    xx={x:i for i,x in enumerate(MARKERS)}; yy={y:i for i,y in enumerate(IDS)}
    present=d.mean_log1p_published_expression.notna() & d.fraction_detected.notna()
    norm=colors.Normalize(0,d.mean_log1p_published_expression.max());ok=d[present & d.fraction_detected.gt(0)]
    im=ax.scatter(ok.gene.map(xx),ok.identity.map(yy),s=65*ok.fraction_detected,c=ok.mean_log1p_published_expression,cmap='viridis',norm=norm,linewidths=0,zorder=3)
    zero=d[present & d.fraction_detected.eq(0)]
    ax.scatter(zero.gene.map(xx),zero.identity.map(yy),s=5,facecolors='none',edgecolors='#888888',linewidths=.5,zorder=3)
    missing=d[~present];ax.scatter(missing.gene.map(xx),missing.identity.map(yy),s=14,c='#888888',marker='x',linewidths=.6,zorder=3)
    ax.set_xlim(-.6,len(MARKERS)-.4);ax.set_ylim(len(IDS)-.5,-.5)
    ax.set_xticks(range(len(MARKERS)),MARKERS,rotation=65,ha='right',fontsize=8)
    ax.set_yticks(range(len(IDS)),[IDLAB[y] for y in IDS],fontsize=8);ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)
    for y in range(len(IDS)): ax.axhline(y,color='#F0F0F0',lw=.5,zorder=0)
    cax=fig.add_axes([.23,.193,.28,.014]);cb=fig.colorbar(im,cax=cax,orientation='horizontal');cb.set_label('Mean log(1 + expression)',fontsize=8,labelpad=2);cb.ax.tick_params(labelsize=8,pad=1,length=2)
    handles=[plt.scatter([],[],s=65*p,c='#555555') for p in [.1,.5,1]]
    fig.legend(handles,['10%','50%','100%'],loc='center left',bbox_to_anchor=(.56,.197),ncol=3,frameon=False,handletextpad=.2,columnspacing=.8,title='Detection (dot area)',title_fontsize=8)
    ax=add_panel(fig,[.17,.040,.76,.060],'D','Discovery identity composition (donor order as A)')
    vals=e.pivot(index='identity',columns='donor_id',values='n_cells').reindex(index=['NP_chondrocyte_like','other_disc_stromal'],columns=DONS)
    ax.imshow(vals.to_numpy(),aspect='auto',cmap='Blues',norm=colors.LogNorm(vmin=1,vmax=float(vals.max().max())))
    ax.set_xticks(range(8),['007','011','013','014','016','017','22.002','22.003'])
    ax.set_yticks(range(2),['NP-like','Other stromal']);ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)
    for i in range(2):
        for j in range(8):
            v=int(vals.iloc[i,j]);ax.text(j,i,f'{v:,}',ha='center',va='center',fontsize=8,color='white' if v>1200 else '#222222')
    return fig


def draw_programs(source):
    P=['GEP'+str(i) for i in range(1,6)]
    def fig_new(height=230):
        return plt.figure(figsize=(180/25.4,height/25.4))
    def panel(fig,box,letter,title):
        ax=fig.add_axes(box)
        fig.text(max(.012,box[0]-.055),box[1]+box[3]+.018,letter,fontsize=12,fontweight='bold',va='bottom')
        artist=fig.text(box[0],box[1]+box[3]+.018,title,fontsize=9,fontweight='bold',va='bottom')
        artist._qa_role='panel_title'
        return ax
    def heat(ax,df,xcol,ycol,value,xs,ys,cmap='viridis',vmin=0,vmax=None,annotate=False,fmt='.2f'):
        ar=df.pivot(index=ycol,columns=xcol,values=value).reindex(index=ys,columns=xs).to_numpy(float)
        cm=plt.get_cmap(cmap).copy();cm.set_bad('#E0E0E0')
        im=ax.imshow(ar,aspect='auto',cmap=cm,vmin=vmin,vmax=vmax,interpolation='nearest')
        ax.set_xticks(range(len(xs)),xs);ax.set_yticks(range(len(ys)),ys)
        ax.tick_params(length=0,pad=3);ax.spines[:].set_visible(False)
        if annotate:
            for i in range(len(ys)):
                for j in range(len(xs)):
                    txt='NA' if not np.isfinite(ar[i,j]) else format(ar[i,j],fmt)
                    ax.text(j,i,txt,ha='center',va='center',fontsize=8,
                        color='white' if np.isfinite(ar[i,j]) and ar[i,j]>(vmax or np.nanmax(ar))*.58 else '#222222')
        return im
    def cbar(fig,im,box,label,ticks=None):
        cax=fig.add_axes(box);cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=ticks)
        cb.set_label(label,fontsize=8,labelpad=2);cb.ax.tick_params(labelsize=8,pad=1,length=2)
        return cb
    def bubble(ax,df,xcol,ycol,xs,ys,vmax=None,fs=8,area=42):
        df=df.copy();xx={x:i for i,x in enumerate(xs)};yy={y:i for i,y in enumerate(ys)}
        df=df[df[xcol].isin(xs)&df[ycol].isin(ys)]
        present=df.mean_log1p_published_expression.notna() & df.fraction_detected.notna()
        norm=colors.Normalize(0,vmax or df.mean_log1p_published_expression.max())
        ok=df[present & df.fraction_detected.gt(0)]
        im=ax.scatter(ok[xcol].map(xx),ok[ycol].map(yy),s=area*ok.fraction_detected,
            c=ok.mean_log1p_published_expression,cmap='viridis',norm=norm,linewidths=0,zorder=3)
        zero=df[present & df.fraction_detected.eq(0)]
        ax.scatter(zero[xcol].map(xx),zero[ycol].map(yy),s=5,facecolors='none',edgecolors='#888888',linewidths=.5,zorder=3)
        missing=df[~present]
        ax.scatter(missing[xcol].map(xx),missing[ycol].map(yy),s=14,c='#888888',marker='x',linewidths=.6,zorder=3)
        ax.set_xlim(-.6,len(xs)-.4);ax.set_ylim(len(ys)-.5,-.5)
        ax.set_xticks(range(len(xs)),xs,rotation=65,ha='right',fontsize=fs)
        ax.set_yticks(range(len(ys)),[IDLAB.get(y,y) for y in ys],fontsize=fs)
        ax.tick_params(length=0,pad=2);ax.spines[:].set_visible(False)
        for y in range(len(ys)):
            ax.axhline(y,color='#F0F0F0',lw=.5,zorder=0)
        return im
    def dot_legend(fig,x,y,area=42):
        handles=[plt.scatter([],[],s=area*p,c='#555555') for p in [.1,.5,1]]
        fig.legend(handles,['10%','50%','100%'],loc='center left',bbox_to_anchor=(x,y),ncol=3,
            frameon=False,handletextpad=.2,columnspacing=.8,title='Detection (dot area)',title_fontsize=8)
    # ---- Figure 3 ------------------------------------------------------
    fig=fig_new()
    a_data=source["A"]
    for idx,(co,donors,title,box,vmax) in enumerate([
      ('Swahn_GSE230808',DONS,'Discovery NP-like · UCell',[.13,.835,.34,.095],.8),
      ('Tu_GSE165722',TUD,'Independent NP · AUCell',[.61,.835,.34,.095],.45)]):
        ax=panel(fig,box,'A' if idx==0 else '',title)
        sub=a_data[a_data.cohort.eq(co)];im=heat(ax,sub,'donor_id','program','score_median',donors,P,vmax=vmax)
        ax.set_xticklabels([d.split('.')[-1] if co.startswith('Swahn') else d.replace('Tu_','') for d in donors])
        cbar(fig,im,[box[0]+.035,.790,.255,.010],title.split('·')[-1].strip()+' score')
    bdata=source["B"]
    ax=panel(fig,[.14,.675,.80,.040],'B','GEP2 mapped coverage (25 fixed members)')
    ax.bar(range(8),bdata.n_mapped_genes,color='#168D9C',width=.62)
    ax.set_ylim(0,29);ax.set_yticks([0,25]);ax.set_xticks(range(8),TUD);ax.set_ylabel('Genes')
    for j,v in enumerate(bdata.n_mapped_genes):ax.text(j,v+.5,str(v),ha='center',va='bottom',fontsize=8)
    cdata=source["C"]
    genes=cdata.drop_duplicates("original_gene").sort_values("frozen_rank").original_gene.to_list()
    ax=panel(fig,[.14,.465,.80,.145],'C','All 25 GEP2 members in independent NP-supported cells')
    im=bubble(ax,cdata,'original_gene','donor_id',genes,TUD,area=43)
    for tick in ax.get_xticklabels():
        if tick.get_text() in ['PRSS23','CCN2','PLOD2']:tick.set_fontweight('bold')
    cbar(fig,im,[.17,.377,.27,.010],'Mean log(1 + expression)')
    dot_legend(fig,.49,.385,area=43)
    def paired_panel(ax,rows,primary,context,xlab,donorlabels):
        for i,row in rows.iterrows():
            y=donorlabels.index(row.donor_id)
            if pd.notna(row.context_donor_median):
                ax.plot([row.context_donor_median,row.NP_donor_median],[y,y],color='#A7A7A7',lw=.8,zorder=1)
                ax.scatter(row.context_donor_median,y,s=19,marker='s',c=PAL.get(context,'#8A6FA6'),zorder=3)
            ax.scatter(row.NP_donor_median,y,s=24,c=PAL.get(primary,'#168D9C'),zorder=3)
        ax.set_yticks(range(8),[x for x in donorlabels]);ax.set_ylim(7.6,-.6)
        ax.set_xlabel(xlab);ax.grid(axis='x',color='#EEEEEE',lw=.5);ax.set_axisbelow(True)
    ddata=source["D"]
    tu_support=source["E"]
    ax=panel(fig,[.13,.180,.33,.120],'D','Within discovery · GSE230808')
    paired_panel(ax,ddata,'NP_chondrocyte_like','other_disc_stromal','GEP2 UCell',DONS);ax.set_xlim(.3,.8)
    ax.legend(handles=[Line2D([],[],marker='o',ls='',color=PAL['NP_chondrocyte_like'],label='NP-like'),
        Line2D([],[],marker='s',ls='',color=PAL['other_disc_stromal'],label='Other disc stroma')],loc='upper center',bbox_to_anchor=(.46,-.32),ncol=2,handletextpad=.25,columnspacing=.7,handlelength=1,markerscale=.78,fontsize=7.3)
    ax=panel(fig,[.62,.180,.33,.120],'E','Independent · GSE165722')
    paired_panel(ax,tu_support,NP,IM,'GEP2 AUCell',TUD);ax.set_xlim(.08,.45)
    ax.set_xticks([.1,.2,.3,.4])
    ax.text(.447,1,'NA',fontsize=8,ha='right',va='center',color='#777777')
    ax.legend(handles=[Line2D([],[],marker='o',ls='',color=PAL[NP],label='NP-marker-supported'),
        Line2D([],[],marker='s',ls='',color=PAL[IM],label='Immune-supported')],loc='upper center',bbox_to_anchor=(.46,-.32),ncol=2,handletextpad=.25,columnspacing=.7,handlelength=1,markerscale=.78,fontsize=7.3)
    fdata=source["F"]
    ax=panel(fig,[.09,.018,.87,.052],'F','Qualitative expression patterns');ax.axis('off')
    labels=['GEP1\nNP context','GEP2\nECM context','GEP3\nMixed lineage','GEP4\nSparse cycling','GEP5\nMixed stress']
    for i,row in enumerate(fdata.itertuples()):
        x=i/5
        ax.add_patch(Rectangle((x,0),.196,1,facecolor='#E6F0EE' if row.expression_interpretation=='CONSISTENT' else '#F3EEE5',edgecolor='white'))
        ax.text(x+.098,.90,labels[i],fontsize=8,ha='center',va='top',linespacing=1.15)
        ax.text(x+.098,.06,'Consistent' if row.expression_interpretation=='CONSISTENT' else 'Mixed',fontsize=8,ha='center',va='bottom')
    # Bottom context detail sits in legend rather than in art.
    return fig

def draw_experiments(source):
    d=source['QPCR_BATCH_DELTACt'];c=source['QPCR_CONTRASTS_AND_CI'];bc=source['QPCR_BATCH_CONTRASTS']
    fig=plt.figure(figsize=(180/25.4,185/25.4))
    gs=fig.add_gridspec(3,2,height_ratios=[1,1,1.15],left=.12,right=.97,top=.94,bottom=.08,hspace=.61,wspace=.63)
    ax=fig.add_subplot(gs[0,0]);label(fig,ax,'A','ITGB1 transcript');x=np.arange(6)
    for i,g in enumerate(GROUPS):
        sub=d[(d.Gene=='ITGB1')&(d.Group_ID==g)].sort_values('Batch_ID');v=np.log2(sub.fold_vs_same_batch_G1.values)
        ax.scatter(i+np.linspace(-.1,.1,4),v,color=COLORS[i//2],marker='o' if i%2==0 else 's',s=15,zorder=3)
        ax.errorbar(i,v.mean(),yerr=stats.t.ppf(.975,3)*stats.sem(v),color='black',fmt='_',capsize=3,lw=.9)
    ax.axhline(0,color='.7',lw=.6);ax.set_xticks(x);ax.set_xticklabels(GROUP_LABELS);ax.set_ylabel('log₂(fold vs batch G1)')
    ax=fig.add_subplot(gs[0,1]);label(fig,ax,'B','PLOD2 in all six groups')
    for b,sub in d[d.Gene=='PLOD2'].groupby('Batch_ID'):
        v=sub.set_index('Group_ID').loc[GROUPS,'fold_vs_same_batch_G1'];ax.plot(x,np.log2(v),color='.77',lw=.6,zorder=1)
    for i,g in enumerate(GROUPS):
        v=np.log2(d[(d.Gene=='PLOD2')&(d.Group_ID==g)].fold_vs_same_batch_G1);ax.scatter(np.full(4,i),v,color=COLORS[i//2],marker='o' if i%2==0 else 's',s=15,zorder=3)
    ax.axhline(0,color='.7',lw=.6);ax.set_xticks(x);ax.set_xticklabels(GROUP_LABELS);ax.set_ylabel('log₂(fold vs batch G1)')
    ax=fig.add_subplot(gs[1,0]);label(fig,ax,'C','PLOD2 FN response by batch')
    for i,(b,sub) in enumerate(bc[(bc.gene=='PLOD2')&bc.contrast.isin(['FN_siNC','FN_si1','FN_si2'])].groupby('Batch_ID')):
        v=sub.set_index('contrast').loc[['FN_siNC','FN_si1','FN_si2'],'fold_ratio'];ax.plot(range(3),v,marker=BATCH_MARKERS[i],color='.35',lw=.8,ms=4,label=b)
    ax.axhline(1,color='.7',ls='--',lw=.7);ax.set_xticks(range(3));ax.set_xticklabels(['siNC','si1','si2']);ax.set_ylabel('Added FN / carrier');ax.legend(ncol=2,handlelength=1,columnspacing=.5,loc='upper right');ax.set_ylim(.5,2.55)
    ax=fig.add_subplot(gs[1,1]);label(fig,ax,'D','Primary PLOD2 interactions')
    pc=c[(c.gene=='PLOD2')&c.contrast.str.startswith('interaction')].sort_values('contrast')
    for i,(_,r) in enumerate(pc.iterrows()):
        ax.errorbar(r.fold_ratio,1-i,xerr=[[r.fold_ratio-r.fold_CI95_low],[r.fold_CI95_high-r.fold_ratio]],fmt='o',color=COLORS[i+1],capsize=3,ms=5,lw=1.2)
        ax.text(.02,.82-i*.42,'Holm P = '+format(r.p_adjusted,'.3f'),transform=ax.transAxes,fontsize=8)
    ax.axvline(1,color='.5',ls='--',lw=.7);ax.set_yticks([1,0]);ax.set_yticklabels(['si1 / siNC','si2 / siNC']);ax.set_ylim(-.65,1.65);ax.set_xlim(.2,1.4);ax.set_xlabel('FN-response ratio of ratios (95% CI)')
    ax=fig.add_axes([.17,.075,.76,.20]);label(fig,ax,'E','Exploratory transcript contrasts')
    sub=c[c.gene.isin(SECONDARY_GENES)];mat=sub.pivot(index='gene',columns='contrast',values='fold_ratio').loc[SECONDARY_GENES,SECONDARY_CONTRASTS];v=np.log2(mat.values)
    im=ax.imshow(v,aspect='auto',cmap='BrBG',norm=colors.TwoSlopeNorm(vmin=-1.5,vcenter=0,vmax=1.5))
    for i in range(4):
        for j in range(5):ax.text(j,i,format(v[i,j],'.2f'),ha='center',va='center',fontsize=8)
    ax.set_yticks(range(4));ax.set_yticklabels(SECONDARY_GENES);ax.set_xticks(range(5));ax.set_xticklabels(['FN siNC','FN si1','FN si2','Interaction si1','Interaction si2'],rotation=0,ha='center')
    cb=fig.colorbar(im,ax=ax,fraction=.05,pad=.03);cb.set_label('log₂ ratio')
    return fig
