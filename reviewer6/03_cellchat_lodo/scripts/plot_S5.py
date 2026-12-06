"""Two matched FN1 probability grids, ordered by the two prespecified keys first."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
import fitz
from xml.etree import ElementTree as ET

root=Path(__file__).resolve().parents[1]
def read(name):return pd.read_csv(root/name,sep="\t",float_precision="round_trip")
man=read("full_and_lodo_input_manifest.tsv")
df=read("lodo_key_FN_LR.tsv")
ret=read("lodo_FN_retention.tsv")
runs=man.run.to_list()
assert len(runs)==7 and runs[0]=="FULL" and len(df)==len(ret)*7
dst=root/"figures"
dst.mkdir(exist_ok=True)
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","DejaVu Sans"],
                     "font.size":8,"svg.fonttype":"none","pdf.fonttype":42})
teal,ink,pale,gray="#116F6D","#243948","#E6EBF0","#657786"
height=62+5.8*len(ret)
fig=plt.figure(figsize=(180/25.4,height/25.4))
ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,180);ax.set_ylim(height,0);ax.axis("off")
def txt(x,y,label,fontsize=8,color=ink,weight="normal",align="center"):
    ax.text(x,y,label,va="center",ha=align,fontsize=fontsize,color=color,fontweight=weight)
def box(x,y,w,h,fc):ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,lw=0,fc=fc))
def rule(x,xend,y,color=gray):
    ax.plot([x,xend],[y,y],color=color,lw=.6,solid_capstyle="butt")
order=["ITGA3_ITGB1","ITGA5_ITGB1","ITGAV_ITGB1","CD44"]
order+=sorted(set(ret.receptor)-set(order))
y=5.
coords=[]
for letter,context,name in [('A','NP_GEP2_high','GEP2-high NP'),('B','NP_GEP2_low','NP background')]:
    tab=ret.query("target==@context").set_index("receptor")
    txt(3,y,letter,11,weight='bold',align='left')
    txt(11,y,"AF stromal to "+name,10,weight='bold',align='left')
    txt(94,y+7,"Donor omitted",8,weight="bold")
    txt(159,y+7,"Folds (of 6)",8,weight="bold")
    rule(49.5,138.5,y+9.8);rule(141.5,176.5,y+9.8)
    centers=[40]+[56.5+i*15 for i in range(6)]
    yy=y+13.4
    txt(3,yy,"FN1 receptor",8,weight="bold",align="left")
    for col,r in zip(centers,runs):
        txt(col,yy,"Full" if r=="FULL" else r,7.3,weight="bold" if r=="FULL" else "normal")
    txt(150,yy,"Returned",7.5);txt(168,yy,"P < 0.05",7.5)
    yy+=6.1
    for idx,rec in enumerate(r for r in order if r in tab.index):
        a=df[(df.target==context)&(df.receptor==rec)].set_index("run").loc[runs]
        assert a.iloc[1:].probability.notna().sum()==tab.at[rec,"n_returned"] and (a.iloc[1:].algorithm_P<.05).sum()==tab.at[rec,"n_P_lt_005"]
        txt(3,yy,rec.replace("_","+"),8,weight="bold" if rec in order[:2] else "normal",align="left")
        for x,(run,v) in zip(centers,a.iterrows()):
            if pd.isna(v.probability):
                box(x,yy,14.5,5.35,"#F7F8F9");value="×";color=gray
            else:
                yes=v.algorithm_P<.05
                box(x,yy,14.5,5.35,teal if yes else pale)
                color="white" if yes else ink
                value=f"{v.probability:.3f}" if v.probability>=.0005 else "<0.001"
            txt(x,yy,value,7.7,color)
            coords.append(dict(panel=letter,target=context,receptor=rec,run=run,probability=v.probability,
                               label=value,algorithm_P=v.algorithm_P,status=v.status))
        if idx%2==0:box(159,yy,35,5.4,"#F1F5F6")
        for x,col in [(150,"n_returned"),(168,"n_P_lt_005")]:
            txt(x,yy,str(int(tab.at[rec,col])),8,weight="bold")
        yy+=5.8
    y=yy+4.
rule(3,176,height-11,"#BCCAD2")
txt(3,height-5.5,"CellChat probability",8,weight="bold",align="left")
for x,fill,label in [(42,teal,"Algorithm-derived P < 0.05"),(94,pale,"Algorithm-derived P ≥ 0.05")]:
    box(x,height-5.5,5,4,fill);txt(x+4.5,height-5.5,label,7.8,align="left")
txt(144,height-5.5,"×",10);txt(148,height-5.5,"No record returned",7.8,align="left")
pd.DataFrame(coords).to_csv(dst/"Figure_S5_tiles.tsv",sep="\t",index=False,na_rep="NA")
for ext in ["pdf","svg","png","tiff"]:
    fig.savefig(dst/("Figure_S5."+ext),dpi=600 if ext=="tiff" else 360,**({"pil_kwargs":{"compression":"tiff_lzw"}} if ext=="tiff" else {}))
plt.close(fig)
doc=fitz.open(dst/"Figure_S5.pdf")
assert len(doc)==1 and abs(doc[0].rect.width*25.4/72-180)<.001
text=doc[0].get_text()
assert text.count("ITGA3+ITGB1")==2 and text.count("ITGA5+ITGB1")==2
assert all(r in text for r in runs[1:])
assert len(list(ET.parse(dst/"Figure_S5.svg").getroot().iter("{http://www.w3.org/2000/svg}text")))>=len(coords)
for ext in ["png","tiff"]:
    im=Image.open(dst/("Figure_S5."+ext));print(ext,im.size,im.info.get("dpi"))
    assert im.width*25.4/180>=300 and im.height*25.4/height>=300
if len(sys.argv)>1:doc[0].get_pixmap(matrix=fitz.Matrix(2.5,2.5)).save(sys.argv[1])
print("PASS",len(coords),"tiles verified against fold exports and aggregate retention. Selectable vector text.")
print("Python",sys.version,"NumPy",np.__version__,"pandas",pd.__version__,"Matplotlib",mpl.__version__,"Pillow",Image.__version__,"PyMuPDF",fitz.VersionBind)
