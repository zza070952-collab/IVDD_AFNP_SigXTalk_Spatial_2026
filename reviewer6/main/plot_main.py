"""Export the six manuscript figures from the frozen panel inputs only."""
import sys
sys.dont_write_bytecode=True
import argparse, json, os, hashlib, time
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import workflow,human,communication_spatial
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--source',type=Path,default=Path(__file__).resolve().parent,help="Folder containing tables and images")
p.add_argument('--out',type=Path,required=True,help="Write to journal_upload and internal_audit/figures under this folder")
p.add_argument('--figures',default="123456",help="Subset of figure numbers")
p.add_argument('--preview',action="store_true",help="Write 130-dpi review PNG only")
a=p.parse_args()
t=a.source/'tables'
def read(name):
    return pd.read_csv(t/name,sep='\t',float_precision="round_trip")
def build(i):
    human.setup()
    if i==1:
        f=json.loads((t/'figure1_facts.json').read_text(encoding="utf8"))
        return workflow.draw(f)
    if i==2:
        return human.draw_human({"Figure1"+q:read("Figure2"+r+".tsv") for q,r in zip("BCDE","ABCD")})
    if i==3:return human.draw_programs({p:read("Figure3"+p+".tsv") for p in "ABCDEF"})
    if i==4:return communication_spatial.communication(read)
    if i==5:return communication_spatial.spatial(read,a.source)
    if i==6:
        c=pd.concat([read('PLOD2_primary_statistics.tsv'),read('qPCR_supporting_and_exploratory_statistics.tsv')])
        return human.draw_experiments(dict(QPCR_CONTRASTS_AND_CI=c,QPCR_BATCH_CONTRASTS=read('all_batch_contrasts.tsv'),QPCR_BATCH_DELTACt=read('batch_deltaCt_recomputed.tsv')))
    raise ValueError("Invalid figure ID")
for i in map(int,a.figures):
    f=build(i)
    plt.rcParams['svg.hashsalt']='IVDD_R6'
    for ext in (['png'] if a.preview else ['pdf','svg','png','tiff']):
        d=a.out if a.preview else a.out/('journal_upload' if ext in ('png','tiff') else 'internal_audit/figures')
        d.mkdir(parents=True,exist_ok=True)
        kw={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
        if ext=='svg':kw={"metadata":{"Date":None}}
        if ext=='pdf':kw={"metadata":{"CreationDate":None}}
        f.savefig(d/('Figure_'+str(i)+'.'+ext),dpi=130 if a.preview else 600,**kw)
    plt.close(f)
    print("Exported",i,flush=True)

