"""Read-only checks of the local candidate. --plots replays S4 through S7 in a temporary copy."""
import argparse,ast,collections,csv,hashlib,os,shutil,subprocess,sys,tempfile
from pathlib import Path
base=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--plots",action="store_true")
args=parser.parse_args()
def read(f):
    with open(base/f,encoding="utf-8",newline="") as h:return list(csv.DictReader(h,delimiter="\t"))
index=read("MANIFEST.tsv")
for r in index:
    p=base/r["path"]
    assert base in p.resolve().parents and p.is_file(),r["path"]
    assert p.stat().st_size==int(r["bytes"]) and hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"],r["path"]
    if p.suffix==".py":ast.parse(p.read_text(encoding="utf-8"))
print("PASS",len(index),"file digests and Python syntax")
a,b,c,d,e,f=['01_score_concordance','02_annotation_sensitivity','03_cellchat_lodo','04_sigxtalk_grid','05_spatial_depth','06_experiment_power']
genes=read('config/frozen_programs.tsv')
assert len(genes)==125 and len({r['program'] for r in genes})==5
for i in range(1,6):
    z=[r for r in genes if r['program']=='GEP'+str(i)]
    assert [int(r['rank']) for r in z]==list(range(1,26)) and len(set(r['gene'] for r in z))==25
x=read(a+"/donor_rank_concordance.tsv")
assert {r["cohort"]:(int(r["n_donors"]),round(float(r["spearman_rho"]),4),int(r["paired_evaluable_n"])) for r in x}=={
   "GSE230808":(8,.9762,8),"GSE165722":(8,1.0,7)}
x=read(b+"/donor_cell_counts_thresholds.tsv")
assert [sum(int(r['NP_matrix_marker_supported']) for r in x if r['min_markers']==n) for n in ('2','3')]==[16688,14416]
assert [int(next(r for r in x if r["donor_id"]=="Tu_2" and r["min_markers"]==n)["immune_marker_supported"]) for n in ('2','3')]==[0,1]
x=read(c+'/lodo_FN_retention.tsv')
for key,cnt in [('ITGA3_ITGB1',((6,6),(6,5))),('ITGA5_ITGB1',((6,6),(5,0)))]:
    for target,ref in zip(['NP_GEP2_high','NP_GEP2_low'],cnt):
        r=next(z for z in x if z['receptor']==key and z['target']==target)
        assert (int(r['n_returned']),int(r['n_P_lt_005']))==ref
x=read(d+'/grid_summary_9combinations.tsv')
assert [int(r['n_retained']) for r in x]==[10832,6598,1219,10237,6192,1081,9712,5843,995]
for r in x:
    assert int(r['n_tested'])==245435==sum(int(r[j]) for j in ['n_pa_not_passed','n_active_prs_na','n_positive_filtered_out','n_retained'])
    assert r['key_path_status']=='RETAINED'
x=read(d+'/grid_key_ITGB1_HIF1A_PLOD2.tsv')
assert all(int(r["filtered_rank_target"])==1 for r in x)
x=read(e+'/depth_aggregate_summary.tsv')
m={int(r['depth']):r for r in x if r['scope']=='MAIN'}
assert set(m)=={50,100,200,500}
assert m[200]['sampled_mean']==m[500]['sampled_mean']=='NA'
assert abs(float(m[100]['sampled_mean'])-.0288037)<1e-7
assert [int(r['seed']) for r in read(e+'/seed_manifest.tsv')]==list(range(20261022,20261122))
x=read(f+'/fixed_effect_planning.tsv')
assert len(x)==10 and all(float(r['previous_power'])<.8<=float(r['achieved_power']) for r in x)
print("PASS frozen gene ranks, A–E reference summaries and F fixed-effect minimum sample sizes")
if args.plots:
    with tempfile.TemporaryDirectory() as td:
        t=Path(td)
        for r in index:
            src=base/r["path"]
            dst=t/r["path"]
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,dst)
        env={**os.environ,'MPLBACKEND':'Agg','MPLCONFIGDIR':str(t/'mplcache'),'PYTHONDONTWRITEBYTECODE':'1'}
        for folder,script,stem in [(a,"scripts/plot_S4.py","figures/Figure_S4"),
                (c,"scripts/plot_S5.py","figures/Figure_S5"),
                (d,"scripts/plot_s6.py","Figure_S6"),
                (".","scripts/plot_depth.py","07_figures/Figure_S7")]:
            subprocess.run([sys.executable,'-B',script],cwd=t/folder,env=env,check=True)
            for ext in ("pdf","svg","png","tiff"):
                assert (t/folder/(stem+'.'+ext)).stat().st_size>100
            print("PASS",Path(stem).name,"four-format export")
        print("No models, cell labels, assay calculations or additional draws were regenerated.")
