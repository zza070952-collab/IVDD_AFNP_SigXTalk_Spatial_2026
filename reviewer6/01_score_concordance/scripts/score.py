import os, subprocess, importlib.util
import os, sys, tempfile, subprocess, time, hashlib, json, platform, ast
from pathlib import Path
A = Path(__file__).resolve().parents[1]
V = Path(os.environ["IVDD_CACHE_ROOT"])/"IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2"
W = Path(os.environ["IVDD_CACHE_ROOT"])/"IVDD_FCDB_OFFICIAL_SIGXTALK_REPRO_20261022"
H = V/"01_crosscohort_NP"
D = V/"data_cache/discovery"
sys.path.insert(0,str(V/"envs/python_addons"))
sys.path.insert(0,str(V/"scripts"))
import pandas as pd, numpy as np, scipy, anndata as ad
from scipy import sparse,io
from anndata.utils import make_index_unique
import decoupler as dc
from importlib.metadata import version
import parse_tu_stage_a as parse
from threadpoolctl import threadpool_limits
assert version("decoupler")=="2.2.0"
def read(p,**kw):return pd.read_csv(p,sep="\t",**kw)
def save(df,p):df.to_csv(p,sep="\t",index=False,na_rep="NA")
np.random.seed(20261021)
frozen=read(H/"FROZEN_K5_PROGRAMS.tsv")
assert all(list(z["rank"])==list(range(1,26)) and z.gene.is_unique for _,z in frozen.groupby("program"))
ge=frozen.query("program=='GEP2'").gene.tolist()
tu= sys.argv[1]=="Tu"
cohort="GSE165722" if tu else "GSE230808"
meta=read(H/"TU_CELL_METADATA.tsv.gz" if tu else D/"discovery_cell_metadata.tsv.gz", index_col="cell_id")
scores=read(H/"TU_PROGRAM_AUCELL_CELL_SCORES.tsv.gz" if tu else D/"discovery_programs_UCell.tsv.gz",index_col="cell_id")
assert meta.index.is_unique and scores.index.is_unique and meta.donor_id.nunique()==8
meta["qc"]=meta.qc_pass if tu else meta.pass_qc
meta["original"]=scores["GEP2_top25_AUCell" if tu else "GEP2_top25_UCell"]
assert meta.loc[meta.qc,"original"].notna().all()
base=read(H/"PROGRAM_SCORE_DONOR_SUMMARY.tsv").query("program=='GEP2'").set_index(["gsm","identity"])
for key,z in meta[meta.qc].groupby(["gsm","identity"]):
    assert len(z)==base.loc[key,"n_cells"] and abs(z.original.median()-base.loc[key,"score_median"])<1e-12
assert (len(meta),int(meta.qc.sum()))==((49637,43049) if tu else (35769,35769))
print("Baseline summaries matched",cohort,flush=True)
mapping=read(H/"PROGRAM_GENE_MAPPING.tsv",keep_default_na=False)
source=read(W/"07_public_repo/resources/metadata/DISCOVERY_SAMPLE_MANIFEST.tsv").set_index("gsm")
for gsm,z in meta.groupby("gsm",sort=True):
    st=time.monotonic()
    dest=A/"cache"/gsm
    dest.mkdir(exist_ok=True,parents=True)
    if (dest/"check.json").is_file():
        print("Reusing complete",gsm,flush=True)
        continue
    donor=z.donor_id.iat[0]
    print("Start",gsm,donor,flush=True)
    files=[]
    if tu:
        folder=V/"data_cache/Tu_sparse"/gsm
        files=[folder/f for f in ["expression_gene_by_cell.npz","genes.tsv","cells.tsv"]]
        mat=sparse.load_npz(files[0]).T.tocsr()
        genes=pd.Index(read(files[1]).gene.astype(str))
        cells=pd.Index(read(files[2]).cell_id.astype(str))
        z=z.loc[cells].copy()
        m=mapping[(mapping.gsm==gsm)&(mapping.program=="GEP2")].set_index("original_gene").loc[ge]
        members=m.mapped_gene.to_list()
        basis=m.mapping_basis.to_list()
        net=mapping[(mapping.gsm==gsm)&(mapping.mapped_gene!="")][["program","mapped_gene"]].rename(columns={"program":"source","mapped_gene":"target"}).drop_duplicates()
        totals=np.asarray(mat.sum(1)).ravel()
        mt=np.asarray(mat[:,genes.str.upper().str.startswith("MT-")].sum(1)).ravel()
        q=(totals>0)&(mat.getnnz(axis=1)>=200)&(np.divide(mt,totals,out=np.zeros_like(mt),where=totals>0)<=.2)
        assert np.array_equal(q,z.qc) and np.allclose(totals,z.expression_sum_published) and np.array_equal(mat.getnnz(axis=1),z.n_features_detected)
        # Invoke the original annotation twice, changing only one literal for the stricter rule.
        import inspect
        literal="np_support = table.NP_matrix_detected_markers >= 2"
        code=inspect.getsource(parse.annotate)
        assert code.count(literal)==1
        fn=dict(vars(parse))
        exec(code.replace(literal,literal[:-1]+"3"),fn)
        for t,func in [(2,parse.annotate),(3,fn["annotate"])]:
            annotation=func(mat.T.tocsr(),list(genes))
            for col in annotation:
                if col=="identity" or col.endswith("_support") or col.endswith("_detected_markers") or col.endswith("_panel_genes_available"):
                    if t==2: assert np.array_equal(annotation[col],z[col]),(gsm,col)
                    if t==3 and (col=="identity" or col.endswith("_support")):z[col+"_3"]=annotation[col].to_numpy()
    else:
        folder=W/"data_cache/GSE230808"/gsm
        if not folder.is_dir():folder=A/"inputs"/gsm
        files=[next(folder.glob("*_"+s)) for s in ["matrix.mtx.gz","features.tsv.gz","barcodes.tsv.gz"]]
        assert donor==source.loc[gsm,"donor_id"]
        with threadpool_limits(limits=1):
            x=io.mmread(files[0]).T.tocsr()
        ft=read(files[1],header=None,dtype=str,keep_default_na=False)
        bc=read(files[2],header=None)[0]
        assert x.shape==(len(bc),len(ft)) and np.all(np.floor(x.data)==x.data)
        assert ft[2].eq("Gene Expression").all()
        tree=ast.parse((W/"07_public_repo/scripts/human/discovery_qc.py").read_text())
        aliases=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and getattr(n.targets[0],"id","")=="ALIASES")
        symbols=ft[1].replace(aliases).where(ft[1]!="",ft[0])
        genes=pd.Index(pd.unique(symbols))
        transform=sparse.csr_matrix((np.ones(len(symbols)),(np.arange(len(symbols)),genes.get_indexer(symbols))),shape=(len(symbols),len(genes)))
        cells=z.index
        pos=pd.Index(gsm+":"+bc).get_indexer(cells)
        assert (pos>=0).all()
        mat=(x[pos]@transform).tocsr()
        mat.eliminate_zeros()
        del x
        assert np.array_equal(np.asarray(mat.sum(1)).ravel(),z.n_counts) and np.array_equal(mat.getnnz(axis=1),z.n_features)
        assert set(ge)<=set(genes)
        members=ge
        basis=["exact" if set(ft.loc[symbols.eq(g),1])=={g} else "|".join(ft.loc[symbols.eq(g),1])+" mapped to "+g for g in ge]
        net=pd.DataFrame({"source":"GEP2","target":ge})
    assert cells.is_unique and genes.is_unique and mat.shape==(len(cells),len(genes))
    assert np.all(mat.data>0) and np.all(np.isfinite(mat.data))
    assert all(not g or g in genes for g in members)
    assert len(set(g for g in members if g))==sum(bool(g) for g in members)
    ng=mat.getnnz(axis=0)
    ngq=mat[z.qc.to_numpy()].getnnz(axis=0)
    ngnp=mat[(z.qc & z.identity.eq("NP_matrix_marker_supported" if tu else "NP_chondrocyte_like")).to_numpy()].getnnz(axis=0)
    rows=[]
    for k,g in enumerate(members):
        i=genes.get_loc(g) if g else None
        rows.append(dict(cohort=cohort,donor_id=donor,gsm=gsm,rank=k+1,frozen_gene=ge[k],mapped_gene=g or "NA",basis=basis[k],status="missing" if not g else "all_zero" if ng[i]==0 else "detected",UCell_included=bool(g),AUCell_included=bool(g and ng[i]>0),n_detected_scored_input=ng[i] if g else None,n_detected_QC=ngq[i] if g else None,n_detected_NP_original=ngnp[i] if g else None))
    save(pd.DataFrame(rows),dest/"mapping.tsv")
    for method in (["AUCell","UCell"] if tu else ["UCell","AUCell"]):
        if method=="UCell":
            with tempfile.TemporaryDirectory(dir=dest) as tmp:
                p=Path(tmp)
                for arr,key,dtype in [(mat.data,"x","float64"),(mat.indices,"i","int32"),(mat.indptr,"p","int32")]:
                    arr.astype(dtype).tofile(p/key)
                for lst,key in [(genes,"genes"),(cells,"cells"),([g for g in members if g],"members")]:
                    (p/key).write_text("\n".join(lst)+"\n")
                subprocess.run(["Rscript","--vanilla",str(A/"scripts/score.R"),tmp],check=True)
                z[method]=read(p/"scores",index_col="cell_id").UCell
                (A/"logs"/(cohort+"_R_session.txt")).write_bytes((p/"session").read_bytes())
        else:
            data=ad.AnnData(X=mat,obs=pd.DataFrame(index=cells),var=pd.DataFrame(index=genes.rename(None)))
            returned=dc.mt.aucell(data=data,net=net,tmin=5,empty=True,bsize=256,n_up=1500,verbose=False)
            scored=returned if isinstance(returned,ad.AnnData) else data
            z[method]=scored.obsm["score_aucell"].GEP2
        assert np.isfinite(z.loc[z.qc,method]).all()
        if (tu and method=="AUCell") or (not tu and method=="UCell"):
            assert z.original.notna().equals(z[method].notna())
            delta=float((z[method]-z.original).abs().max())
            print(gsm,method,"max error",delta,flush=True)
            if delta>1e-12:
                save(z.reset_index(),dest/"baseline_mismatch.tsv.gz")
                raise ValueError("Cell score mismatch")
    cols=["donor_id","gsm","qc","identity","original","UCell","AUCell"]
    if tu:cols+=[c for c in z.columns if c=="identity_3" or c.endswith(("_detected_markers","_support","_support_3"))]
    save(z[cols].rename_axis("cell_id").reset_index(),dest/"cells.tsv.gz")
    check=dict(cohort=cohort,donor_id=donor,gsm=gsm,input_cells=len(cells),input_genes=len(genes),source_cells=len(cells) if tu else len(bc),source_genes=len(genes) if tu else len(ft),n_nonempty_genes=int((ng>0).sum()),qc_cells=int(z.qc.sum()),max_original_cell_error=delta,files=[str(f) for f in files],seconds=time.monotonic()-st)
    (dest/"check.json").write_text(json.dumps(check))
    print("Completed",gsm,check["seconds"],flush=True)
