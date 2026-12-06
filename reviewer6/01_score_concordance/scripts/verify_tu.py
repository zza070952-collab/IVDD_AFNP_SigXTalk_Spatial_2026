import os, subprocess, importlib.util
from pathlib import Path
import sys,time
import pandas as pd
from scipy import sparse
A=Path(__file__).resolve().parents[1]
V=Path(os.environ["IVDD_CACHE_ROOT"])/'IVDD_CROSSCOHORT_SIGXTALK_SPATIAL_FCDB_V2'
sys.path.insert(0,str(V/'scripts'))
from parse_tu_stage_a import load_sparse_tsv
rows=[]
for file in sorted((V/'data_cache/GSE165722').glob('*counts.tsv.gz')):
    t=time.monotonic()
    gsm=file.name.split('_')[0]
    d=V/'data_cache/Tu_sparse'/gsm
    x,g,c,_=load_sparse_tsv(file,gsm)
    y=sparse.load_npz(d/'expression_gene_by_cell.npz')
    assert g==pd.read_csv(d/'genes.tsv',sep='\t',keep_default_na=False).gene.tolist()
    assert [gsm+':'+s for s in c]==pd.read_csv(d/'cells.tsv',sep='\t').cell_id.tolist()
    assert x.shape==y.shape and (x!=y).nnz==0
    rows.append(dict(gsm=gsm,n_genes=len(g),n_cells=len(c),n_nonzero=x.nnz,n_mismatches=(x!=y).nnz,status='PASS',seconds=time.monotonic()-t))
assert len(rows)==8
pd.DataFrame(rows).to_csv(A/'Tu_published_matrix_cache_check.tsv',sep='\t',index=False)
