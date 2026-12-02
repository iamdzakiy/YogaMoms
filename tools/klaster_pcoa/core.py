import sqlite3,pandas as pd,numpy as np
from scipy.spatial.distance import pdist,squareform
from scipy.cluster.hierarchy import linkage,fcluster
from sklearn.metrics import silhouette_score
import os
DB=os.environ.get("AMR_DB","db/amr_kp.sqlite")
def load():
    c=sqlite3.connect(DB); q=lambda s:pd.read_sql_query(s,c)
    iso=q("select genome_id,area,mlst,country,collection_year from v_isolate").set_index('genome_id')
    ref=q("select * from gene_family_ref"); cur=ref[ref.drug_class.notna()].gene_family.tolist()
    hits=q("select distinct genome_id, gene_family from amr_gene_hit")
    ann=hits.genome_id.unique()
    h=hits[hits.gene_family.isin(cur)]
    M=pd.crosstab(h.genome_id,h.gene_family).clip(upper=1).reindex(ann,fill_value=0)
    M=M.loc[:,M.sum(axis=0)>=10]
    intr=['OQXA','OQXB','SHV','OMPK35','OMPK36']
    A=M.drop(columns=intr); A=A[A.sum(axis=1)>0]
    return iso.loc[A.index],A
def pcoa(D,k=6):
    n=len(D); J=np.eye(n)-1/n; B=-0.5*J@(D**2)@J
    w,v=np.linalg.eigh(B); i=np.argsort(w)[::-1]; w=w[i]; v=v[:,i]
    ev=w[w>0]/w[w>0].sum()
    return v[:,:k]*np.sqrt(np.clip(w[:k],0,None)),ev
