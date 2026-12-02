import sqlite3, pandas as pd, numpy as np
DB="db/amr_kp.sqlite"
c=sqlite3.connect(DB); q=lambda s:pd.read_sql_query(s,c)
iso=q("select * from v_isolate")
iso['sea']=(iso.area=='Southeast Asia').astype(int)
iso['annot']=(iso.n_gene_families>0)
ref=q("select * from gene_family_ref"); cur=ref[ref.drug_class.notna()].copy()
hits=q("select distinct genome_id, gene_family from amr_gene_hit")
G=pd.crosstab(hits.genome_id,hits.gene_family).clip(upper=1)           # isolat x famili (hanya isolat beranotasi)
cls=q("select genome_id,drug_class,class_status from v_class_status").pivot(index='genome_id',columns='drug_class',values='class_status')
abx=q("select a.genome_id,a.antibiotic,a.phenotype,a.evidence,r.drug_class from genome_amr a left join antibiotic_ref r using(antibiotic)")
