# prevalensi gen tambahan per periode dan per tahun (untuk heatmap dan grafik tren)
exec(open('tools/analisis_laporan/load.py').read())
ann=iso[iso.annot].set_index('genome_id'); P=G.reindex(ann.index).fillna(0).astype(int)
gs=['NDM','OXA-48-LIKE','KPC','CTX-M','TET','AAC','ANT','APH','QNR','SUL','DFR','CAT']
ann['periode']=pd.cut(ann.collection_year,[2009,2014,2019,2026],labels=['2010-2014','2015-2019','2020-2025'])
rows=[];ry=[]
for g in gs:
    for (ar,pe),idx in ann.groupby(['area','periode']).groups.items():
        rows.append(dict(gen=g,periode=str(pe),area='SEA' if ar=='Southeast Asia' else 'World',n=len(idx),k=int(P.loc[idx,g].sum()),pct=100*P.loc[idx,g].mean()))
    for (ar,y),idx in ann.groupby(['area','collection_year']).groups.items():
        ry.append(dict(gen=g,tahun=int(y),area='SEA' if ar=='Southeast Asia' else 'World',n=len(idx),k=int(P.loc[idx,g].sum())))
pd.DataFrame(rows).to_csv('output/laporan/t_prev_periode2.csv',index=False); pd.DataFrame(ry).to_csv('output/laporan/t_prev_tahun2.csv',index=False)
