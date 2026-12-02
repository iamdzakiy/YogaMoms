import json, math, warnings; warnings.filterwarnings("ignore")
exec(open('tools/analisis_laporan/load.py').read())
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
R=json.load(open('output/laporan/res.json'))
def wilson(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return (100*(c-h),100*(c+h))
ann=iso[iso.annot].set_index('genome_id'); P=G.reindex(ann.index).fillna(0).astype(int); curd=cur.set_index('gene_family')
# --- bias anotasi (cr_status CR/CS)
bias=[]
for nm,g in iso[iso.sea==0].groupby('annot'):
    lab=g[g.cr_status.isin(['CR','CS'])]
    bias.append(dict(beranotasi=bool(nm),n=len(g),pct_2010_14=100*(g.collection_year<=2014).mean(),n_lab_karb=len(lab),pct_karb_R=100*(lab.cr_status=='CR').mean(),pct_ST258=100*(g.mlst=='ST258').mean(),pct_US=100*(g.country=='United States').mean(),n_negara=g.country.nunique()))
R['bias']=bias
# --- sensitivitas gen-fenotipe menurut kedalaman anotasi (karbapenem & kelas lain)
dep=[]
setsx={'carbapenem':['KPC','NDM','VIM','IMP','OXA-48-LIKE'],'cephalosporin':['CTX-M','CMY','DHA'],'aminoglycoside':['AAC','ANT','APH','RMT'],'fluoroquinolone':['QNR'],'folate pathway inhibitor':['SUL','DFR']}
for dc,fs in setsx.items():
    d=ann.join(cls[dc].rename('st')); d=d[d.st.isin(['R','S'])]; has=P.loc[d.index,fs].sum(axis=1)>0
    for th in (0,40,60):
        m=d.n_gene_families>=th; dd=d[m]; hh=has[m]; tp=int(((dd.st=='R')&hh).sum()); fn=int(((dd.st=='R')&~hh).sum()); fp=int(((dd.st=='S')&hh).sum()); tn=int(((dd.st=='S')&~hh).sum())
        dep.append(dict(kelas=dc,min_famili=th,n=len(dd),TP=tp,FN=fn,FP=fp,TN=tn,sens=100*tp/max(tp+fn,1),spes=100*tn/max(tn+fp,1),sens_ci=wilson(tp,tp+fn) if tp+fn else (np.nan,np.nan)))
R['depth']=dep
# --- kedalaman anotasi per wilayah
R['depth_area']=ann.groupby('area').n_gene_families.agg(['count','median',lambda s:s.quantile(.25),lambda s:s.quantile(.75)]).reset_index().values.tolist()
# --- lab vs komputasi per wilayah dan kelas
a=abx[abx.phenotype.isin(['Resistant','Susceptible'])].merge(iso[['genome_id','sea']],on='genome_id')
Lg=a[a.evidence=='Laboratory'].groupby(['genome_id','antibiotic','sea']).phenotype.agg(lambda s:'R' if (s=='Resistant').any() else 'S').rename('l')
Cg=a[a.evidence=='Computational'].groupby(['genome_id','antibiotic','sea']).phenotype.agg(lambda s:'R' if (s=='Resistant').any() else 'S').rename('c')
J=pd.concat([Lg,Cg],axis=1).dropna().reset_index()
J['dc']=J.antibiotic.map(dict(zip(q("select antibiotic,drug_class from antibiotic_ref").antibiotic,q("select antibiotic,drug_class from antibiotic_ref").drug_class)))
vv=[]
for ar,g in J.groupby('sea'):
    vv.append(dict(area='SEA' if ar else 'World',n=len(g),sama=100*(g.l==g.c).mean(),lab_R=100*(g.l=='R').mean(),comp_R=100*(g.c=='R').mean(),sens_comp=100*((g.l=='R')&(g.c=='R')).sum()/max((g.l=='R').sum(),1),spes_comp=100*((g.l=='S')&(g.c=='S')).sum()/max((g.l=='S').sum(),1)))
R['veracity']=vv
# --- random forest
cl_names=['cephalosporin','fluoroquinolone','aminoglycoside','carbapenem','MDR']
cl_all=['aminoglycoside','carbapenem','cephalosporin','fluoroquinolone','penicillin/BLI','folate pathway inhibitor','tetracycline','polymyxin','monobactam','phenicol','fosfomycin','nitrofuran']
sd=cls.where(cls.isin(['R','S'])); nt=sd[[c_ for c_ in cl_all if c_ in sd.columns]].notna().sum(axis=1); nr=(sd[[c_ for c_ in cl_all if c_ in sd.columns]]=='R').sum(axis=1)
mdr=pd.Series(np.where(nt>=3,(nr>=3).astype(float),np.nan),index=sd.index)
Y={k:sd[k].map({'R':1.0,'S':0.0}) for k in cl_names[:4]}; Y['MDR']=mdr
feat_all=[f for f in P.columns if P[f].sum()>=10]
drop_B={k:[f for f in feat_all if f in curd.index and curd.loc[f,'drug_class']==k] for k in cl_names[:4]}; drop_B['MDR']=[]
def youden(y,p):
    fpr,tpr,th=roc_curve(y,p); k=np.argmax(tpr-fpr); return th[k]
rf_rows=[]; imp_rows=[]
def run(target,split,scen):
    y=Y[target].dropna(); y=y[y.index.isin(P.index)]; meta=ann.loc[y.index]
    feats=[f for f in feat_all if not (scen=='B' and f in drop_B[target])]
    X=P.loc[y.index,feats]
    if split=='acak': tr,te=train_test_split(y.index,test_size=0.3,stratify=y,random_state=42)
    elif split=='temporal': tr=meta.index[meta.collection_year<=2014]; te=meta.index[meta.collection_year>=2015]
    else: tr=meta.index[meta.sea==0]; te=meta.index[meta.sea==1]
    ytr,yte=y.loc[tr],y.loc[te]
    if len(te)<20 or ytr.nunique()<2 or yte.nunique()<2: return None
    rf=RandomForestClassifier(n_estimators=500,random_state=42,n_jobs=-1,oob_score=True,class_weight='balanced_subsample',min_samples_leaf=2).fit(X.loc[tr],ytr)
    th=youden(ytr,rf.oob_decision_function_[:,1]) if np.isfinite(rf.oob_decision_function_).all() else 0.5
    p=rf.predict_proba(X.loc[te])[:,1]; auc=roc_auc_score(yte,p); pred=p>=th
    tp=((pred==1)&(yte==1)).sum(); fn=((pred==0)&(yte==1)).sum(); tn=((pred==0)&(yte==0)).sum(); fp=((pred==1)&(yte==0)).sum()
    rng=np.random.RandomState(1); bs=[]
    for _ in range(500):
        i=rng.randint(0,len(yte),len(yte)); 
        if yte.values[i].min()!=yte.values[i].max(): bs.append(roc_auc_score(yte.values[i],p[i]))
    rf_rows.append(dict(target=target,split=split,scen=scen,n_train=len(tr),n_test=len(te),pctR_train=100*ytr.mean(),pctR_test=100*yte.mean(),n_fitur=len(feats),AUC=auc,lo=np.percentile(bs,2.5),hi=np.percentile(bs,97.5),AUC_oob=roc_auc_score(ytr,rf.oob_decision_function_[:,1]),sens=100*tp/max(tp+fn,1),spes=100*tn/max(tn+fp,1)))
    if scen=='A' and split in('acak',) or (scen=='A' and split=='temporal' and target in('carbapenem',)) or (scen=='B' and split=='acak'):
        pi=permutation_importance(rf,X.loc[te],yte,scoring='roc_auc',n_repeats=10,random_state=42,n_jobs=-1)
        o=np.argsort(-pi.importances_mean)[:12]
        for r_,i in enumerate(o):
            f=feats[i]; xs=X.loc[tr,f]; imp_rows.append(dict(target=target,split=split,scen=scen,rank=r_+1,gen=f,turun_auc=pi.importances_mean[i],sd=pi.importances_std[i],gini=rf.feature_importances_[i],pct_gen_pada_R=100*xs[ytr==1].mean(),pct_gen_pada_S=100*xs[ytr==0].mean(),kelas=curd.loc[f,'drug_class'] if f in curd.index else None))
for t in cl_names:
    for sp in ('acak','temporal','geografis'):
        for sc in ('A','B'):
            if sc=='B' and t=='MDR': continue
            run(t,sp,sc)
RF=pd.DataFrame(rf_rows); IM=pd.DataFrame(imp_rows)
RF.to_csv('output/laporan/t_rf.csv',index=False); IM.to_csv('output/laporan/t_imp.csv',index=False)
R['rf']=json.loads(RF.to_json(orient='records')); R['imp']=json.loads(IM.to_json(orient='records'))
R['rf_nfeat']=len(feat_all)
json.dump(R,open('output/laporan/res.json','w'),default=float,ensure_ascii=False)
pd.set_option('display.width',250,'display.max_columns',30,'display.max_rows',200)
print(pd.DataFrame(bias).round(1)); print(pd.DataFrame(dep).round(1).to_string()); print(R['depth_area']); print(pd.DataFrame(vv).round(1))
print(RF.round(3).to_string()); print(IM[(IM.scen=='A')&(IM.split=='acak')].round(3).to_string())
