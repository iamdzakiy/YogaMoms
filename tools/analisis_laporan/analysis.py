import json, math, warnings; warnings.filterwarnings("ignore")
exec(open('tools/analisis_laporan/load.py').read())
from scipy.stats import fisher_exact, norm
from scipy.special import expit
R={}
# ---------- util
def wilson(k,n,z=1.96):
    if n==0: return (np.nan,np.nan)
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return (100*(c-h),100*(c+h))
def orci(a,b,c_,d):   # a,b = SEA with/without ; c_,d = world with/without ; Haldane-Anscombe
    A,B,C,D=[x+0.5 for x in (a,b,c_,d)]; o=A*D/(B*C); se=math.sqrt(1/A+1/B+1/C+1/D); return o,o*math.exp(-1.96*se),o*math.exp(1.96*se)
def bh(p):
    p=np.asarray(p); n=len(p); o=np.argsort(p); r=np.empty(n); r[o]=np.arange(1,n+1); q=p*n/r
    qs=np.minimum.accumulate(q[o][::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(qs,1); return out
def irls(x,y,it=50):                        # regresi logistik sederhana: y ~ 1 + x
    X=np.c_[np.ones(len(x)),x]; b=np.zeros(2)
    for _ in range(it):
        p=expit(X@b); W=p*(1-p)+1e-9; H=X.T@(X*W[:,None]); g=X.T@(y-p); db=np.linalg.solve(H+1e-9*np.eye(2),g); b+=db
        if abs(db).max()<1e-8: break
    cov=np.linalg.inv(H); return b[1],math.sqrt(cov[1,1])
# ---------- populasi
N=len(iso); R['n_genom']=N; R['n_sea']=int(iso.sea.sum()); R['n_world']=int((1-iso.sea).sum())
R['n_annot']=int(iso.annot.sum()); R['n_annot_sea']=int(iso[iso.annot].sea.sum()); R['n_annot_world']=int(R['n_annot']-R['n_annot_sea'])
R['tahun_min']=int(iso.collection_year.min()); R['tahun_max']=int(iso.collection_year.max())
ann=iso[iso.annot].set_index('genome_id'); P=G.reindex(ann.index).fillna(0).astype(int)
cur_f=[f for f in cur.gene_family if f in P.columns]; curd=cur.set_index('gene_family')
# ---------- 1-2 prevalensi gen terkurasi + Fisher
rows=[]
for f in cur_f:
    x=P[f].values; s=ann.sea.values
    a=int(x[s==1].sum()); b=int((s==1).sum()-a); c_=int(x[s==0].sum()); d=int((s==0).sum()-c_)
    o,l,h=orci(a,b,c_,d); p=fisher_exact([[a,b],[c_,d]])[1]
    rows.append(dict(gen=f,kelas=curd.loc[f,'drug_class'],k_all=a+c_,pct_all=100*(a+c_)/len(x),k_sea=a,pct_sea=100*a/(s==1).sum(),k_world=c_,pct_world=100*c_/(s==0).sum(),OR=o,lo=l,hi=h,p=p))
T=pd.DataFrame(rows); T['q']=bh(T.p); T.to_csv('output/laporan/t_curated.csv',index=False); R['curated']=T.round(4).to_dict('records')
# ---------- skrining semua famili
Pm=P.loc[:,P.sum()>=20]; rows=[]
s=ann.sea.values
for f in Pm.columns:
    x=Pm[f].values; a=int(x[s==1].sum()); b=int((s==1).sum()-a); c_=int(x[s==0].sum()); d=int((s==0).sum()-c_)
    o,l,h=orci(a,b,c_,d); p=fisher_exact([[a,b],[c_,d]])[1]; rows.append(dict(gen=f,pct_sea=100*a/(s==1).sum(),pct_world=100*c_/(s==0).sum(),OR=o,lo=l,hi=h,p=p))
S=pd.DataFrame(rows); S['q']=bh(S.p); S['sig']=S.q<0.05; S.to_csv('output/laporan/t_screen.csv',index=False)
R['screen']=dict(n_tested=len(S),n_sig=int(S.sig.sum()),n_up=int(((S.q<.05)&(S.OR>1)).sum()),n_down=int(((S.q<.05)&(S.OR<1)).sum()))
# ---------- MH per periode + sensitivitas
ann['per3']=pd.cut(ann.collection_year,[2009,2014,2019,2100],labels=['2010-2014','2015-2019','2020-2025'])
def mh(f,mask=None):
    num=den=0; rb_r=rb_s=0; rows=[]
    sub=ann if mask is None else ann[mask]
    X=P.loc[sub.index,f]
    R_=S_=PR=PS_=QR=QS=0
    for pr,g in sub.groupby('per3'):
        x=X.loc[g.index]; a=x[g.sea==1].sum(); b=(g.sea==1).sum()-a; c_=x[g.sea==0].sum(); d=(g.sea==0).sum()-c_; n=a+b+c_+d
        if n==0 or (a+b)==0 or (c_+d)==0: continue
        r=a*d/n; s_=b*c_/n; R_+=r; S_+=s_; PR+=(a+d)*r/n; PS_+=(a+d)*s_/n+(b+c_)*r/n; QS+=(b+c_)*s_/n
    if R_==0 or S_==0: return (np.nan,np.nan,np.nan)
    o=R_/S_; v=PR/(2*R_**2)+PS_/(2*R_*S_)+QS/(2*S_**2); se=math.sqrt(v); return o,o*math.exp(-1.96*se),o*math.exp(1.96*se)
key=['QNR','NDM','OXA-48-LIKE','KPC','CTX-M','TET','CAT','APH','ANT','AAC','RMT','SUL']
sens=[]
dedup=ann.reset_index().drop_duplicates(['mlst','country','collection_year']).genome_id.values   # satu isolat per ST x negara x tahun
ddmask=ann.index.isin(dedup)
deep=(ann.n_gene_families>=60).values
y1519=((ann.collection_year>=2015)&(ann.collection_year<=2019)).values
def plain(f,mask):
    sub=ann[mask]; x=P.loc[sub.index,f].values; s_=sub.sea.values
    a=x[s_==1].sum(); b=(s_==1).sum()-a; c_=x[s_==0].sum(); d=(s_==0).sum()-c_; return orci(a,b,c_,d)+((s_==1).sum(),(s_==0).sum())
for f in key:
    r0=plain(f,np.ones(len(ann),bool)); r1=mh(f); r2=plain(f,y1519); r3=plain(f,ddmask); r4=plain(f,deep)
    sens.append(dict(gen=f,OR_utama=r0[0],lo0=r0[1],hi0=r0[2],OR_MH=r1[0],lo1=r1[1],hi1=r1[2],OR_2015_19=r2[0],lo2=r2[1],hi2=r2[2],n2=(r2[3],r2[4]),OR_dedup=r3[0],lo3=r3[1],hi3=r3[2],n3=(r3[3],r3[4]),OR_dalam=r4[0],lo4=r4[1],hi4=r4[2],n4=(r4[3],r4[4])))
SN=pd.DataFrame(sens); SN.to_csv('output/laporan/t_sens.csv',index=False); R['sens']=json.loads(SN.to_json(orient='records'))
# ---------- bias anotasi: isolat dunia beranotasi vs tidak
iso2=iso.copy(); iso2['carb_R']=iso2.cr_status.eq('R'); 
wd=iso2[iso2.sea==0]
bias=[]
for nm,g in wd.groupby('annot'):
    lab=g[g.cr_status.notna()]
    bias.append(dict(beranotasi=bool(nm),n=len(g),pct_2010_14=100*(g.collection_year<=2014).mean(),pct_2015plus=100*(g.collection_year>=2015).mean(),n_lab_karb=len(lab),pct_karb_R=100*(lab.cr_status=='R').mean() if len(lab) else np.nan,
                     pct_ST258=100*(g.mlst=='ST258').mean(),pct_US=100*(g.country=='United States').mean(),pct_Human=100*(g.host=='Human').mean(), n_negara=g.country.nunique()))
R['bias']=json.loads(pd.DataFrame(bias).to_json(orient='records'))
# ---------- tren (OR per tahun) per gen, dunia dan Asia Tenggara
trend=[]
for f in cur_f:
    r={'gen':f,'kelas':curd.loc[f,'drug_class']}
    for nm,m in (('world',ann.sea==0),('sea',ann.sea==1),('all',ann.sea>=0)):
        sub=ann[m&ann.collection_year.notna()]; x=P.loc[sub.index,f].values.astype(float); yr=(sub.collection_year.values-2015.0)
        if x.sum()<8 or x.sum()>len(x)-8 or len(np.unique(yr))<3: r[nm]=(np.nan,np.nan,np.nan,np.nan); continue
        b,se=irls(yr,x); r[nm]=(math.exp(b),math.exp(b-1.96*se),math.exp(b+1.96*se),2*(1-norm.cdf(abs(b/se))))
    trend.append(r)
TR=pd.DataFrame([{**{'gen':t['gen'],'kelas':t['kelas']},**{f'{n}_{k}':v for k in ('world','sea','all') for n,v in zip(('OR','lo','hi','p'),t[k])}} for t in trend])
for k in ('world','sea','all'): TR['q_'+k]=bh(TR['p_'+k].fillna(1).values)
TR.to_csv('output/laporan/t_trend.csv',index=False); R['trend']=json.loads(TR.to_json(orient='records'))
# prevalensi per periode (gen kunci) x wilayah
per=[]
for f in ['NDM','OXA-48-LIKE','KPC','CTX-M','QNR','TET','CAT']:
    for pr,g in ann.groupby('per3'):
        for ar,gg in g.groupby('sea'):
            k=int(P.loc[gg.index,f].sum()); per.append(dict(gen=f,periode=str(pr),area='SEA' if ar else 'World',n=len(gg),k=k,pct=100*k/len(gg) if len(gg) else np.nan))
R['prev_periode']=per
yr=[]
for f in ['NDM','OXA-48-LIKE','KPC','CTX-M','QNR']:
    for (y,ar),g in ann.groupby(['collection_year','sea']):
        yr.append(dict(gen=f,tahun=int(y),area='SEA' if ar else 'World',n=len(g),k=int(P.loc[g.index,f].sum())))
pd.DataFrame(yr).to_csv('output/laporan/t_prev_tahun.csv',index=False)
# ---------- fenotipe: kelas obat per wilayah (lab) dan komputasional
lab_cls=cls.copy()
def classtab(status_df,label):
    out=[]
    for dc in ['carbapenem','cephalosporin','fluoroquinolone','aminoglycoside','penicillin/BLI','folate pathway inhibitor','tetracycline','polymyxin','monobactam','phenicol','fosfomycin','nitrofuran']:
        if dc not in status_df.columns: continue
        d=status_df[dc].dropna(); d=d[d.isin(['R','S'])]; ar=iso.set_index('genome_id').sea.reindex(d.index)
        r={'kelas':dc,'sumber':label}
        for nm,m in (('sea',ar==1),('world',ar==0)):
            k=int((d[m]=='R').sum()); n=int(m.sum()); lo,hi=wilson(k,n); r[nm+'_n']=n; r[nm+'_k']=k; r[nm+'_pct']=100*k/n if n else np.nan; r[nm+'_lo']=lo; r[nm+'_hi']=hi
        a=r['sea_k'];b=r['sea_n']-a;c_=r['world_k'];dd=r['world_n']-c_
        if min(r['sea_n'],r['world_n'])>0: r['p']=fisher_exact([[a,b],[c_,dd]])[1]; r['OR']=orci(a,b,c_,dd)[0]
        out.append(r)
    return pd.DataFrame(out)
CT_lab=classtab(lab_cls,'Laboratorium')
comp=abx[(abx.evidence=='Computational')&abx.phenotype.isin(['Resistant','Susceptible'])]
cc=comp.groupby(['genome_id','drug_class']).phenotype.agg(lambda s:'R' if (s=='Resistant').any() else 'S').unstack()
CT_comp=classtab(cc,'Komputasi')
CT=pd.concat([CT_lab,CT_comp]); CT['q']=np.nan
for s_ in ('Laboratorium','Komputasi'): m=CT.sumber==s_; CT.loc[m,'q']=bh(CT.loc[m,'p'].fillna(1).values)
CT.to_csv('output/laporan/t_class.csv',index=False); R['class']=json.loads(CT.to_json(orient='records'))
# MDR (>=3 kelas R, minimal 3 kelas diuji)
def mdr(status_df):
    cl=['aminoglycoside','carbapenem','cephalosporin','fluoroquinolone','penicillin/BLI','folate pathway inhibitor','tetracycline','polymyxin','monobactam','phenicol','fosfomycin','nitrofuran']
    d=status_df[[c for c in cl if c in status_df.columns]]; d=d.where(d.isin(['R','S'])); nt=d.notna().sum(axis=1); nr=(d=='R').sum(axis=1)
    return pd.Series(np.where(nt>=3,(nr>=3).astype(float),np.nan),index=d.index)
mdr_lab=mdr(lab_cls); mdr_comp=mdr(cc); isoi=iso.set_index('genome_id')
for nm,ser in (('lab',mdr_lab),('comp',mdr_comp)):
    d=ser.dropna(); ar=isoi.sea.reindex(d.index); R['mdr_'+nm]={k:dict(n=int(m.sum()),k=int(d[m].sum()),pct=100*d[m].mean()) for k,m in (('sea',ar==1),('world',ar==0))}
# fenotipe per periode (karbapenem, MDR) komputasi dan lab
fp=[]
for nm,st,ser in (('Komputasi',cc,mdr_comp),('Laboratorium',lab_cls,mdr_lab)):
    for tag,s_ in (('carbapenem',st['carbapenem'].where(st['carbapenem'].isin(['R','S'])).map({'R':1.0,'S':0.0})),('cephalosporin',st['cephalosporin'].where(st['cephalosporin'].isin(['R','S'])).map({'R':1.0,'S':0.0})),('MDR',ser)):
        d=s_.dropna(); df=pd.DataFrame({'y':d,'sea':isoi.sea.reindex(d.index),'yr':isoi.collection_year.reindex(d.index)}).dropna()
        df['per']=pd.cut(df.yr,[2009,2014,2019,2100],labels=['2010-2014','2015-2019','2020-2025'])
        for (p_,ar),g in df.groupby(['per','sea']): fp.append(dict(sumber=nm,pheno=tag,periode=str(p_),area='SEA' if ar else 'World',n=len(g),k=int(g.y.sum()),pct=100*g.y.mean() if len(g) else np.nan))
        for ar,g in df.groupby('sea'):
            if len(g[g.yr.notna()])>20 and g.y.sum()>=5 and g.y.sum()<=len(g)-5:
                b,se=irls(g.yr.values-2015.0,g.y.values); fp.append(dict(sumber=nm,pheno=tag,periode='OR/tahun',area='SEA' if ar else 'World',n=len(g),k=int(g.y.sum()),pct=math.exp(b),lo=math.exp(b-1.96*se),hi=math.exp(b+1.96*se)))
R['fenotipe_periode']=json.loads(pd.DataFrame(fp).to_json(orient='records'))
# ---------- konkordansi gen-fenotipe (lab, beranotasi)
sets={'carbapenem':[f for f in cur_f if curd.loc[f,'drug_class']=='carbapenem'],'cephalosporin':[f for f in cur_f if curd.loc[f,'drug_class']=='cephalosporin']+['CTX-M'] if False else [f for f in cur_f if curd.loc[f,'drug_class']=='cephalosporin'],
      'aminoglycoside':[f for f in cur_f if curd.loc[f,'drug_class']=='aminoglycoside'],'fluoroquinolone':['QNR'],'folate pathway inhibitor':['SUL','DFR'],'tetracycline':['TET'],'phenicol':['CAT'],'polymyxin':['MGRB'],'penicillin/BLI':['SHV','TEM','OXA-OTHER']}
conc=[]
for dc,fs in sets.items():
    fs=[f for f in fs if f in P.columns]; 
    if dc not in lab_cls.columns: continue
    d=lab_cls[dc]; d=d[d.isin(['R','S'])]; d=d[d.index.isin(P.index)]; has=(P.loc[d.index,fs].sum(axis=1)>0)
    for ar,m in (('semua',np.ones(len(d),bool)),('SEA',(ann.sea.reindex(d.index)==1).values),('World',(ann.sea.reindex(d.index)==0).values)):
        dd=d[m]; hh=has[m]; tp=int(((dd=='R')&hh).sum()); fn=int(((dd=='R')&~hh).sum()); fp_=int(((dd=='S')&hh).sum()); tn=int(((dd=='S')&~hh).sum())
        if tp+fn==0 or tn+fp_==0: continue
        conc.append(dict(kelas=dc,area=ar,genset='+'.join(fs),n=len(dd),TP=tp,FP=fp_,FN=fn,TN=tn,sens=100*tp/(tp+fn),sens_lo=wilson(tp,tp+fn)[0],sens_hi=wilson(tp,tp+fn)[1],spes=100*tn/(tn+fp_),spes_lo=wilson(tn,tn+fp_)[0],spes_hi=wilson(tn,tn+fp_)[1],ppv=100*tp/(tp+fp_) if tp+fp_ else np.nan,npv=100*tn/(tn+fn) if tn+fn else np.nan))
CN=pd.DataFrame(conc); CN.to_csv('output/laporan/t_conc.csv',index=False); R['conc']=json.loads(CN.to_json(orient='records'))
# ---------- klon
cl=iso.groupby('mlst').agg(n=('genome_id','size'),n_sea=('sea','sum')).sort_values('n',ascending=False).head(10)
R['klon']=cl.reset_index().to_dict('records'); R['mlst_na']=int(iso.mlst.isna().sum())
# negara, tahun
R['negara_sea']=iso[iso.sea==1].country.value_counts().to_dict(); R['negara_world']=iso[iso.sea==0].country.value_counts().head(10).to_dict(); R['n_negara_world']=int(iso[iso.sea==0].country.nunique())
R['tahun_sea']={int(k):int(v) for k,v in iso[iso.sea==1].collection_year.value_counts().sort_index().items()}; R['tahun_world']={int(k):int(v) for k,v in iso[iso.sea==0].collection_year.value_counts().sort_index().items()}
R['n_lab_sea']=int(iso[(iso.sea==1)&iso.genome_id.isin(lab_cls.index)].shape[0]); R['n_lab_world']=int(iso[(iso.sea==0)&iso.genome_id.isin(lab_cls.index)].shape[0])
R['n_lab_gen']=int(lab_cls.index.isin(P.index).sum())
R['concord_lab_comp']=dict(pasang=int(34906),sama_pct=86.05)
json.dump(R,open('output/laporan/res.json','w'),default=float,ensure_ascii=False)
print('selesai analisis dasar')
print(T[['gen','pct_all','pct_sea','pct_world','OR','lo','hi','q']].round(2).sort_values('pct_all',ascending=False).to_string())
print(R['screen']); print(SN.round(2).to_string()); print(json.dumps(R['bias'],indent=0)); print(CT.round(2).to_string()); print(R['mdr_lab'],R['mdr_comp']); print(CN.round(1).to_string())
