from core import *
import json
from scipy.stats import chi2_contingency
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle,Ellipse
import glob
for ttf in glob.glob('/usr/share/fonts/**/Poppins-*.ttf', recursive=True): fm.fontManager.addfont(ttf)   # opsional; bila tidak ada, matplotlib memakai DejaVu Sans
if any(f.name=='Poppins' for f in fm.fontManager.ttflist): plt.rcParams['font.family']='Poppins'
iso,A=load(); X=A.values.astype(bool)
D=squareform(pdist(X,'jaccard')); pc,ev=pcoa(D)
Z=linkage(pc[:,:5],'ward'); K=6
lab=fcluster(Z,K,'maxclust'); sil=silhouette_score(D,lab,metric='precomputed')
ng=A.sum(axis=1).values
# renumber by mean gene count
order=sorted(range(1,K+1),key=lambda c:ng[lab==c].mean()); remap={o:i+1 for i,o in enumerate(order)}
lab=np.array([remap[l] for l in lab])
df=A.copy(); df['k']=lab; df['area']=iso.area.values; df['st']=iso.mlst.values
print('sil',round(sil,3),'ev',ev[:2].round(3),'corr PC1~ngen',np.corrcoef(pc[:,0],ng)[0,1].round(2))
comp=pd.crosstab(df.k,df.area); comp['n']=comp.sum(axis=1); comp['pctSEA']=100*comp['Southeast Asia']/comp['n']
print(comp.round(1)); chi=chi2_contingency(pd.crosstab(df.k,df.area)); print('chi2',round(chi[0],1),'p',chi[1])
prev=(df.groupby('k')[list(A.columns)].mean()*100)
print(prev.round(0).T); print('meangenes',[round(ng[lab==c].mean(),1) for c in range(1,K+1)])
print(df.groupby('k').st.agg(lambda s:s.value_counts().head(3).to_dict()))
for g in ['NDM','OXA-48-LIKE','KPC']:
    s=df[df[g]==1].groupby('k').size(); print(g,'tot',int(df[g].sum()),(100*s/s.sum()).round(0).to_dict())
sea=df.area=='Southeast Asia'
print('SEA dist %',(100*df[sea].k.value_counts(normalize=True).sort_index()).round(0).to_dict())
print('World dist %',(100*df[~sea].k.value_counts(normalize=True).sort_index()).round(0).to_dict())
df.to_csv('clusters.csv'); json.dump({'sil':sil,'ev':ev[:2].tolist()},open('stats.json','w'))
np.save('pc.npy',pc[:,:2]); np.save('lab.npy',lab)
