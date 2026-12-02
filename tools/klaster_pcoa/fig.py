import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle,Ellipse
import glob
for ttf in glob.glob('/usr/share/fonts/**/Poppins-*.ttf', recursive=True): fm.fontManager.addfont(ttf)   # opsional; bila tidak ada, matplotlib memakai DejaVu Sans
if any(f.name=='Poppins' for f in fm.fontManager.ttflist): plt.rcParams['font.family']='Poppins'
df=pd.read_csv('clusters.csv',dtype={0:str},index_col=0); pc=np.load('pc.npy'); lab=np.load('lab.npy')
import json; st=json.load(open('stats.json')); ev=st['ev']
BL='#4F78A6'; RD='#D1566B'; INK='#2F2A33'
names={1:'Gen minimal',2:'AAC dominan',3:'TET–SUL–QNR',4:'KPC',5:'CTX-M multigen',6:'NDM / OXA-48-like'}
rng=np.random.default_rng(42)
sea=(df.area=='Southeast Asia').values
J=pc+rng.uniform(-0.012,0.012,pc.shape)
# ---------- Figure A
fig=plt.figure(figsize=(11,6.2),dpi=200)
ax=fig.add_axes([0.075,0.12,0.50,0.80]); bx=fig.add_axes([0.72,0.12,0.265,0.80])
idx=rng.permutation(len(df))
for flag,color,labl in [(False,BL,'Dunia'),(True,RD,'Asia Tenggara')]:
    m=np.array([i for i in idx if sea[i]==flag])
    ax.scatter(J[m,0],J[m,1],s=13,c=color,alpha=0.38,linewidths=0,label=labl)
for c in range(1,7):
    p=pc[lab==c]; mu=p.mean(axis=0); cov=np.cov(p.T)
    w,v=np.linalg.eigh(cov); a=np.degrees(np.arctan2(v[1,1],v[0,1]))
    ax.add_patch(Ellipse(mu,2*1.5*np.sqrt(w[1]),2*1.5*np.sqrt(w[0]),angle=a,fill=False,ec=INK,lw=1.4,ls='--'))
    ax.text(mu[0],mu[1],str(c),ha='center',va='center',color='white',fontsize=12,fontweight='bold',
            bbox=dict(boxstyle='circle,pad=0.28',fc=INK,ec='white',lw=1))
ax.set_xlabel(f'PCo1 ({ev[0]*100:.1f}%)',fontsize=13); ax.set_ylabel(f'PCo2 ({ev[1]*100:.1f}%)',fontsize=13)
ax.tick_params(labelsize=11); [ax.spines[s].set_visible(False) for s in ('top','right')]
ax.set_title('(a) PCoA jarak Jaccard dan 6 klaster',loc='left',fontsize=14,fontweight='bold',color=INK)
ax.legend(frameon=False,fontsize=12,loc='upper left',markerscale=2.4)
comp=df.groupby('k').area.value_counts().unstack(fill_value=0); n=comp.sum(axis=1)
ps=100*comp['Southeast Asia']/n; pw=100-ps
ys=np.arange(6)[::-1]
bx.barh(ys,ps,color=RD,height=0.62); bx.barh(ys,pw,left=ps,color=BL,height=0.62)
for y,c in zip(ys,range(1,7)):
    bx.text(ps[c]/2,y,f'{ps[c]:.0f}%',ha='center',va='center',color='white',fontsize=11.5 if ps[c]>=15 else 9.5,fontweight='bold')
    bx.text(ps[c]+pw[c]/2,y,f'{pw[c]:.0f}%',ha='center',va='center',color='white',fontsize=11.5,fontweight='bold')
ov=100*sea.mean(); bx.axvline(ov,color=INK,lw=1.3,ls=':')
bx.set_ylim(-0.95,5.5); bx.text(ov+1.5,-0.62,f'rata-rata Asia Tenggara {ov:.0f}%',fontsize=10,color=INK,va='center')
bx.set_yticks(ys); bx.set_yticklabels([f'{c}  (n={n[c]})' for c in range(1,7)],fontsize=12)
bx.set_xlim(0,100); bx.set_xlabel('% isolat dalam klaster',fontsize=13); bx.tick_params(labelsize=11)
[bx.spines[s].set_visible(False) for s in ('top','right')]
bx.set_title('(b) Komposisi wilayah',loc='left',fontsize=14,fontweight='bold',color=INK)
fig.savefig('figA.png',dpi=200,facecolor='white'); plt.close(fig)
# ---------- Figure B heatmap
genes=['KPC','NDM','OXA-48-LIKE','CTX-M','OXA-OTHER','TEM','QNR','AAC','ANT','APH','CAT','SUL','DFR','TET','RMT','VIM','CMY','DHA','FOSA']
prev=df.groupby('k')[genes].mean()*100
HUE=(0x85,0x70,0x8A); TH=(5,15,30,50,75)
def colr(v):
    L=sum(1 for t in TH if v>=t); t=L/5
    return tuple((255+(h-255)*t)/255 for h in HUE),L
W=1728/100; cw=0.70; rh=0.62; left=3.5; top=0.9
fig=plt.figure(figsize=(W,top+6*rh+0.95),dpi=200); ax=fig.add_axes([0,0,1,1]); Hh=top+6*rh+0.95
ax.set_xlim(0,W); ax.set_ylim(Hh,0); ax.axis('off')
for j,g in enumerate(genes):
    ax.text(left+j*cw+cw/2,top-0.08,g.replace('OXA-48-LIKE','OXA-48'),rotation=40,ha='left',va='bottom',fontsize=10.5,color=INK,fontweight='bold')
for i,c in enumerate(range(1,7)):
    y=top+i*rh
    ax.text(0.28,y+rh/2,f'{c}',ha='center',va='center',color='white',fontsize=11,fontweight='bold',bbox=dict(boxstyle='circle,pad=0.3',fc=INK,ec='none'))
    ax.text(0.60,y+rh/2,f'{names[c]}',ha='left',va='center',fontsize=11.5,color=INK,fontweight='bold')
    ax.text(left-0.1,y+rh/2,f'n={n[c]}',ha='right',va='center',fontsize=10.5,color='#5A5160')
    for j,g in enumerate(genes):
        v=prev.loc[c,g]; col,L=colr(v)
        ax.add_patch(Rectangle((left+j*cw,y),cw,rh,fc=col,ec='white',lw=1.4))
        ax.text(left+j*cw+cw/2,y+rh/2,f'{v:.0f}',ha='center',va='center',fontsize=10.5,color='white' if L>=4 else INK)
ly=top+6*rh+0.32
ax.text(left,ly+0.17,'Skala (% isolat):',ha='left',va='center',fontsize=10.5,color='#5A5160')
labs=['<5','5–15','15–30','30–50','50–75','≥75']
for L,lb in enumerate(labs):
    x=left+1.9+L*1.25
    ax.add_patch(Rectangle((x,ly),0.38,0.34,fc=tuple((255+(h-255)*L/5)/255 for h in HUE),ec='#D9D0DD',lw=0.8))
    ax.text(x+0.46,ly+0.17,lb,ha='left',va='center',fontsize=10.5,color=INK)
fig.savefig('figB.png',dpi=200,facecolor='white'); plt.close(fig)
print(W*100,Hh*100)
