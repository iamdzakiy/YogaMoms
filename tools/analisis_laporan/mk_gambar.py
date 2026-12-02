import json, math, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
SEA='#D1495B'; ROW='#3D6A99'; GR='#8D99AE'; INK='#222B3A'
import os; os.makedirs('figures/laporan',exist_ok=True); os.chdir('.')
A='output/laporan/'; R=json.load(open(A+'res.json'))
def save(n): plt.savefig(n,dpi=200,bbox_inches='tight',facecolor='white'); plt.close()
def k(x,d=1): return f'{x:.{d}f}'.replace('.',',')
def kn(x): return f'{x:,.0f}'.replace(',','.')
cur=pd.read_csv(A+'t_curated.csv'); sens=pd.read_csv(A+'t_sens.csv'); pp=pd.read_csv(A+'t_prev_tahun2.csv'); pper=pd.read_csv(A+'t_prev_periode2.csv')
cl=pd.read_csv(A+'t_class.csv'); conc=pd.read_csv(A+'t_conc.csv'); rf=pd.read_csv(A+'t_rf.csv'); im=pd.read_csv(A+'t_imp.csv'); dep=pd.DataFrame(R['depth'])
# ---- F1 alur
fig,ax=plt.subplots(figsize=(9,11.5)); ax.set_xlim(0,10); ax.set_ylim(0,23); ax.axis('off')
def box(x,y,w,h,t,fc,sub=None):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.15',fc=fc,ec=INK,lw=1.1))
    if sub:
        ax.text(x+w/2,y+h-0.3,t,ha='center',va='center',fontsize=10,weight='bold',color=INK)
        ax.text(x+w/2,y+(h-0.5)/2,sub,ha='center',va='center',fontsize=8,color='#444',linespacing=1.4)
    else: ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=10,weight='bold',color=INK)
def arr(a,b,c,d): ax.add_patch(FancyArrowPatch((a,b),(c,d),arrowstyle='-|>',mutation_scale=14,color=INK,lw=1.2))
ax.text(5,22.5,'Alur kerja analisis big data resistensi antibiotik K. pneumoniae',ha='center',fontsize=12,weight='bold')
for i,(t,s) in enumerate([('BV-BRC','genom, fenotipe AMR,\ngen resistensi (CARD)'),('NCBI BioSample','metadata sampel'),('UniProt (opsional)','protein referensi;\ntidak dijalankan pada tarikan ini')]):
    box(0.3+i*3.3,20.2,3.0,1.6,t,'#DCE8F5' if i<2 else '#EEEEEE',s)
for i in range(3): arr(1.8+i*3.3,20.2,5,19.1)
box(1.2,17.8,7.6,1.3,'1. Akuisisi data via API (R: httr + jsonlite + xml2)','#FFF3CD','tarikan 1 Des 2026 pukul 20.14-20.34 WIB; 361 permintaan, 100% HTTP 200;\nBV-BRC 222 permintaan (915.668 baris), BioSample 139 permintaan (5.475 baris)')
arr(5,17.8,5,17.1)
box(1.2,15.7,7.6,1.4,'2. Arsip data mentah (NDJSON, satu dokumen per baris)','#FCE4D6','dapat diproses ulang tanpa mengunduh lagi; log permintaan masuk tabel etl_log')
arr(5,15.7,5,15.0)
box(1.2,13.6,7.6,1.4,'3. Pembersihan data (R basis)','#E2F0D9','normalisasi negara, tahun, ST; fenotipe S/I/R; bukti laboratorium vs komputasi;\npemetaan simbol gen ke 582 famili gen')
arr(5,13.6,5,12.9)
box(1.2,11.5,7.6,1.4,'4. Integrasi relasional (SQLite, 16 tabel + 7 view)','#E2F0D9','PK/FK: genome, genome_amr, amr_gene_hit, biosample, gene_family_ref, region_map, ...')
arr(5,11.5,5,10.8)
box(1.2,9.4,7.6,1.4,'5. Ringkasan dan kontrol kualitas dengan SQL','#E2F0D9','view, tabel summary, tabel QC; kelas obat x wilayah x periode; kedalaman anotasi')
arr(4,9.4,2.5,8.6); arr(6,9.4,7.5,8.6)
box(0.3,6.3,4.4,2.3,'6a. Analisis statistik (R/Python)','#EDE7F6','uji Fisher + koreksi BH; OR Haldane\nMantel-Haenszel per periode\nregresi logistik tren; selang Wilson')
box(5.3,6.3,4.4,2.3,'6b. Random forest (hanya ini)','#EDE7F6','500 pohon; pembagian acak, temporal,\ngeografis; skenario A dan B\nimportansi permutasi + Gini')
arr(2.5,6.3,5,5.3); arr(7.5,6.3,5,5.3)
box(1.2,3.9,7.6,1.4,'7. Visualisasi dan pelaporan','#FDE2E4','Shiny, R Markdown, 13 gambar, laporan ini')
arr(5,3.9,5,3.2)
box(1.2,1.8,7.6,1.4,'8. Uji ketahanan hasil','#FFF3CD','kedalaman anotasi; periode 2015-2019; deduplikasi klon; fenotipe laboratorium vs komputasi')
ax.text(5,0.9,'Warna: kuning = akuisisi/uji, merah muda = luaran, hijau = pengolahan, ungu = analisis',ha='center',fontsize=8,color='#555')
save('figures/laporan/F1_alur_kerja.png')
# ---- F2 ERD
fig,ax=plt.subplots(figsize=(11.5,8)); ax.set_xlim(0,15); ax.set_ylim(0,9.5); ax.axis('off')
def ent(x,y,name,cols,w=3.3,fc='#EAF1FB'):
    h=0.55+0.3*len(cols)
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.08',fc=fc,ec=INK,lw=1))
    ax.add_patch(plt.Rectangle((x,y+h-0.45),w,0.45,fc=INK))
    ax.text(x+w/2,y+h-0.22,name,ha='center',va='center',color='white',weight='bold',fontsize=9)
    for i,c in enumerate(cols): ax.text(x+0.12,y+h-0.75-0.3*i,c,fontsize=7.5,va='center',family='DejaVu Sans Mono')
ent(0.3,7.3,'antibiotic_ref (45)',['PK antibiotic','drug_class'],fc='#E2F0D9')
ent(0.3,3.3,'genome_amr (340.971)',['PK amr_row_id','FK genome_id','antibiotic','phenotype (R/I/S)','evidence','lab_method','mic'])
ent(5.4,7.4,'region_map (51)',['PK country','region','is_sea'],fc='#E2F0D9')
ent(5.4,3.3,'genome (5.643)',['PK genome_id','FK country','FK biosample_accession','mlst','collection_year','genome_length'],fc='#FDEBD0')
ent(0.3,0.3,'biosample (5.597)',['PK biosample_accession','geo_loc_name','host','isolation_source'])
ent(10.9,5.6,'amr_gene_hit (205.894)',['PK hit_id','FK genome_id','FK gene_family','gene','product','identity'])
ent(10.9,2.0,'gene_family_ref (583)',['PK gene_family','drug_class','ambler_class','carbapenemase'],fc='#E2F0D9')
ent(5.4,0.3,'uniprot_protein (0)',['PK uniprot_id','FK gene_family','protein_name'],fc='#EEEEEE')
ent(10.9,0.1,'pubmed_trend (0)',['PK gene_family + year','n_pubs'],fc='#EEEEEE')
def ln(p,q,dash=False): ax.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='-|>' if not dash else '-',color='#5C677D',lw=1.3,ls='--' if dash else '-'))
ln((1.9,7.3),(1.9,6.3),True); ax.text(2.05,6.8,'dijoin lewat nama antibiotik',fontsize=7,color='#5C677D')
ln((3.6,4.3),(5.4,4.3)); ln((7.0,5.4),(7.0,7.4)); ln((5.4,3.7),(3.6,1.7)); ln((10.9,6.5),(8.7,5.2)); ln((12.5,5.6),(12.5,4.0)); ln((8.7,1.2),(10.9,2.4)); ln((12.5,1.2),(12.5,2.0))
ax.text(7.5,9.2,'Skema basis data SQLite (panah dari FK anak ke PK induk; jumlah baris dalam kurung; abu-abu = tabel kosong pada tarikan ini)',ha='center',weight='bold',fontsize=9.5)
save('figures/laporan/F2_ERD.png')
# ---- F3 komposisi
fig,ax=plt.subplots(2,2,figsize=(11,7.6))
yrs=range(2010,2026); ts=[R['tahun_sea'].get(str(y),0) for y in yrs]; tw=[R['tahun_world'].get(str(y),0) for y in yrs]
a=ax[0,0]; a.bar(list(yrs),tw,color=ROW,label='Dunia'); a.bar(list(yrs),ts,bottom=tw,color=SEA,label='Asia Tenggara'); a.set_title('(a) Genom per tahun koleksi',loc='left',fontsize=10); a.legend(frameon=False); a.set_ylabel('Jumlah genom')
a=ax[0,1]; ns=R['negara_sea']; a.barh(list(ns)[::-1],list(ns.values())[::-1],color=SEA); a.set_title('(b) Asia Tenggara menurut negara (n = 909)',loc='left',fontsize=10)
for i,v in enumerate(list(ns.values())[::-1]): a.text(v+8,i,kn(v),va='center',fontsize=8)
a=ax[1,0]; a.bar(['Asia Tenggara','Dunia'],[100*R['n_annot_sea']/R['n_sea'],100*R['n_annot_world']/R['n_world']],color=[SEA,ROW]); a.set_ylim(0,110); a.set_ylabel('% genom dengan anotasi gen')
for i,(n_,t_) in enumerate([(R['n_annot_sea'],R['n_sea']),(R['n_annot_world'],R['n_world'])]): a.text(i,100*n_/t_+3,f'{k(100*n_/t_)}%\n({kn(n_)}/{kn(t_)})',ha='center',fontsize=9)
a.set_title('(c) Cakupan anotasi gen (CARD)',loc='left',fontsize=10)
a=ax[1,1]; kl=pd.DataFrame(R['klon']).head(8); x=np.arange(len(kl)); a.bar(x-0.2,kl.n-kl.n_sea,0.4,color=ROW,label='Dunia'); a.bar(x+0.2,kl.n_sea,0.4,color=SEA,label='Asia Tenggara'); a.set_xticks(x); a.set_xticklabels(kl.mlst,rotation=45,fontsize=8); a.legend(frameon=False,fontsize=8); a.set_title('(d) Delapan ST terbanyak',loc='left',fontsize=10)
plt.tight_layout(); save('figures/laporan/F3_komposisi_data.png')
# ---- F4 prevalensi
c=cur.copy(); c=c[c.k_all>=40].sort_values('OR'); fig,(a,b)=plt.subplots(1,2,figsize=(10.5,6),gridspec_kw={'width_ratios':[2,1.2]},sharey=True); y=np.arange(len(c))
for yi,s,w in zip(y,c.pct_sea,c.pct_world): a.plot([w,s],[yi,yi],color='#C9CED6',lw=3,zorder=1)
a.scatter(c.pct_world,y,color=ROW,s=55,zorder=2,label='Dunia'); a.scatter(c.pct_sea,y,color=SEA,s=55,zorder=3,label='Asia Tenggara'); a.set_yticks(y); a.set_yticklabels(c.gen); a.set_xlabel('Prevalensi pada genom teranotasi (%)'); a.legend(frameon=False); a.set_title('(a) Prevalensi',loc='left',fontsize=10)
b.errorbar(c.OR,y,xerr=[c.OR-c.lo,c.hi-c.OR],fmt='o',color=INK,ms=4,lw=1,capsize=2); b.axvline(1,color=GR,ls='--'); b.set_xscale('log'); b.set_xlabel('Rasio odds (skala log)'); b.set_title('(b) OR Asia Tenggara : dunia',loc='left',fontsize=10)
plt.tight_layout(); save('figures/laporan/F4_prevalensi_gen.png')
# ---- F5 forest OR + sensitivitas
s=sens.set_index('gen').loc[['NDM','OXA-48-LIKE','KPC','CTX-M','TET','CAT','APH','ANT','AAC','QNR','SUL','RMT']][::-1]
fig,a=plt.subplots(figsize=(9.5,6.4)); y=np.arange(len(s)); cols=[('OR_utama','lo0','hi0','Utama (semua periode)',INK,0.3),('OR_MH','lo1','hi1','Mantel-Haenszel per periode',ROW,0.1),('OR_2015_19','lo2','hi2','Hanya 2015-2019',SEA,-0.1),('OR_dedup','lo3','hi3','Dedup. klon (satu per ST-negara-tahun)','#E0A100',-0.3)]
for o,l,h,nm,col,off in cols: a.errorbar(s[o],y+off,xerr=[s[o]-s[l],s[h]-s[o]],fmt='o',ms=4,color=col,lw=1,capsize=2,label=nm)
a.axvline(1,color=GR,ls='--'); a.set_xscale('log'); a.set_yticks(y); a.set_yticklabels(s.index); a.set_xlabel('Rasio odds Asia Tenggara : dunia (skala log, selang kepercayaan 95%)'); a.legend(frameon=False,fontsize=8,loc='lower right'); a.set_title('Ketahanan perbedaan prevalensi terhadap empat analisis sensitivitas',loc='left',fontsize=10)
save('figures/laporan/F5_forest_sensitivitas.png')
# ---- F6 heatmap periode
gs=['NDM','OXA-48-LIKE','KPC','CTX-M','TET','AAC','ANT','QNR','SUL']
pper2=pper[pper.gen.isin(gs)]; cols=[(ar,pe) for ar in ['World','SEA'] for pe in sorted(pper2.periode.unique())]
M=np.full((len(gs),len(cols)),np.nan); N=np.zeros_like(M)
for i,g in enumerate(gs):
    for j,(ar,pe) in enumerate(cols):
        r=pper2[(pper2.gen==g)&(pper2.area==ar)&(pper2.periode==pe)]
        if len(r) and r.n.iloc[0]>=20: M[i,j]=r.pct.iloc[0]; N[i,j]=r.n.iloc[0]
fig,a=plt.subplots(figsize=(9.5,5.6)); im_=a.imshow(M,cmap='YlOrRd',vmin=0,vmax=100,aspect='auto'); a.set_yticks(range(len(gs))); a.set_yticklabels(gs); a.set_xticks(range(len(cols))); a.set_xticklabels([('Dunia ' if ar=='World' else 'Asia Teng. ')+pe for ar,pe in cols],rotation=35,ha='right',fontsize=8)
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        a.text(j,i,'n<20' if np.isnan(M[i,j]) else k(M[i,j],0),ha='center',va='center',fontsize=8,color='#888' if np.isnan(M[i,j]) else ('white' if M[i,j]>60 else INK))
plt.colorbar(im_,label='Prevalensi (%)'); a.set_title('Prevalensi famili gen menurut wilayah dan periode (sel dengan n<20 dikosongkan)',loc='left',fontsize=10); save('figures/laporan/F7_heatmap_periode.png')
# ---- F7 tren per tahun
fig,ax=plt.subplots(2,3,figsize=(11,6.4),sharex=True)
for a,g in zip(ax.flat,['NDM','OXA-48-LIKE','KPC','CTX-M','AAC','SUL']):
    for ar,col in [('World',ROW),('SEA',SEA)]:
        d=pp[(pp.gen==g)&(pp.area==ar)&(pp.n>=10)]
        if len(d): a.plot(d.tahun,100*d.k/d.n,'-o',color=col,ms=3,lw=1.3,label='Dunia' if ar=='World' else 'Asia Tenggara')
    a.set_title(g,fontsize=10); a.set_ylim(-3,103)
    if g=='NDM': a.legend(frameon=False,fontsize=8)
for a in ax[:,0]: a.set_ylabel('Prevalensi (%)')
from matplotlib.ticker import MaxNLocator
for a in ax.flat: a.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=5))
fig.suptitle('Prevalensi per tahun (hanya tahun dengan n >= 10 genom teranotasi)',x=0.01,ha='left',fontsize=10); plt.tight_layout(); save('figures/laporan/F8_tren_tahun.png')
# ---- F8 fenotipe kelas
KL=['carbapenem','cephalosporin','fluoroquinolone','aminoglycoside','penicillin/BLI','folate pathway inhibitor','tetracycline','monobactam']
fig,ax=plt.subplots(1,2,figsize=(11,5.2),sharey=True)
for a,src in zip(ax,['Laboratorium','Komputasi']):
    d=cl[cl.sumber==src].set_index('kelas').reindex(KL)[::-1]; y=np.arange(len(d))
    a.barh(y+0.2,d.world_pct,0.4,color=ROW,label='Dunia'); a.barh(y-0.2,d.sea_pct,0.4,color=SEA,label='Asia Tenggara',xerr=[d.sea_pct-d.sea_lo,d.sea_hi-d.sea_pct],error_kw=dict(lw=0.8,capsize=1.5))
    a.set_yticks(y); a.set_yticklabels(d.index); a.set_xlim(0,108); a.set_xlabel('% isolat resisten'); a.set_title(f'{src}',loc='left',fontsize=10)
    for yi,q_ in enumerate(d.q): a.text(107,yi,'*' if q_<0.05 else '',ha='right',va='center',fontsize=13,color=INK)
    if src=='Laboratorium':
        for yi,n_ in enumerate(d.sea_n): a.text(1,yi-0.2,f'n={int(n_)}',fontsize=7,va='center',color='white')
h_,l_=ax[0].get_legend_handles_labels(); fig.legend(h_,l_,frameon=False,loc='upper right',ncol=2,fontsize=9); fig.text(0.01,0.0,'* q (BH) < 0,05. Isolat resisten = resisten terhadap >= 1 antibiotik dalam kelas. n = jumlah isolat Asia Tenggara yang diuji.',fontsize=8,color='#555'); plt.tight_layout(); save('figures/laporan/F6_resistensi_kelas.png')
# ---- F9 konkordansi
d=conc[conc.area.isin(['SEA','World'])&conc.kelas.isin(['carbapenem','cephalosporin','aminoglycoside','fluoroquinolone','folate pathway inhibitor','tetracycline'])]
fig,ax=plt.subplots(1,2,figsize=(11,4.8),sharey=True); kls=['carbapenem','cephalosporin','aminoglycoside','fluoroquinolone','folate pathway inhibitor','tetracycline']; y=np.arange(len(kls))[::-1]
for a,(m,lo,hi,t) in zip(ax,[('sens','sens_lo','sens_hi','Sensitivitas gen terhadap fenotipe laboratorium'),('spes','spes_lo','spes_hi','Spesifisitas')]):
    for ar,col,off in [('World',ROW,0.15),('SEA',SEA,-0.15)]:
        e=d[d.area==ar].set_index('kelas').reindex(kls); a.errorbar(e[m],y+off,xerr=[(e[m]-e[lo]).fillna(0),(e[hi]-e[m]).fillna(0)],fmt='o',color=col,ms=5,lw=1,capsize=2,label='Dunia' if ar=='World' else 'Asia Tenggara')
    a.set_xlim(0,105); a.set_xlabel('%'); a.set_title(t,loc='left',fontsize=10)
ax[0].set_yticks(y); ax[0].set_yticklabels(kls); h_,l_=ax[0].get_legend_handles_labels(); fig.legend(h_,l_,frameon=False,loc='upper right',ncol=2,fontsize=9); plt.tight_layout(); save('figures/laporan/F9_konkordansi.png')
# ---- F10 kedalaman anotasi
fig,ax=plt.subplots(1,2,figsize=(11,4.6))
a=ax[0]; w=0.25
for i,th in enumerate([0,40,60]):
    e=dep[(dep.min_famili==th)].set_index('kelas').reindex(['carbapenem','cephalosporin','aminoglycoside','fluoroquinolone','folate pathway inhibitor']); a.bar(np.arange(5)+(i-1)*w,e.sens,w,label=f'>= {th} famili' if th else 'semua',color=['#C9CED6',ROW,INK][i])
a.set_xticks(range(5)); a.set_xticklabels(['karbapenem','sefalosporin','aminoglikosida','fluorokuinolon','folat'],rotation=20,fontsize=8); a.set_ylabel('Sensitivitas gen (%)'); a.legend(frameon=False,fontsize=8,title='Kedalaman anotasi',title_fontsize=8); a.set_title('(a) Sensitivitas naik pada genom beranotasi dalam',loc='left',fontsize=10)
a=ax[1]; b=pd.DataFrame(R['bias']); lab=['Dunia tanpa\nanotasi','Dunia\nberanotasi']; vals=[b.pct_ST258,b.pct_US,b.pct_karb_R]; nm=['% ST258','% Amerika Serikat','% karbapenem R (lab)']; x=np.arange(3)
for i,(col,l) in enumerate(zip([GR,ROW],lab)): a.bar(x+(i-0.5)*0.38,[v.iloc[i] for v in vals],0.38,color=col,label=l)
a.set_xticks(x); a.set_xticklabels(nm,fontsize=8); a.legend(frameon=False,fontsize=8); a.set_title('(b) Genom dunia beranotasi tidak acak',loc='left',fontsize=10); plt.tight_layout(); save('figures/laporan/F10_kedalaman_anotasi.png')
# ---- F11 RF AUC
fig,ax=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={'width_ratios':[1.6,1]})
tg=['carbapenem','cephalosporin','aminoglycoside','fluoroquinolone','MDR']; a=ax[0]
for i,(sp,col) in enumerate([('acak',INK),('temporal',ROW),('geografis',SEA)]):
    e=rf[(rf.split==sp)&(rf.scen=='A')].set_index('target').reindex(tg); a.bar(np.arange(5)+(i-1)*0.27,e.AUC,0.27,color=col,yerr=[(e.AUC-e.lo).fillna(0),(e.hi-e.AUC).fillna(0)],error_kw=dict(lw=0.8,capsize=1.5),label={'acak':'acak 70/30','temporal':'temporal (<=2014 -> >=2015)','geografis':'geografis (dunia -> Asia Tenggara)'}[sp])
a.axhline(0.5,color=GR,ls='--',lw=1); a.set_xticks(range(5)); a.set_xticklabels(['karbapenem','sefalosporin','aminoglikosida','fluorokuinolon','MDR'],fontsize=8); a.set_ylim(0,1.08); a.set_ylabel('AUC data uji (selang 95% bootstrap)'); a.legend(frameon=False,fontsize=7.5,loc='upper center',bbox_to_anchor=(0.5,-0.1)); a.set_title('(a) Skenario A: semua famili gen',loc='left',fontsize=10)
a=ax[1]; e=rf[(rf.split=='acak')].pivot(index='target',columns='scen',values='AUC').reindex(tg[:4]); x=np.arange(4); a.bar(x-0.2,e.A,0.4,color=INK,label='A: semua'); a.bar(x+0.2,e.B,0.4,color='#E0A100',label='B: tanpa gen kelas sasaran'); a.set_ylim(0.8,1.0); a.set_xticks(x); a.set_xticklabels(['karb.','sefal.','aminog.','fluorok.'],fontsize=8); a.legend(frameon=False,fontsize=7.5,loc='upper center',bbox_to_anchor=(0.5,-0.1)); a.set_title('(b) Pembagian acak: A vs B',loc='left',fontsize=10)
plt.tight_layout(); save('figures/laporan/F11_AUC_random_forest.png')
# ---- F12 importansi
fig,ax=plt.subplots(2,2,figsize=(11,7.4))
for a,(t,nm) in zip(ax.flat,[('carbapenem','Karbapenem'),('cephalosporin','Sefalosporin'),('aminoglycoside','Aminoglikosida'),('MDR','MDR (>= 3 kelas)')]):
    d=im[(im.target==t)&(im.scen=='A')&(im.split=='acak')].head(8).iloc[::-1]; col=[SEA if (kk==t) else (INK if kk==kk else GR) for kk in d.kelas]
    a.barh(d.gen,d.turun_auc,xerr=d.sd,color=col,error_kw=dict(lw=0.8,capsize=1.5)); a.set_title(nm,loc='left',fontsize=10); a.set_xlabel('Penurunan AUC saat gen diacak')
    for yi,(g,r_,s_) in enumerate(zip(d.gen,d.pct_gen_pada_R,d.pct_gen_pada_S)): a.text(1.02,yi,f'{k(r_,0)}% vs {k(s_,0)}%',fontsize=7.5,va='center',color='#444',transform=a.get_yaxis_transform())
    a.set_xlim(0,(d.turun_auc+d.sd).max()*1.05)
fig.text(0.01,0.0,'Merah = gen sekelas obat sasaran; biru gelap = gen kelas lain; abu-abu = famili belum dikurasi. Angka di kanan: % isolat memiliki gen pada kelompok resisten vs rentan (data latih).',fontsize=8,color='#555'); plt.tight_layout(); save('figures/laporan/F12_importansi_RF.png')
# ---- F13 alur cerita
fig,ax=plt.subplots(figsize=(11,6.6)); ax.set_xlim(0,12); ax.set_ylim(0,7.4); ax.axis('off')
rows=[('T1 Gen dominan','Famili kurasi: SHV, OmpK35/36, OXA-lain, CTX-M tertinggi;\nkarbapenemase: OXA-48 dan KPC (18-16%)','K1'),('T2 Asia Tenggara vs dunia','NDM 26,7% vs 4,4%; OXA-48 33,4% vs 11,2%; KPC 6,7% vs 20,6%;\nMCR-1 hanya di Asia Tenggara; fenotipe: sefalosporin 98% vs 91%','K2'),
('T3 Tren antartahun','NDM naik di Asia Tenggara (OR 1,16/tahun); SUL dan DFR naik;\nOXA-48 dan KPC tidak bertren nyata','K3'),('T4 Gen vs fenotipe','Sensitivitas karbapenem 55% (22% Asia Tenggara), spesifisitas 96%;\nnaik ke 86% pada anotasi dalam','K4'),
('T5 Random forest','AUC 0,91-0,98 acak; temporal 0,83-0,93; geografis sebagian gagal;\nAAC dominan untuk MDR dan aminoglikosida','K5'),('T6 Ketahanan hasil','Anotasi tidak acak (ST258 31% vs 11%); NDM tetap OR 2,9-9,7\ndi semua uji; KPC berbalik arah antaranalisis','K6')]
for i,(t,s,kk) in enumerate(rows):
    y=6.6-i*1.2; ax.add_patch(FancyBboxPatch((0.2,y-0.45),2.6,0.9,boxstyle='round,pad=0.02,rounding_size=0.1',fc='#DCE8F5',ec=INK)); ax.text(1.5,y,t,ha='center',va='center',fontsize=9,weight='bold')
    ax.add_patch(FancyBboxPatch((3.3,y-0.45),6.7,0.9,boxstyle='round,pad=0.02,rounding_size=0.1',fc='#FFF8E1',ec=INK)); ax.text(6.65,y,s,ha='center',va='center',fontsize=8.3)
    ax.add_patch(FancyBboxPatch((10.5,y-0.45),1.2,0.9,boxstyle='round,pad=0.02,rounding_size=0.1',fc='#E2F0D9',ec=INK)); ax.text(11.1,y,kk.replace('K','Kesimpulan '),ha='center',va='center',fontsize=7.2,weight='bold')
    ax.annotate('',xy=(3.3,y),xytext=(2.8,y),arrowprops=dict(arrowstyle='-|>',color=INK)); ax.annotate('',xy=(10.5,y),xytext=(10.0,y),arrowprops=dict(arrowstyle='-|>',color=INK))
ax.text(1.5,7.25,'Tujuan',ha='center',weight='bold'); ax.text(6.65,7.25,'Temuan inti',ha='center',weight='bold'); ax.text(11.1,7.25,'Kesimpulan',ha='center',weight='bold'); save('figures/laporan/F13_alur_cerita.png')

# ---- M2 desain data latih RF
fig,ax=plt.subplots(figsize=(10.5,7.6)); ax.set_xlim(0,12); ax.set_ylim(-0.6,9); ax.axis('off')
def bxx(x,y,w,h,t,fc,sub=None):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.12',fc=fc,ec=INK,lw=1.1))
    if sub: ax.text(x+w/2,y+h-0.3,t,ha='center',va='center',fontsize=9.5,weight='bold'); ax.text(x+w/2,y+(h-0.5)/2,sub,ha='center',va='center',fontsize=8,color='#444',linespacing=1.4)
    else: ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=9.5,weight='bold')
def ar(a,b,c,d): ax.add_patch(FancyArrowPatch((a,b),(c,d),arrowstyle='-|>',mutation_scale=13,color=INK,lw=1.2))
ax.text(6,8.7,'Cara menyiapkan dan melatih random forest',ha='center',fontsize=13,weight='bold')
bxx(2.6,7.2,6.8,1.1,'SQLite: v_isolate, v_gene_presence, v_class_status','#DCE8F5','satu baris per isolat beranotasi (2.672 isolat)')
ar(6,7.2,6,6.6)
bxx(2.2,5.5,7.6,1.1,'Matriks fitur X dan label y','#E2F0D9','X = ada/tidaknya famili gen (0/1; 250 famili yang ada pada >= 10 isolat)\ny = 1 resisten, 0 rentan (bukti laboratorium; intermediate dan tidak diuji dibuang)')
ar(3.2,5.5,2.0,4.9); ar(6,5.5,6,4.9); ar(8.8,5.5,10.0,4.9)
bxx(0.2,3.6,3.6,1.3,'Acak 70/30','#FFF3CD','benih 42; stratifikasi menurut label')
bxx(4.2,3.6,3.6,1.3,'Temporal','#FFF3CD','latih <= 2014, uji >= 2015')
bxx(8.2,3.6,3.6,1.3,'Geografis','#FFF3CD','latih dunia, uji Asia Tenggara')
ar(2,3.6,3.5,3.0); ar(6,3.6,6,3.0); ar(10,3.6,8.5,3.0)
bxx(2.2,1.7,7.6,1.3,'LATIH random forest (hanya data latih)','#EDE7F6','500 pohon, daun minimal 2, bobot kelas seimbang; ambang Youden dari prediksi OOB data latih')
ar(6,1.7,6,1.1)
bxx(2.2,-0.1,7.6,1.2,'UJI satu kali: AUC (selang bootstrap), sensitivitas, spesifisitas','#FDE2E4','lalu importansi permutasi pada data uji; % isolat berbawa gen pada R vs S')
ax.text(6,-0.5,'Skenario A: semua famili sebagai fitur. Skenario B: famili kurasi dari kelas obat target dibuang untuk menguji kebocoran informasi.',ha='center',fontsize=8.3,color='#555')
save('figures/laporan/M2_desain_data_latih.png')
# ---- M1 lapisan SQL
fig,ax=plt.subplots(figsize=(11,5.2)); ax.set_xlim(0,14); ax.set_ylim(0,6.2); ax.axis('off')
def bx(x,y,w,h,t,sub,fc):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.12',fc=fc,ec=INK,lw=1.1)); ax.text(x+w/2,y+h-0.32,t,ha='center',fontsize=9.5,weight='bold'); ax.text(x+w/2,y+(h-0.55)/2,sub,ha='center',va='center',fontsize=8,color='#444',linespacing=1.45)
ax.text(7,5.9,'Lapisan SQL: dari tabel mentah sampai jawaban',ha='center',fontsize=13,weight='bold')
L=[(0.2,'01 skema','10 tabel dasar, PK, FK,\nCHECK, indeks','#DCE8F5'),(2.9,'02 view','status per kelas obat,\nMDR, kehadiran gen,\nv_isolate','#E2F0D9'),(5.6,'04 tabel ringkasan','gen x wilayah x periode,\nkelas obat, keseluruhan','#E2F0D9'),(8.3,'05 QC dan sensitivitas','11 pemeriksaan,\npenyebut seragam,\nklon, tahun','#FFF3CD'),(11.0,'03 dan 06 query','41 query: window,\nCTE rekursif, EXCEPT,\nsensitivitas, pivot','#FDE2E4')]
for x,t,s_,c in L: bx(x,2.3,2.7,2.5,t,s_,c)
for x in (2.9,5.6,8.3,11.0): ax.add_patch(FancyArrowPatch((x-0.2,3.55),(x,3.55),arrowstyle='-|>',mutation_scale=12,color=INK,lw=1.2))
ax.text(7,1.5,'Urutan wajib: 01 -> isi data (R) -> 02 -> 04 -> 05 -> 03 dan 06. Setiap file dapat diulang (DROP IF EXISTS lalu CREATE).',ha='center',fontsize=9,color='#555')
ax.text(7,0.9,'Jalankan sekaligus tanpa sqlite3: python3 tools/run_sql.py     Uji semua query: python3 tests/test_sql.py',ha='center',fontsize=9,color='#555',family='DejaVu Sans Mono')
save('figures/laporan/M1_lapisan_SQL.png')
print('ok')
