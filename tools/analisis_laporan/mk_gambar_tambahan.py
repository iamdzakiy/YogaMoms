"""Gambar 13 (perbandingan kawasan) dan Gambar 14 (UniProt dan PubMed) serta tabel pendukungnya.
Jalankan dari akar repo: python3 tools/analisis_laporan/mk_gambar_tambahan.py
Membaca db/amr_kp.sqlite.gz (atau DB lokal bila ada), data/csv/clean_uniprot_protein.csv, data/csv/clean_pubmed_trend.csv.
"""
import gzip, json, math, os, shutil, sqlite3, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
SEA = '#D1495B'; ROW = '#3D6A99'; GR = '#8D99AE'; INK = '#222B3A'
BLUES = {'NAEU': '#3D6A99', 'SA': '#6F93BC', 'ME': '#9DB7D5', 'LAIN': '#C9D8EA'}
LAB = {'SEA': 'Asia Tenggara', 'NAEU': 'Amerika Utara dan Eropa', 'SA': 'Asia Selatan', 'ME': 'Timur Tengah', 'LAIN': 'Kawasan lain'}
OUT = 'figures/laporan'; TAB = 'output/laporan'
os.makedirs(OUT, exist_ok=True); os.makedirs(TAB, exist_ok=True)
def kn(x): return f'{x:,.0f}'.replace(',', '.')
def kk(x, d=1): return f'{x:.{d}f}'.replace('.', ',')
db = os.environ.get('AMR_DB', '/tmp/amr_tambahan.sqlite')
if not os.path.exists(db):
    with gzip.open('db/amr_kp.sqlite.gz', 'rb') as f, open(db, 'wb') as g: shutil.copyfileobj(f, g)
c = sqlite3.connect(db)
iso = pd.read_sql('select genome_id, region from v_isolate', c)
gp = pd.read_sql('select genome_id, gene_family from v_gene_presence', c)
iso = iso[iso.genome_id.isin(set(gp.genome_id))].copy()
pres = gp.assign(v=1).pivot_table(index='genome_id', columns='gene_family', values='v', aggfunc='max', fill_value=0) > 0
iso['g'] = iso.region.map({'Southeast Asia': 'SEA', 'North America': 'NAEU', 'Europe': 'NAEU', 'South Asia': 'SA', 'Middle East': 'ME'}).fillna('LAIN')
def orci(a, b, c_, d):
    if min(a, b, c_, d) == 0: a, b, c_, d = [x + .5 for x in (a, b, c_, d)]
    o = a * d / (b * c_); se = math.sqrt(1 / a + 1 / b + 1 / c_ + 1 / d)
    return o, o * math.exp(-1.96 * se), o * math.exp(1.96 * se)
GEN = ['NDM', 'OXA-48-LIKE', 'KPC', 'CTX-M', 'TET', 'QNR']
reg = []
for g in GEN:
    s = iso[iso.g == 'SEA'].genome_id; a = int(pres.reindex(s, fill_value=False)[g].sum()); b = len(s) - a
    for k in ['SEA', 'NAEU', 'SA', 'ME', 'LAIN']:
        w = iso[iso.g == k].genome_id; x = int(pres.reindex(w, fill_value=False)[g].sum()); n = len(w)
        r = dict(gen=g, kawasan=k, n=n, k=x, pct=100 * x / n)
        if k != 'SEA':
            o = orci(a, b, x, n - x); r.update(OR_sea_vs=o[0], lo=o[1], hi=o[2])
        reg.append(r)
reg = pd.DataFrame(reg); reg.to_csv(f'{TAB}/t_kawasan.csv', index=False)
# ---- Gambar 14
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5.2), gridspec_kw={'width_ratios': [1.5, 1]})
order = ['SEA', 'NAEU', 'SA', 'ME', 'LAIN']; w = 0.16; x = np.arange(len(GEN))
for i, k in enumerate(order):
    v = [reg[(reg.gen == g) & (reg.kawasan == k)].pct.iat[0] for g in GEN]
    n = int(reg[reg.kawasan == k].n.iat[0])
    a1.bar(x + (i - 2) * w, v, w, color=SEA if k == 'SEA' else BLUES[k], label=f'{LAB[k]} (n = {kn(n)})')
    for xi, vi in zip(x, v): a1.text(xi + (i - 2) * w, vi + 1, kk(vi, 0), ha='center', fontsize=6.5, rotation=90)
a1.set_xticks(x); a1.set_xticklabels(['NDM', 'OXA-48-like', 'KPC', 'CTX-M', 'TET', 'qnr']); a1.set_ylabel('Isolat beranotasi pembawa gen (%)')
a1.set_ylim(0, 105); a1.legend(frameon=False, fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.09), ncol=3); a1.set_title('(a) Prevalensi gen menurut kawasan', loc='left', fontsize=10)
ypos = 0; yt = []; yl = []
for g in GEN:
    for k, mk in (('NAEU', 'o'), ('SA', 's'), ('ME', '^')):
        r = reg[(reg.gen == g) & (reg.kawasan == k)].iloc[0]
        a2.errorbar(r.OR_sea_vs, ypos, xerr=[[r.OR_sea_vs - r.lo], [r.hi - r.OR_sea_vs]], fmt=mk, color=BLUES[k] if k != 'ME' else '#5E86B3', ecolor=GR, capsize=2, ms=5)
        ypos -= 1
    yt.append(ypos + 2); yl.append(g if g != 'QNR' else 'qnr'); ypos -= 0.6
a2.axvline(1, color=INK, ls='--', lw=0.8); a2.set_xscale('log'); a2.set_yticks(yt); a2.set_yticklabels(yl)
a2.set_xlabel('Rasio odds Asia Tenggara terhadap kawasan pembanding (IK 95%, skala log)'); a2.set_title('(b) OR terhadap tiap pembanding', loc='left', fontsize=10)
from matplotlib.lines import Line2D
a2.legend(handles=[Line2D([], [], marker=m, color=BLUES[k] if k != 'ME' else '#5E86B3', ls='', label=LAB[k]) for k, m in (('NAEU', 'o'), ('SA', 's'), ('ME', '^'))], frameon=False, fontsize=8, loc='lower right')
plt.tight_layout(); plt.savefig(f'{OUT}/F13_kawasan.png', dpi=200, bbox_inches='tight', facecolor='white'); plt.close()
# ---- UniProt dan PubMed
u = pd.read_csv('data/csv/clean_uniprot_protein.csv'); p = pd.read_csv('data/csv/clean_pubmed_trend.csv')
ref = pd.read_csv('ref/gene_family_ref.csv') if os.path.exists('ref/gene_family_ref.csv') else pd.read_csv('data/csv/clean_gene_family_ref.csv')
u['kp'] = u.organism.str.startswith('Klebsiella pneumoniae')
t = u.groupby('gene_family').agg(entri=('uniprot_id', 'size'), swiss=('reviewed', 'sum'), kp=('kp', 'sum'), lmed=('length', 'median'), lmin=('length', 'min'), lmaks=('length', 'max')).reset_index()
t = t.merge(ref[['gene_family', 'drug_class', 'ambler_class']], on='gene_family', how='left').sort_values('entri', ascending=False)
t.to_csv(f'{TAB}/t_uniprot.csv', index=False)
pm = p.assign(per=pd.cut(p.year, [2009, 2014, 2019, 2025, 2026], labels=['2010-2014', '2015-2019', '2020-2025', '2026'])).pivot_table(index='gene_family', columns='per', values='n_pubs', aggfunc='sum', observed=False)
prev = pres.mean() * 100
pm['total_2010_2025'] = pm[['2010-2014', '2015-2019', '2020-2025']].sum(axis=1)
pm['prev_isolat_pct'] = [prev.get(f, np.nan) for f in pm.index]
pm = pm.sort_values('total_2010_2025', ascending=False); pm.to_csv(f'{TAB}/t_pubmed.csv')
rho, pv = spearmanr(pm.total_2010_2025, pm.prev_isolat_pct)
json.dump(dict(rho=rho, p=pv, n_entri=int(len(u)), n_swiss=int(u.reviewed.sum()), n_kp=int(u.kp.sum()), n_fam=int(u.gene_family.nunique()), n_pub=int(p.n_pubs.sum())), open(f'{TAB}/res_uniprot_pubmed.json', 'w'))
fig = plt.figure(figsize=(12, 7.6)); gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1])
ax = fig.add_subplot(gs[:, 0]); tt = t.iloc[::-1]; y = np.arange(len(tt))
ax.barh(y, tt.kp, color='#7A5C99', label='K. pneumoniae'); ax.barh(y, tt.entri - tt.kp, left=tt.kp, color='#CBB8DD', label='Spesies lain')
ax.set_yticks(y); ax.set_yticklabels(tt.gene_family, fontsize=8); ax.set_xlabel('Entri UniProt'); ax.legend(frameon=False, fontsize=8, loc='lower right')
ax.set_title('(a) Entri UniProt per famili (n = 1.820)', loc='left', fontsize=10)
ax = fig.add_subplot(gs[0, 1]); cols = {'KPC': '#D98324', 'NDM': '#2E8B57', 'OXA-48-LIKE': '#7A5C99', 'CTX-M': '#8C564B'}
for f, d in p.groupby('gene_family'):
    ax.plot(d.year, d.n_pubs, color=cols.get(f, '#C5CAD3'), lw=2.2 if f in cols else 1, zorder=3 if f in cols else 1)
    if f in cols: ax.text(2026.2, d.n_pubs.iloc[-1], f if f != 'OXA-48-LIKE' else 'OXA-48', fontsize=8, color=cols[f], va='center')
ax.set_xlim(2010, 2028.4); ax.set_xticks([2010, 2014, 2018, 2022, 2026]); ax.set_ylabel('Artikel PubMed per tahun'); ax.set_title('(b) Tren publikasi (2026 belum lengkap)', loc='left', fontsize=10)
ax = fig.add_subplot(gs[1, 1])
ax.scatter(pm.prev_isolat_pct, pm.total_2010_2025, color=GR, s=36, zorder=3)
for f, r in pm.iterrows(): ax.annotate(f if f != 'OXA-48-LIKE' else 'OXA-48', (r.prev_isolat_pct, r.total_2010_2025), xytext=(4, 3), textcoords='offset points', fontsize=7.5)
ax.set_yscale('log'); ax.set_xlabel('Prevalensi pada 2.672 isolat beranotasi (%)'); ax.set_ylabel('Artikel 2010-2025 (skala log)')
ax.set_title(f'(c) Publikasi dan prevalensi (rho = {kk(rho, 2)}; p = {kk(pv, 2)})', loc='left', fontsize=10)
plt.tight_layout(); plt.savefig(f'{OUT}/F14_uniprot_pubmed.png', dpi=200, bbox_inches='tight', facecolor='white'); plt.close()
print('ok', rho, pv)
