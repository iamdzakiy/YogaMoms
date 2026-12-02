#!/usr/bin/env python3
"""
tools/export_train.py : membuat DATA LATIH dan DATA UJI untuk machine learning dari SQLite.
  python3 tools/export_train.py [db/amr_kp.sqlite] [output/ml]
Hasil (di folder output/ml):
  data_latih_master.csv      1 baris per isolat: id, area, tahun, label tiap target (y_*), penanda pembagian (split_*), kolom gen 0/1 (g_*)
  latih_<target>_<skenario>_<validasi>.csv  dan  uji_<target>_<skenario>_<validasi>.csv   (pasangan siap pakai)
  kamus_data_latih.csv       arti tiap kolom
Aturan (sama dengan R/07 dan rmd/05_data_latih.Rmd):
  fitur   = ada/tidaknya famili gen (0/1), hanya famili yang ada pada >= 10 isolat
  label   = 1 bila resisten (R) pada kelas obat itu, 0 bila sensitif (S); isolat dengan status I atau tidak diuji dibuang
  MDR     = resisten >= 3 kelas obat (dari >= 3 kelas yang diuji)
  skenario A = semua gen sebagai fitur | B = gen kelas obat target dibuang (menguji apakah model belajar dari gen lain/ko-okurens)
  validasi acak = 70% latih / 30% uji, benih tetap | temporal = latih tahun <= 2014, uji tahun >= 2015
"""
import sqlite3, sys, random, csv
from pathlib import Path
db  = sys.argv[1] if len(sys.argv) > 1 else "db/amr_kp.sqlite"
out = Path(sys.argv[2] if len(sys.argv) > 2 else "output/ml"); out.mkdir(parents=True, exist_ok=True)
SEED, MIN_ISOLAT, TAHUN_BATAS = 42, 10, 2014
TARGET = ["cephalosporin", "fluoroquinolone", "aminoglycoside", "carbapenem", "MDR"]
con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
iso = con.execute("SELECT genome_id, area, collection_year, mdr FROM v_isolate WHERE n_gene_families > 0").fetchall()
ids = [r[0] for r in iso]; idset = set(ids)
pres = {}
for g, f in con.execute("SELECT genome_id, gene_family FROM v_gene_presence"):
    if g in idset: pres.setdefault(f, set()).add(g)
fam = sorted(f for f, s in pres.items() if len(s) >= MIN_ISOLAT)
stat = {}
for g, dc, cs in con.execute("SELECT genome_id, drug_class, class_status FROM v_class_status"):
    stat.setdefault(g, {})[dc] = cs
ref = dict(con.execute("SELECT gene_family, COALESCE(drug_class,'') FROM gene_family_ref").fetchall())
rnd = random.Random(SEED); idx = list(range(len(ids))); rnd.shuffle(idx)
n_lat = round(0.7 * len(ids)); acak = {ids[i]: ("latih" if k < n_lat else "uji") for k, i in enumerate(idx)}
def temporal(y): return "" if y is None else ("latih" if y <= TAHUN_BATAS else "uji")
def label(g, mdr, t):
    if t == "MDR": return "" if mdr is None else int(mdr)
    s = stat.get(g, {}).get(t)
    return "" if s not in ("R", "S") else int(s == "R")
head = ["genome_id", "area", "tahun"] + [f"y_{t}" for t in TARGET] + ["split_acak", "split_temporal"] + [f"g_{f}" for f in fam]
rows = []
for g, area, yr, mdr in iso:
    rows.append([g, area, "" if yr is None else yr] + [label(g, mdr, t) for t in TARGET] + [acak[g], temporal(yr)] + [int(g in pres[f]) for f in fam])
def tulis(path, hdr, data):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(hdr); w.writerows(data)
tulis(out / "data_latih_master.csv", head, rows)
hi = {h: k for k, h in enumerate(head)}
n_pasang = 0
for t in TARGET:
    for sk in ("A", "B"):
        if sk == "B" and t == "MDR": continue
        buang = {f for f in fam if ref.get(f) == t} if sk == "B" else set()
        kol = [f for f in fam if f not in buang]
        hdr = ["genome_id", "y"] + [f"g_{f}" for f in kol]
        for vl, sc in (("acak", "split_acak"), ("temporal", "split_temporal")):
            for bagian, nama in (("latih", "latih"), ("uji", "uji")):
                data = [[r[0], r[hi[f"y_{t}"]]] + [r[hi[f"g_{f}"]] for f in kol]
                        for r in rows if r[hi[f"y_{t}"]] != "" and r[hi[sc]] == bagian]
                tulis(out / f"{nama}_{t}_{sk}_{vl}.csv", hdr, data); n_pasang += 1
kamus = [("genome_id", "ID genom BV-BRC (tidak dipakai sebagai fitur)"), ("area", "Southeast Asia / Rest of world / Unknown (metadata, bukan fitur)"),
         ("tahun", "tahun pengambilan sampel (dasar validasi temporal)"), ("y_<kelas>", "1 = resisten, 0 = sensitif, kosong = tidak diuji atau intermediate"),
         ("y_MDR", "1 = resisten >= 3 kelas obat"), ("split_acak", "latih atau uji (70/30 acak, benih 42)"), ("split_temporal", "latih (<= 2014) atau uji (>= 2015)"),
         ("g_<famili>", "1 = famili gen ada pada isolat, 0 = tidak ada")]
tulis(out / "kamus_data_latih.csv", ["kolom", "arti"], kamus)
print(f"isolat={len(rows)} fitur={len(fam)} berkas pasangan={n_pasang} -> {out}")
for t in TARGET:
    ya = [r for r in rows if r[hi[f'y_{t}']] != '']
    print(f"  {t:16s} n berlabel={len(ya):5d} resisten={sum(r[hi[f'y_{t}']] for r in ya):5d}")
