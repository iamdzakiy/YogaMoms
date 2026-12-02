#!/usr/bin/env python3
"""
tools/train_all.py : latih SEMUA pasangan latih_*/uji_*.csv dalam satu folder sekaligus.
  python3 tools/train_all.py <folder_data_latih> [berkas_hasil.csv]
Contoh: python3 tools/train_all.py output/ml output/ml/hasil_model.csv
Untuk tiap pasangan: latih random forest (500 pohon) HANYA pada data
latih, nilai pada data uji (AUC, sensitivitas, spesifisitas pada ambang Youden). Hasil semua model digabung ke satu tabel.
"""
import sys, glob, os, re, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve

d = sys.argv[1] if len(sys.argv) > 1 else "output/ml"
keluar = sys.argv[2] if len(sys.argv) > 2 else os.path.join(d, "hasil_model.csv")
berkas = sorted(glob.glob(os.path.join(d, "latih_*.csv")))
if not berkas: sys.exit(f"Tidak ada latih_*.csv di {d}")

baris = []
for f in berkas:
    nama = re.sub(r"^latih_|\.csv$", "", os.path.basename(f))
    fu = os.path.join(d, f"uji_{nama}.csv")
    if not os.path.exists(fu): print("lewati (tidak ada pasangan uji):", nama); continue
    tr, te = pd.read_csv(f), pd.read_csv(fu)
    fit = [c for c in tr.columns if c.startswith("g_")]
    if tr["y"].nunique() < 2 or te["y"].nunique() < 2: print("lewati (label hanya satu kelas):", nama); continue
    target, skenario, bagi = nama.rsplit("_", 2)
    m = RandomForestClassifier(n_estimators=500, min_samples_leaf=2, class_weight="balanced_subsample", oob_score=True, random_state=42, n_jobs=-1).fit(tr[fit], tr["y"])
    fpr, tpr, th = roc_curve(tr["y"], m.oob_decision_function_[:, 1]); amb = th[np.argmax(tpr - fpr)]   # ambang dari data latih
    p = m.predict_proba(te[fit])[:, 1]; yte = te["y"].values; pred = p >= amb
    baris.append(dict(target=target, skenario=skenario, pembagian=bagi, model="RandomForest", n_latih=len(tr), n_uji=len(te),
                      pct_resisten_latih=round(100*tr["y"].mean(), 1), n_fitur=len(fit), AUC=round(roc_auc_score(yte, p), 3),
                      AUC_OOB=round(roc_auc_score(tr["y"], m.oob_decision_function_[:, 1]), 3),
                      sensitivitas=round((pred & (yte == 1)).sum()/max((yte == 1).sum(), 1), 3),
                      spesifisitas=round((~pred & (yte == 0)).sum()/max((yte == 0).sum(), 1), 3)))
    print(f"selesai: {nama}")
h = pd.DataFrame(baris); h.to_csv(keluar, index=False)
print(f"\n{len(h)} baris hasil ({h[['target','skenario','pembagian']].drop_duplicates().shape[0]} pasangan) -> {keluar}\n")
print(h.pivot_table(index=["target", "skenario"], columns="pembagian", values="AUC").to_string())
