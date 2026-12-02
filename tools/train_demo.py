#!/usr/bin/env python3
"""
tools/train_demo.py : contoh MELATIH random forest dari data latih (setara R/07).
  python3 tools/train_demo.py output/ml cephalosporin A acak
Langkah: (1) baca latih_*.csv dan uji_*.csv, (2) latih random forest (500 pohon) HANYA pada data latih,
(3) prediksi data uji, (4) hitung AUC, sensitivitas, spesifisitas pada ambang Youden (dipilih dari data latih, lewat OOB),
(5) tampilkan gen terpenting (importansi permutasi) dan persen isolat berbawa gen pada kelompok resisten vs rentan.
Data uji tidak boleh dipakai saat melatih atau memilih parameter: inilah yang membuat nilai AUC jujur.
"""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.metrics import roc_auc_score, roc_curve
a = sys.argv[1:]
d, t, sk, vl = (a + ["output/ml", "cephalosporin", "A", "acak"][len(a):])[:4]
tr = pd.read_csv(f"{d}/latih_{t}_{sk}_{vl}.csv"); te = pd.read_csv(f"{d}/uji_{t}_{sk}_{vl}.csv")
fit = [c for c in tr.columns if c.startswith("g_")]
Xtr, ytr, Xte, yte = tr[fit], tr["y"].values, te[fit], te["y"].values
print(f"latih n={len(tr)} (resisten {ytr.mean():.1%}) | uji n={len(te)} (resisten {yte.mean():.1%}) | fitur={len(fit)}")
rf = RandomForestClassifier(n_estimators=500, min_samples_leaf=2, class_weight="balanced_subsample", oob_score=True, random_state=42, n_jobs=-1).fit(Xtr, ytr)
fpr, tpr, th = roc_curve(ytr, rf.oob_decision_function_[:, 1]); ambang = th[np.argmax(tpr - fpr)]
p = rf.predict_proba(Xte)[:, 1]; pred = p >= ambang
sens = (pred & (yte == 1)).sum() / max((yte == 1).sum(), 1); spes = (~pred & (yte == 0)).sum() / max((yte == 0).sum(), 1)
print(f"Random Forest  AUC uji={roc_auc_score(yte, p):.3f}  AUC OOB latih={roc_auc_score(ytr, rf.oob_decision_function_[:, 1]):.3f}  sensitivitas={sens:.3f}  spesifisitas={spes:.3f}")
pi = permutation_importance(rf, Xte, yte, scoring="roc_auc", n_repeats=10, random_state=42, n_jobs=-1)
o = np.argsort(-pi.importances_mean)[:10]
print("gen terpenting (penurunan AUC | % berbawa gen pada R | pada S):")
for i in o:
    print(f"  {fit[i][2:]:14s} {pi.importances_mean[i]:.4f} | {100*Xtr[fit[i]][ytr==1].mean():5.1f}% | {100*Xtr[fit[i]][ytr==0].mean():5.1f}%")
