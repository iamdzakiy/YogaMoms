#!/usr/bin/env python3
"""
tools/export_full.py : ekspor hasil JOIN lengkap dari SQLite ke CSV.
  python3 tools/export_full.py db/amr_kp.sqlite output/join
Menulis tiga berkas:
  join_isolat_lebar.csv   1 baris = 1 isolat: genome + biosample + wilayah + status tiap kelas obat (R/I/S) + gen 0/1
  join_gen_panjang.csv    1 baris = 1 gen pada 1 isolat (genome JOIN amr_gene_hit JOIN gene_family_ref JOIN region_map)
  join_fenotipe_panjang.csv  1 baris = 1 uji antibiotik pada 1 isolat (genome JOIN genome_amr JOIN antibiotic_ref)
"""
import sys, os, sqlite3, pandas as pd
db = sys.argv[1] if len(sys.argv) > 1 else "db/amr_kp.sqlite"
out = sys.argv[2] if len(sys.argv) > 2 else "output/join"
os.makedirs(out, exist_ok=True)
c = sqlite3.connect(db)
q = lambda s: pd.read_sql_query(s, c)

dasar = q("""SELECT i.*, g.biosample_accession, g.assembly_accession, g.isolation_source, g.sequencing_platform,
                    g.genome_length, g.contigs
             FROM v_isolate i JOIN genome g ON g.genome_id = i.genome_id""")
kelas = q("SELECT genome_id, drug_class, class_status FROM v_class_status").pivot(index="genome_id", columns="drug_class", values="class_status")
kelas.columns = ["status_" + k for k in kelas.columns]
gen = q("SELECT DISTINCT genome_id, gene_family FROM v_gene_presence")
gen["v"] = 1
gen = gen.pivot(index="genome_id", columns="gene_family", values="v").fillna(0).astype(int)
gen.columns = ["g_" + k for k in gen.columns]
lebar = dasar.merge(kelas, how="left", left_on="genome_id", right_index=True).merge(gen, how="left", left_on="genome_id", right_index=True)
gc = [x for x in lebar.columns if x.startswith("g_")]; lebar[gc] = lebar[gc].fillna(0).astype(int)
lebar.to_csv(f"{out}/join_isolat_lebar.csv", index=False)

q("""SELECT g.genome_id, g.country, r.region, CASE WHEN g.country IS NULL THEN 'Unknown' WHEN r.is_sea = 1 THEN 'Southeast Asia' ELSE 'Rest of world' END AS area, g.collection_year, g.mlst, h.gene, h.gene_family, h.product, h.identity,
            f.drug_class AS kelas_obat_gen, f.ambler_class, f.carbapenemase
     FROM amr_gene_hit h JOIN genome g ON g.genome_id = h.genome_id
     LEFT JOIN gene_family_ref f ON f.gene_family = h.gene_family
     LEFT JOIN region_map r ON r.country = g.country""").to_csv(f"{out}/join_gen_panjang.csv", index=False)
q("""SELECT g.genome_id, g.country, r.region, CASE WHEN g.country IS NULL THEN 'Unknown' WHEN r.is_sea = 1 THEN 'Southeast Asia' ELSE 'Rest of world' END AS area, g.collection_year, a.antibiotic, b.drug_class, a.phenotype, a.evidence, a.mic
     FROM genome_amr a JOIN genome g ON g.genome_id = a.genome_id
     LEFT JOIN antibiotic_ref b ON b.antibiotic = a.antibiotic
     LEFT JOIN region_map r ON r.country = g.country""").to_csv(f"{out}/join_fenotipe_panjang.csv", index=False)
for f in sorted(os.listdir(out)):
    n = sum(1 for _ in open(f"{out}/{f}", encoding="utf-8")) - 1
    print(f"{f}: {n} baris")
