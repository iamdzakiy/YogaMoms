#!/usr/bin/env bash
# =====================================================================
# cli/explore_apis.sh : uji ketiga REST API dari terminal (curl + jq) SEBELUM menulis kode R.
# Jalankan dari folder ROOT proyek. Hasilnya = bahan slide "Profil database", "elemen REST API", dan angka POPULASI untuk 5V (Volume).
# Pakai:  bash cli/explore_apis.sh      (butuh: curl, jq)
# =====================================================================
set -uo pipefail
UA="BI4118-student-project (${PROJECT_CONTACT:-10423020@mahasiswa.itb.ac.id})"
c() { curl -sS --max-time 60 -A "$UA" "$@"; }
hr() { printf '\n==== %s ====\n' "$1"; }

hr "1a. BV-BRC: populasi genome K. pneumoniae (filter taxon_lineage_ids)"
c "https://www.bv-brc.org/api/genome/?eq(taxon_lineage_ids,573)&select(genome_id,genome_name)&limit(3,0)" \
  -H "Accept: application/solr+json" | jq '{numFound: .response.numFound, contoh: [.response.docs[].genome_name]}'
echo ">> PERIKSA: semua 'contoh' harus Klebsiella pneumoniae. Kalau bukan (mis. Pseudanabaena), filter RQL tidak bekerja!"

hr "1b. BV-BRC: yang punya panel AMR laboratorium"
c 'https://www.bv-brc.org/api/genome/?and(eq(taxon_lineage_ids,573),eq(antimicrobial_resistance_evidence,%22AMR%20Panel%22))&limit(1,0)' \
  -H "Accept: application/solr+json" | jq '.response.numFound'

hr "1c. BV-BRC: lihat nama field yang tersedia (1 dokumen)"
c "https://www.bv-brc.org/api/genome/?eq(taxon_lineage_ids,573)&limit(1,0)" -H "Accept: application/solr+json" | jq '.response.docs[0] | keys'

hr "1d. BV-BRC: fenotipe AMR satu genome (ganti ID bila perlu) -- uji sintaks in() dengan tanda kutip"
GID=$(c "https://www.bv-brc.org/api/genome/?eq(taxon_lineage_ids,573)&select(genome_id)&limit(1,0)" -H "Accept: application/solr+json" | jq -r '.response.docs[0].genome_id')
echo "genome_id contoh: $GID"
c "https://www.bv-brc.org/api/genome_amr/?in(genome_id,(%22${GID}%22))&select(genome_id,antibiotic,resistant_phenotype,evidence)&limit(5,0)" \
  -H "Accept: application/solr+json" | jq '{numFound: .response.numFound, docs: .response.docs}'

hr "1e. BV-BRC: gen AMR (sp_gene, sumber CARD) satu genome"
c "https://www.bv-brc.org/api/sp_gene/?and(in(genome_id,(%22${GID}%22)),eq(property,%22Antibiotic%20Resistance%22),eq(source,CARD))&select(gene,product,source)&limit(5,0)" \
  -H "Accept: application/solr+json" | jq '{numFound: .response.numFound, docs: .response.docs}'

hr "1f. BV-BRC: demo PAGINASI -- halaman 1 vs halaman 2 harus beda"
for off in 0 3; do
  c "https://www.bv-brc.org/api/genome/?eq(taxon_lineage_ids,573)&select(genome_id)&sort(%2Bgenome_id)&limit(3,${off})" \
    -H "Accept: application/solr+json" | jq -c "{offset: ${off}, ids: [.response.docs[].genome_id]}"
done

hr "2a. NCBI BioSample: esearch (JSON) -- jumlah record K. pneumoniae"
c 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term=%22Klebsiella%20pneumoniae%22%5BOrganism%5D&retmax=0&retmode=json' | jq '.esearchresult.count'

hr "2b. NCBI BioSample: efetch XML satu record, tampilkan atribut penting"
UID=$(c 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term=%22Klebsiella%20pneumoniae%22%5BOrganism%5D&retmax=1&retmode=json' | jq -r '.esearchresult.idlist[0]')
c "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=${UID}&retmode=xml" | grep -E 'Attribute .*harmonized_name="(geo_loc_name|collection_date|host|isolation_source)"' | head -8

hr "3a. UniProt: populasi tiap famili (header x-total-results) -- UJI SEMUA uniprot_query di ref/gene_family_ref.csv"
# membaca kolom ke-1 (famili) dan ke-6 (kueri UniProt) dari ref/gene_family_ref.csv dengan python3 agar kutip CSV aman
python3 - <<'PY' > /tmp/uniprot_queries.tsv
import csv
for r in csv.DictReader(open("ref/gene_family_ref.csv")):
    print(r["gene_family"] + "\t" + r["uniprot_query"])
PY
while IFS=$'\t' read -r fam q; do
  n=$(curl -sS -G --max-time 60 -A "$UA" -D - -o /dev/null "https://rest.uniprot.org/uniprotkb/search" \
        --data-urlencode "query=${q}" --data-urlencode "size=1" --data-urlencode "format=tsv" --data-urlencode "fields=accession" | tr -d '\r' | awk -F': ' 'tolower($1)=="x-total-results"{print $2}')
  printf '%-12s %-60s -> %s entri\n' "$fam" "$q" "${n:-?}"
done < /tmp/uniprot_queries.tsv

hr "3b. UniProt: header Link untuk paginasi cursor"
curl -sS -G --max-time 60 -A "$UA" -D - -o /dev/null "https://rest.uniprot.org/uniprotkb/search" \
  --data-urlencode 'query=gene:blaSHV*' --data-urlencode 'size=5' --data-urlencode 'format=tsv' --data-urlencode 'fields=accession' | tr -d '\r' | grep -i '^link:'

hr "3c. UniProt: contoh baris TSV (perhatikan kolom Mass bertanda koma)"
curl -sS -G --max-time 60 -A "$UA" "https://rest.uniprot.org/uniprotkb/search" \
  --data-urlencode 'query=gene:blaSHV* AND reviewed:true' --data-urlencode 'size=3' --data-urlencode 'format=tsv' --data-urlencode 'fields=accession,gene_names,length,mass'

hr "4. PubMed (opsional): jumlah artikel KPC + Klebsiella tahun 2020"
c 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=(KPC%5Btiab%5D)%20AND%20(%22Klebsiella%20pneumoniae%22%5Btiab%5D)%20AND%20(2020%5Bdp%5D)&retmax=0&retmode=json' | jq '.esearchresult.count'
echo; echo "Catat semua angka populasi ini -> slide 'Karakteristik data (5V)'."
