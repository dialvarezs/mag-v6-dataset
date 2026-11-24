#!/usr/bin/env bash
# Builds a small CAT_pack database from the proteins of the genomes in genomes.tsv, plus an
# archaeon and a phage that are not in the community.
# Usage: build_cat_db.sh <workdir>   (needs CAT_pack 6.0.1 with diamond, curl, unzip, python3)
set -euo pipefail

WORK=$1
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK/input" && cd "$WORK"

[[ -s nodes.dmp ]] || {
    curl -sSfLO https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
    tar xzf taxdump.tar.gz nodes.dmp names.dmp
}

# Proteins of each genome; every protein is assigned to its genome's taxid
: > input/proteins.faa
printf 'accession\taccession.version\ttaxid\tgi\n' > input/prot.accession2taxid
# Nanoarchaeum equitans and phage phiX174 give root and "cellular organisms" several children,
# as in a full database; CAT_pack 6.0.1 crashes on lineages with no such ancestor.
{ tail -n +2 "$HERE/genomes.tsv"; printf 'nanoarchaeum\tGCF_000008085.1\nphix174\tGCF_000819615.1\n'; } |
while IFS=$'\t' read -r genome accession _; do
    curl -sSfL -o "input/$genome.zip" \
        "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$accession/download?include_annotation_type=PROT_FASTA"
    taxid=$(curl -sSfL "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$accession/dataset_report" |
        python3 -c 'import sys, json; print(json.load(sys.stdin)["reports"][0]["organism"]["tax_id"])')
    unzip -p "input/$genome.zip" "ncbi_dataset/data/$accession/protein.faa" | sed -E 's/^>([^ ]+).*/>\1/' > "input/$genome.faa"
    cat "input/$genome.faa" >> input/proteins.faa
    grep '^>' "input/$genome.faa" | sed 's/^>//' |
        awk -v t="$taxid" '{ split($1, a, "."); print a[1] "\t" $1 "\t" t "\t0" }' >> input/prot.accession2taxid
done

# Keep only the taxonomy nodes on the lineages of the genomes
python3 - <<'EOF'
parent, rows = {}, {}
for line in open("nodes.dmp"):
    f = line.split("\t|\t")
    parent[f[0]] = f[1]
    rows[f[0]] = line
taxids = {l.split("\t")[2] for l in list(open("input/prot.accession2taxid"))[1:]}
keep = set()
for t in taxids:
    while t not in keep:
        keep.add(t)
        t = parent[t]
with open("input/nodes.dmp", "w") as out:
    out.writelines(rows[t] for t in sorted(keep, key=int))
with open("input/names.dmp", "w") as out:
    out.writelines(l for l in open("names.dmp") if l.split("\t|\t")[0] in keep and "scientific name" in l)
EOF

# CAT_pack writes synthetic_cat/{db,tax}, the layout mag expects inside the tarball
rm -rf synthetic_cat
CAT_pack prepare --db_fasta input/proteins.faa --acc2tax input/prot.accession2taxid \
    --names input/names.dmp --nodes input/nodes.dmp --db_dir synthetic_cat --common_prefix synthetic_cat
tar czf synthetic_cat.tar.gz synthetic_cat
