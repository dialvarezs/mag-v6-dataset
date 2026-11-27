#!/usr/bin/env bash
# Builds a small CAT_pack database from the proteins of the genomes in genomes.tsv, plus an
# archaeon and a phage that are not in the community.
# Usage: build_cat_db.sh <workdir>
set -euo pipefail

WORK=$1
IN=$(cd "$(dirname "$0")/../input" && pwd)
mkdir -p "$WORK/input" && cd "$WORK"

[[ -s nodes.dmp ]] || {
    curl -sSfLO https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
    tar xzf taxdump.tar.gz nodes.dmp names.dmp
}

# Nanoarchaeum equitans and phage phiX174 give root and "cellular organisms" several children,
# as in a full database; CAT_pack 6.0.1 crashes on lineages with no such ancestor.
{ tail -n +2 "$IN/genomes.tsv" | cut -f2; printf 'GCF_000008085.1\nGCF_000819615.1\n'; } > input/accessions.txt
datasets download genome accession --inputfile input/accessions.txt --include protein --filename input/proteins.zip
datasets summary genome accession --inputfile input/accessions.txt --as-json-lines |
    dataformat tsv genome --fields accession,organism-tax-id --elide-header > input/taxids.tsv

# Proteins of each genome; every protein is assigned to its genome's taxid
: > input/proteins.faa
printf 'accession\taccession.version\ttaxid\tgi\n' > input/prot.accession2taxid
while IFS=$'\t' read -r accession taxid; do
    unzip -p input/proteins.zip "ncbi_dataset/data/$accession/protein.faa" | sed -E 's/^>([^ ]+).*/>\1/' |
        tee -a input/proteins.faa |
        awk -v t="$taxid" '/^>/ { id = substr($1, 2); split(id, a, "."); print a[1] "\t" id "\t" t "\t0" }' >> input/prot.accession2taxid
done < input/taxids.tsv

# Keep only the taxonomy nodes on the lineages of the genomes
python3 - <<'EOF'
parent, rows = {}, {}
for line in open("nodes.dmp"):
    f = line.split("\t|\t")
    parent[f[0]] = f[1]
    rows[f[0]] = line
taxids = {l.split("\t")[1].strip() for l in open("input/taxids.tsv")}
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
