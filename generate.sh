#!/usr/bin/env bash
# Generates the synthetic nf-core/mag test dataset. See README.md for details.
# Usage: generate.sh <outdir> <ont_model.fastq.gz>
set -euo pipefail

OUTDIR=$1
ONT_MODEL=$(realpath "$2")   # absolute, since the script changes into OUTDIR
HERE=$(cd "$(dirname "$0")" && pwd)
SEED=1
# Mean coverage of each read type = coverage.tsv x this factor
declare -A SCALE=([paired]=0.25 [single]=0.5 [ont]=0.5)
HOST_URL=https://raw.githubusercontent.com/nf-core/test-datasets/mag/host_reference/genome.hg38.chr21_10000bp_region.fa

mkdir -p "$OUTDIR"/{refs,reads,tmp}
cd "$OUTDIR"

# 1. References: one FASTA per genome, records renamed to <genome>_<accession>
tail -n +2 "$HERE/genomes.tsv" | cut -f2 > tmp/accessions.txt
datasets download genome accession --inputfile tmp/accessions.txt --include genome --filename tmp/genomes.zip
tail -n +2 "$HERE/genomes.tsv" | while IFS=$'\t' read -r genome accession _; do
    unzip -p tmp/genomes.zip "ncbi_dataset/data/$accession/*_genomic.fna" |
        sed -E "s/^>([^ ]+).*/>${genome}_\1/" > "refs/$genome.fa"
done
curl -sSfL "$HOST_URL" | sed -E 's/^>([^ ]+).*/>host_\1/' > refs/host.fa
# Uppercase soft-masked bases and turn IUPAC codes into N: ISS copies them into reads, and
# read trimmers only accept ACGTN
awk '/^>/ { print; next } { s = toupper($0); gsub(/[^ACGTN]/, "N", s); print s }' refs/*.fa > tmp/community.fa
# Ground truth, also used below to give every record its genome's coverage
for f in refs/*.fa; do grep '^>' "$f" | sed "s/^>//; s/$/\t$(basename "$f" .fa)/"; done > record_to_genome.tsv

# Per-record coverage table: <sample> column of coverage.tsv x <factor>
record_cov() {
    awk -F'\t' -v s="$1" -v f="$2" 'NR == 1 { for (i = 2; i <= NF; i++) if ($i == s) c = i }
        NR == FNR { cov[$1] = $c * f; next } { print $1 "\t" cov[$2] }' "$HERE/coverage.tsv" record_to_genome.tsv
}

mean_len=$(seqkit stats -T "$ONT_MODEL" | awk 'NR == 2 { print $7 }')
samples=$(head -1 "$HERE/coverage.tsv" | cut -f2-)
for sample in $samples; do
    # 2. Illumina reads (HiSeq error model; SPAdes 4.1.0 hangs in error correction on NovaSeq-model
    # reads from ISS 2.0.1). Single-end tests read only R1, so they get their own set at a higher
    # coverage. --cpus 1: ISS 2.0.1 crashes with --coverage_file and several cpus.
    # ISS writes reads grouped by record, so shuffle both mates with the same seed.
    record_cov "$sample" "${SCALE[paired]}" > "tmp/$sample.paired.cov"
    record_cov "$sample" "${SCALE[single]}" > "tmp/$sample.single.cov"
    iss generate --genomes tmp/community.fa --coverage_file "tmp/$sample.paired.cov" \
        --model hiseq --seed "$SEED" --cpus 1 --output "tmp/$sample" --quiet
    iss generate --genomes tmp/community.fa --coverage_file "tmp/$sample.single.cov" \
        --model hiseq --seed "$SEED" --cpus 1 --output "tmp/${sample}_single" --quiet
    for r in 1 2; do
        seqkit shuffle -s "$SEED" "tmp/${sample}_R$r.fastq" 2>/dev/null | gzip -9n > "reads/${sample}_R$r.fastq.gz"
    done
    seqkit shuffle -s "$SEED" "tmp/${sample}_single_R1.fastq" 2>/dev/null | gzip -9n > "reads/${sample}_se.fastq.gz"

    # 3. Nanopore reads; readfaker takes a read count, so derive it from the bases needed
    record_cov "$sample" "${SCALE[ont]}" > "tmp/$sample.ont.cov"
    n=$(seqkit fx2tab -nil tmp/community.fa | awk -F'\t' -v m="$mean_len" \
        'NR == FNR { cov[$1] = $2; next } { b += $2 * cov[$1] } END { printf "%d", b / m }' "tmp/$sample.ont.cov" -)
    readfaker -r tmp/community.fa -i "$ONT_MODEL" -a "tmp/$sample.ont.cov" \
        -n "$n" -s "$SEED" --circular -o "tmp/${sample}_ont.fastq"
    gzip -9n < "tmp/${sample}_ont.fastq" > "reads/${sample}_ont.fastq.gz"
done

# 4. Two sequencing runs of the first sample (its two halves) for multi-run tests. Listing the
# same files twice duplicates every read, which makes SPAdes error correction stall.
first=${samples%%[[:space:]]*}
half=$(( $(zcat "reads/${first}_R1.fastq.gz" | wc -l) / 8 ))
for r in 1 2; do
    seqkit range -r "1:$half" "reads/${first}_R$r.fastq.gz" 2>/dev/null | gzip -9n > "reads/${first}_run1_R$r.fastq.gz"
    seqkit range -r "$((half + 1)):-1" "reads/${first}_R$r.fastq.gz" 2>/dev/null | gzip -9n > "reads/${first}_run2_R$r.fastq.gz"
done

(cd reads && md5sum ./*.fastq.gz > ../md5sums.txt)
rm -rf tmp
