#!/usr/bin/env bash
# Generates the synthetic nf-core/mag test dataset. See README.md for details.
# Usage: generate.sh <outdir> <ont_model.fastq.gz>
set -euo pipefail

OUTDIR=$1
ONT_MODEL=$(realpath "$2")   # absolute, since the script changes into OUTDIR
HERE=$(cd "$(dirname "$0")" && pwd)
SHORT_SCALE=${SHORT_SCALE:-1}   # multiplies every coverage in coverage.tsv for Illumina reads
LONG_SCALE=${LONG_SCALE:-1}     # same, for Nanopore reads
SINGLE_SCALE=${SINGLE_SCALE:-$SHORT_SCALE}  # same, for the single-end Illumina reads
SEED=${SEED:-1}
HOST_URL=https://raw.githubusercontent.com/nf-core/test-datasets/mag/host_reference/genome.hg38.chr21_10000bp_region.fa

mkdir -p "$OUTDIR"/{refs,reads,tmp}
cd "$OUTDIR"

# 1. References: one FASTA per genome, records renamed to <genome>_<accession>
tail -n +2 "$HERE/genomes.tsv" | while IFS=$'\t' read -r genome accession _; do
    [[ -s refs/$genome.fa ]] && continue
    curl -sSfL -o "tmp/$genome.zip" \
        "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$accession/download?include_annotation_type=GENOME_FASTA"
    unzip -p "tmp/$genome.zip" "ncbi_dataset/data/$accession/*_genomic.fna" |
        sed -E "s/^>([^ ]+).*/>${genome}_\1/" > "refs/$genome.fa"
done
[[ -s refs/host.fa ]] || curl -sSfL "$HOST_URL" | sed -E 's/^>([^ ]+).*/>host_\1/' > refs/host.fa
# Uppercase soft-masked bases and turn IUPAC codes into N: ISS copies them into reads, and
# read trimmers only accept ACGTN
awk '/^>/ { print; next } { s = toupper($0); gsub(/[^ACGTN]/, "N", s); print s }' refs/*.fa > tmp/community.fa

# 2. Per-record coverage for each sample: genome coverage x scale, applied to all its records
samples=$(head -1 "$HERE/coverage.tsv" | cut -f2-)
col=2
for sample in $samples; do
    for kind in short long single; do
        case $kind in short) scale=$SHORT_SCALE ;; long) scale=$LONG_SCALE ;; single) scale=$SINGLE_SCALE ;; esac
        awk -F'\t' -v c=$col -v s="$scale" 'NR > 1 { print $1 "\t" $c * s }' "$HERE/coverage.tsv" |
            while IFS=$'\t' read -r genome cov; do
                grep '^>' "refs/$genome.fa" | sed "s/^>//; s/$/\t$cov/"
            done > "tmp/$sample.$kind.cov.tsv"
    done
    col=$((col + 1))
done

# 3. Illumina paired-end reads (HiSeq error model; SPAdes 4.1.0 hangs in error correction on
# NovaSeq-model reads from ISS 2.0.1). ISS writes reads grouped by record, so
# shuffle both mates with the same seed (same record count, so the same permutation).
# --cpus 1: ISS 2.0.1 crashes with --coverage_file and several cpus.
for sample in $samples; do
    iss generate --genomes tmp/community.fa --coverage_file "tmp/$sample.short.cov.tsv" \
        --model hiseq --seed "$SEED" --cpus 1 --output "tmp/$sample" --quiet
    for r in 1 2; do
        seqkit shuffle -s "$SEED" "tmp/${sample}_R$r.fastq" 2>/dev/null | gzip -9n > "reads/${sample}_R$r.fastq.gz"
    done
    # Single-end tests use only R1, so they get their own set at SINGLE_SCALE
    iss generate --genomes tmp/community.fa --coverage_file "tmp/$sample.single.cov.tsv" \
        --model hiseq --seed "$SEED" --cpus 1 --output "tmp/${sample}_single" --quiet
    seqkit shuffle -s "$SEED" "tmp/${sample}_single_R1.fastq" 2>/dev/null | gzip -9n > "reads/${sample}_se.fastq.gz"
done

# 4. Nanopore reads: readfaker with the same relative depths; read count from the model's mean length
mean_len=$(seqkit stats -T "$ONT_MODEL" | awk 'NR == 2 { print $7 }')
for sample in $samples; do
    bases=$(awk -F'\t' 'NR == FNR { cov[$1] = $2; next } /^>/ { id = substr($1, 2) } !/^>/ { len[id] += length($0) }
        END { for (id in len) b += len[id] * cov[id]; printf "%d", b }' "tmp/$sample.long.cov.tsv" tmp/community.fa)
    n=$(awk -v b="$bases" -v m="$mean_len" 'BEGIN { printf "%d", b / m }')
    readfaker -r tmp/community.fa -i "$ONT_MODEL" -a "tmp/$sample.long.cov.tsv" \
        -n "$n" -s "$SEED" --circular -o "tmp/${sample}_ont.fastq"
    gzip -9n < "tmp/${sample}_ont.fastq" > "reads/${sample}_ont.fastq.gz"
done

# 5. Two sequencing runs of sample1 (its two halves) for multi-run tests. Listing the same files
# twice duplicates every read, which makes SPAdes error correction stall.
first=$(samples_arr=($samples); echo "${samples_arr[0]}")
half=$(( $(zcat "reads/${first}_R1.fastq.gz" | wc -l) / 8 ))
for r in 1 2; do
    seqkit range -r "1:$half" "reads/${first}_R$r.fastq.gz" 2>/dev/null | gzip -9n > "reads/${first}_run1_R$r.fastq.gz"
    seqkit range -r "$((half + 1)):-1" "reads/${first}_R$r.fastq.gz" 2>/dev/null | gzip -9n > "reads/${first}_run2_R$r.fastq.gz"
done

# 6. Ground truth (record -> genome) and checksums
for f in refs/*.fa; do grep '^>' "$f" | sed "s/^>//; s/$/\t$(basename "$f" .fa)/"; done > record_to_genome.tsv
(cd reads && md5sum ./*.fastq.gz > ../md5sums.txt)
rm -rf tmp
