# Synthetic test dataset for nf-core/mag

A small, fully synthetic metagenome for CI tests of nf-core/mag.
It has two samples with different abundance profiles, so binners that use differential coverage have a signal to work with.

## Community

Four bacteria, a eukaryote and a phage from NCBI RefSeq, chosen for small size (fast assembly, binning and per-bin annotation) and distinct GC content.
The eukaryote is a microsporidian fungus, the smallest eukaryotic genome in RefSeq at chromosome level, for tools such as Tiara and MetaEuk.
The phage is lambda, which the geNomad test database (`databases/genomad/genomad_db_subset_v1.9.tar.gz` in nf-core/test-datasets) was built to detect.

| Genome            | Accession       | Organism                                        | Size (Mb) | GC (%) | Records        |
| ----------------- | --------------- | ----------------------------------------------- | --------- | ------ | -------------- |
| `encephalitozoon` | GCF_000146465.1 | Encephalitozoon intestinalis ATCC 50506         | 2.22      | 41.5   | 11 chromosomes |
| `chlamydia`       | GCF_000008725.1 | Chlamydia trachomatis D/UW-3/CX                 | 1.04      | 41.5   | chromosome     |
| `tropheryma`      | GCF_000007485.1 | Tropheryma whipplei str. Twist                  | 0.93      | 46.5   | chromosome     |
| `treponema`       | GCF_000008605.1 | Treponema pallidum subsp. pallidum str. Nichols | 1.14      | 53.0   | chromosome     |
| `rickettsia`      | GCF_000195735.1 | Rickettsia prowazekii str. Madrid E             | 1.11      | 29.0   | chromosome     |
| `lambda`          | GCF_000840245.1 | Escherichia phage Lambda                        | 0.05      | 49.9   | genome         |

A 500 kb region of human chromosome 21 (`host_reference/genome.hg38.chr21_10000bp_region.fa` from the `mag` branch of nf-core/test-datasets) is added at low coverage as host contamination.

Relative coverage of each genome per sample is set in [`input/coverage.tsv`](input/coverage.tsv).
`generate.py` scales it per read type: a quarter for paired-end Illumina reads, half for single-end Illumina reads and half for Nanopore reads.
This is the lowest coverage where every binner still produces bins; the assemblies are fragmented, which is fine for testing the pipeline flow.
Single-end reads are a separate set at twice the paired-end coverage: at a quarter, MaxBin2 finds too few marker genes and stops the run.

In the single-end reads, `rickettsia` is ancient DNA: short fragments (log-normal lengths, median 55 bp) with deamination damage (Briggs model, C to T at 5' ends and G to A at 3' ends), simulated with [gargammel](https://github.com/grenaud/gargammel) at twice the single-end coverage so it still assembles.
The other genomes in those reads are modern, so tools such as pydamage have damaged and undamaged contigs to tell apart.

## Files

| Path                                             | Description                                              |
| ------------------------------------------------ | -------------------------------------------------------- |
| **Input**                                        |                                                          |
| `input/genomes.tsv`                              | Genomes of the community, with their RefSeq accessions   |
| `input/coverage.tsv`                             | Relative coverage of each genome per sample              |
| `input/ont_model_sup_v5.2.0.fastq.gz`                       | Real Nanopore reads that readfaker learns its model from |
| **Scripts**                                      |                                                          |
| `scripts/generate.py`                            | Downloads the references and simulates the reads         |
| `scripts/build_cat_db.py`                        | Builds the CAT_pack database                             |
| **Results**                                      |                                                          |
| `results/reads/sample{1,2}_R{1,2}.fastq.gz`      | Illumina paired-end reads, 2x126 bp                      |
| `results/reads/sample{1,2}_se.fastq.gz`          | Illumina single-end reads, 126 bp, plus ancient DNA      |
| `results/reads/sample1_run{1,2}_R{1,2}.fastq.gz` | The two halves of sample1, as two sequencing runs        |
| `results/reads/sample{1,2}_ont.fastq.gz`         | Oxford Nanopore reads                                    |
| `results/refs/*.fa`                              | Reference genomes the reads were simulated from          |
| `results/record_to_genome.tsv`                   | Ground truth: reference record to genome                 |
| `results/md5sums.txt`                            | Checksums of the reads                                   |
| `results/databases/cat/synthetic_cat.tar.gz`     | CAT_pack database (see below)                            |

Read names carry their origin.
Illumina reads are named `<genome>_<record>_<n>_<m>/<mate>` by InSilicoSeq.
Nanopore reads have an `XO:Z:<genome>_<record>:<start>-<end>:<strand>` comment written by readfaker.

## How it was generated

Illumina reads are simulated with [InSilicoSeq](https://github.com/HadrienG/InSilicoSeq) (HiSeq error model), ancient DNA with gargammel's `fragSim` and `deamSim`, and Nanopore reads with [readfaker](https://github.com/dialvarezs/readfaker).
All tools are pinned in [`pixi.toml`](pixi.toml).

```bash
pixi run generate       # writes results/, except the CAT_pack database
pixi run build-cat-db   # builds in work/catdb, writes the tarball to results/databases/cat/
```

With the same tool versions the output of `generate.py` is identical, byte for byte.

readfaker takes read lengths and quality strings from `input/ont_model_sup_v5.2.0.fastq.gz`: R10.4.1 reads from a public ONT Open Data POD5 (rapid barcoding kit SQK-RBK114-96, bacterial isolates), basecalled with dorado 2.1.2 and the `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` model:

```bash
curl -O https://ont-open-data.s3.amazonaws.com/nomiss_96BC_P2I_SUP_2026/raw/pod5/PBK98658_853a956f_57f83f46_0.pod5
dorado basecaller sup --kit-name SQK-RBK114-96 --max-reads 40000 ./ > sup.bam
samtools fastq -F 0x900 sup.bam | gzip > ont_model_sup_v5.2.0.fastq.gz
```

The CAT_pack database holds the proteins of the six genomes plus those of _Nanoarchaeum equitans_ (GCF_000008085.1) and phage phiX174 (GCF_000819615.1), with the NCBI taxonomy cut down to their lineages.
The archaeon and the phage are not in the reads: they give root and "cellular organisms" several children, as in a real database, and without them CAT_pack 6.0.1 crashes when it adds suggestive asterisks to a lineage.

## Known issue: SPAdes read error correction

On this data, the read error correction step of SPAdes (BayesHammer, 4.1.0 and 4.3.0) stalls for hours at 100% CPU on some inputs.
It depends on the amount and content of the reads, not on a single read: subsets of a stalling input finish in about a minute.
Duplicated reads (the same files given as two runs, hence the two halves of sample1) and reads from InSilicoSeq's NovaSeq error model made it more likely.
Tests should run SPAdes with `--spades_options '--only-assembler'`, which skips that step and is also faster.

## Known issue: eukaryotic bins in GTDB-Tk

GTDB-Tk places the bins of the eukaryote in the archaeal tree, and with the GTDB-Tk mock-up database used in the tests (which has no archaeal genomes) pplacer fails.
Tests that run GTDB-Tk should also run `--bin_domain_classification`, so Tiara keeps eukaryotic bins out of it.
