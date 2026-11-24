# Synthetic test dataset for nf-core/mag

A small, fully synthetic metagenome for CI tests of nf-core/mag.
It has two samples with different abundance profiles, so binners that use differential coverage have a signal to work with.
Everything in this directory regenerates the data from public sources.

## Community

Five complete bacterial genomes from NCBI RefSeq, chosen for small size and distinct GC content.
There is no archaeon: the GTDB-Tk mock-up database used in the tests has no archaeal reference genomes, and GTDB-Tk fails when a bin is placed in the archaeal tree.

| Genome         | Accession       | Organism                                        | Domain   | Size (Mb) | GC (%) | Records                 |
| -------------- | --------------- | ----------------------------------------------- | -------- | --------- | ------ | ----------------------- |
| `aquifex`      | GCF_000008625.1 | Aquifex aeolicus VF5                            | Bacteria | 1.59      | 43.5   | chromosome + plasmid    |
| `chlamydia`    | GCF_000008725.1 | Chlamydia trachomatis D/UW-3/CX                 | Bacteria | 1.04      | 41.5   | chromosome              |
| `tropheryma`   | GCF_000007485.1 | Tropheryma whipplei str. Twist                  | Bacteria | 0.93      | 46.5   | chromosome              |
| `treponema`    | GCF_000008605.1 | Treponema pallidum subsp. pallidum str. Nichols | Bacteria | 1.14      | 53.0   | chromosome              |
| `rickettsia`   | GCF_000195735.1 | Rickettsia prowazekii str. Madrid E             | Bacteria | 1.11      | 29.0   | chromosome              |

Small genomes keep the assembly, binning and, above all, per-bin annotation steps fast.

A 500 kb region of human chromosome 21 (`host_reference/genome.hg38.chr21_10000bp_region.fa` in this branch) is added at low coverage as host contamination, so host removal has something to remove.
All references are uppercased and IUPAC codes are replaced by `N` before simulation.

Mean coverage of each genome per sample is set in [`coverage.tsv`](coverage.tsv), before the scale factors below.
The final data uses a quarter of it for paired-end Illumina reads, half for single-end Illumina reads and half for Nanopore reads.
This is the lowest coverage where every binner still produces bins: the assemblies are fragmented, which is fine for testing the pipeline flow, and the per-bin steps stay fast.
Single-end tests read only one file per sample, so they get their own reads at twice the paired-end coverage; at a quarter, MaxBin2 finds too few marker genes and stops the run.

## Files

| File                                       | Description                                                |
| ------------------------------------------ | ---------------------------------------------------------- |
| `reads/sample{1,2}_R{1,2}.fastq.gz`        | Illumina paired-end reads, 2x126 bp                        |
| `reads/sample{1,2}_se.fastq.gz`            | Illumina single-end reads, 126 bp                          |
| `reads/sample1_run{1,2}_R{1,2}.fastq.gz`   | The two halves of sample1, as two sequencing runs          |
| `reads/sample{1,2}_ont.fastq.gz`           | Oxford Nanopore reads                                      |
| `record_to_genome.tsv`                     | Ground truth: reference record to genome                   |
| `md5sums.txt`                              | Checksums of the reads                                     |
| `databases/cat/synthetic_cat.tar.gz`       | CAT_pack database (see below)                              |
| `samplesheets/*.csv`                       | mag samplesheets, with paths relative to this directory    |
| `refs/*.fa`                                | Reference genomes the reads were simulated from            |
| `ont_model.fastq.gz`                       | Real Nanopore reads that readfaker learns its model from   |

Read names carry their origin.
Illumina reads are named `<genome>_<record>_<n>_<m>/<mate>` by InSilicoSeq.
Nanopore reads have an `XO:Z:<genome>_<record>:<start>-<end>:<strand>` comment written by readfaker.

## How it was generated

Tools, all installed by [pixi](https://pixi.sh) from [`pixi.toml`](pixi.toml):

- [InSilicoSeq](https://github.com/HadrienG/InSilicoSeq) 2.0.1, HiSeq error model (SPAdes 4.1.0 hangs in read error correction on reads from the NovaSeq model)
- [readfaker](https://github.com/dialvarezs/readfaker) 0.4.0, built from source by the `install-readfaker` task, as it is not yet in Bioconda
- seqkit 2.14.0, samtools 1.25
- CAT_pack 6.0.1 (same version as the nf-core module)

The Nanopore error and length model comes from real R10.4.1 reads.
These were basecalled with dorado 2.1.2 and the `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` model from a public ONT Open Data POD5 (rapid barcoding kit SQK-RBK114-96, bacterial isolates):

```bash
curl -O https://ont-open-data.s3.amazonaws.com/nomiss_96BC_P2I_SUP_2026/raw/pod5/PBK98658_853a956f_57f83f46_0.pod5
dorado basecaller sup --kit-name SQK-RBK114-96 --max-reads 40000 ./ > sup.bam
samtools fastq -F 0x900 sup.bam | gzip > ont_model.fastq.gz
```

The resulting `ont_model.fastq.gz` is included next to this README, so the steps below can be run without basecalling.

Then:

```bash
pixi run generate       # SHORT_SCALE=0.25 SINGLE_SCALE=0.5 LONG_SCALE=0.5 SEED=1 ./generate.sh out ont_model.fastq.gz
pixi run build-cat-db   # ./build_cat_db.sh catdb
```

`generate.sh` downloads the genomes, builds per-record coverage tables, simulates Illumina reads with InSilicoSeq and Nanopore reads with readfaker, and writes the ground truth and checksums.
With the same seed and tool versions the output is identical, byte for byte.
Multi-run tests use the two halves of sample1 as its runs, not the same files twice, so a merged sample does not contain every read twice.
`build_cat_db.sh` downloads the proteins of the five genomes, of *Nanoarchaeum equitans* (GCF_000008085.1) and of phage phiX174 (GCF_000819615.1), plus the NCBI taxonomy, keeps only the lineages of these organisms, and runs `CAT_pack prepare`.
The archaeon and the phage are not in the reads. They make the database look like a real one, where root and "cellular organisms" have several children: without them CAT_pack 6.0.1 crashes when it adds suggestive asterisks to a lineage.

## Known issue: SPAdes read error correction

On this data, the read error correction step of SPAdes (BayesHammer) stalls for hours at 100% CPU on some inputs, in both SPAdes 4.1.0 and 4.3.0.
It depends on the amount and content of the reads, not on a single read: subsets of a stalling input finish in about a minute.
Duplicated reads (the same files given as two runs) and reads from the NovaSeq error model made it more likely.
The test profiles therefore run SPAdes with `--spades_options '--only-assembler'`, which skips that step and also makes the tests faster.
