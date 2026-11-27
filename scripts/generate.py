#!/usr/bin/env python3
"""Generate the synthetic nf-core/mag test dataset. See README.md for details."""

import argparse
import csv
import gzip
import hashlib
import io
import os
import shutil
import subprocess
import urllib.request
import zipfile
from collections.abc import Iterable
from pathlib import Path

SEED = 1
# Mean coverage of each read type = coverage.tsv x this factor
SCALE = {"paired": 0.25, "single": 0.5, "ont": 0.5}
NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession"
HOST_URL = "https://raw.githubusercontent.com/nf-core/test-datasets/mag/host_reference/genome.hg38.chr21_10000bp_region.fa"


def main(outdir: Path, genomes_tsv: Path, coverage_tsv: Path, model: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    for d in ("refs", "reads", "tmp"):
        (outdir / d).mkdir(exist_ok=True)

    with open(genomes_tsv) as f:
        genomes = {row["genome"]: row["accession"] for row in csv.DictReader(f, delimiter="\t")}
    with open(coverage_tsv) as f:
        coverage = {row.pop("genome"): row for row in csv.DictReader(f, delimiter="\t")}

    samples = list(next(iter(coverage.values())))
    os.chdir(outdir)

    # 1. References: one FASTA per genome, records renamed to <genome>_<accession>
    for genome, accession in genomes.items():
        archive = zipfile.ZipFile(
            io.BytesIO(fetch(f"{NCBI}/{accession}/download?include_annotation_type=GENOME_FASTA"))
        )
        [member] = [
            n
            for n in archive.namelist()
            if n.startswith(f"ncbi_dataset/data/{accession}/") and n.endswith("_genomic.fna")
        ]
        Path(f"refs/{genome}.fa").write_text(rename_records(archive.read(member).decode(), genome))
    Path("refs/host.fa").write_text(rename_records(fetch(HOST_URL).decode(), "host"))

    # Uppercase soft-masked bases and turn IUPAC codes into N: ISS copies them into reads, and
    # read trimmers only accept ACGTN. Also keep the ground truth and every record's length.
    record_genome, record_length, community = {}, {}, []
    for ref in sorted(Path("refs").glob("*.fa")):
        for line in ref.read_text().splitlines():
            if line.startswith(">"):
                record = line[1:]
                record_genome[record], record_length[record] = ref.stem, 0
                community.append(line)
            else:
                record_length[record] += len(line)
                community.append("".join(b if b in "ACGTN" else "N" for b in line.upper()))
    Path("tmp/community.fa").write_text("\n".join(community) + "\n")
    write_tsv("record_to_genome.tsv", record_genome.items())

    def record_coverage(sample: str, kind: str) -> tuple[str, dict[str, float]]:
        """Per-record coverage table: every record gets its genome's coverage x the read type's factor"""
        path = f"tmp/{sample}.{kind}.cov"
        cov = {r: float(coverage[g][sample]) * SCALE[kind] for r, g in record_genome.items()}
        write_tsv(path, ((r, f"{c:g}") for r, c in cov.items()))
        return path, cov

    reads = read_fastq(model)
    mean_length = round(sum(len(r[1]) - 1 for r in reads) / len(reads), 1)  # as seqkit stats reports it

    for sample in samples:
        # 2. Illumina reads. Single-end tests read only R1, so they get their own set at a higher coverage.
        # ISS writes reads grouped by record, so shuffle both mates with the same seed.
        iss(record_coverage(sample, "paired")[0], f"tmp/{sample}")
        iss(record_coverage(sample, "single")[0], f"tmp/{sample}_single")
        for r in (1, 2):
            shuffle_to_gz(f"tmp/{sample}_R{r}.fastq", f"reads/{sample}_R{r}.fastq.gz")
        shuffle_to_gz(f"tmp/{sample}_single_R1.fastq", f"reads/{sample}_se.fastq.gz")

        # 3. Nanopore reads; readfaker takes a read count, so derive it from the bases needed
        path, cov = record_coverage(sample, "ont")
        n = int(sum(record_length[r] * c for r, c in cov.items()) / mean_length)
        subprocess.run(
            [
                "readfaker",
                "--reference=tmp/community.fa",
                f"--input={model}",
                f"--abundance={path}",
                f"--num-reads={n}",
                f"--seed={SEED}",
                "--circular",
                f"--output=tmp/{sample}_ont.fastq",
            ],
            check=True,
        )
        write_gz(f"reads/{sample}_ont.fastq.gz", Path(f"tmp/{sample}_ont.fastq").read_text())

    # 4. Two sequencing runs of the first sample (its two halves) for multi-run tests. Listing the
    # same files twice duplicates every read, which makes SPAdes error correction stall.
    first = samples[0]
    for r in (1, 2):
        records = read_fastq(Path(f"reads/{first}_R{r}.fastq.gz"))
        half = len(records) // 2
        write_gz(f"reads/{first}_run1_R{r}.fastq.gz", "".join("".join(x) for x in records[:half]))
        write_gz(f"reads/{first}_run2_R{r}.fastq.gz", "".join("".join(x) for x in records[half:]))

    Path("md5sums.txt").write_text(
        "".join(
            f"{hashlib.md5(p.read_bytes()).hexdigest()}  ./{p.name}\n"
            for p in sorted(Path("reads").glob("*.fastq.gz"))
        )
    )
    shutil.rmtree("tmp")


def download_references(genomes_tsv: Path, outdir: Path) -> None:
    with open(genomes_tsv) as f:
        genomes = {row["genome"]: row["accession"] for row in csv.DictReader(f, delimiter="\t")}

    for genome, accession in genomes.items():
        archive = zipfile.ZipFile(
            io.BytesIO(fetch(f"{NCBI}/{accession}/download?include_annotation_type=GENOME_FASTA"))
        )
        [member] = [
            n
            for n in archive.namelist()
            if n.startswith(f"ncbi_dataset/data/{accession}/") and n.endswith("_genomic.fna")
        ]
        (outdir / f"refs/{genome}.fa").write_text(rename_records(archive.read(member).decode(), genome))
    (outdir / "refs/host.fa").write_text(rename_records(fetch(HOST_URL).decode(), "host"))


def fetch(url: str) -> bytes:
    """Fetch a URL and return its bytes"""
    with urllib.request.urlopen(url) as response:
        data: bytes = response.read()  # urlopen is typed as returning Any
    return data


def rename_records(fasta: str, prefix: str) -> str:
    """FASTA text with each header reduced to its ID and prefixed: >ID desc -> >prefix_ID"""
    return "".join(
        f">{prefix}_{line[1:].split()[0]}\n" if line.startswith(">") else line
        for line in fasta.splitlines(keepends=True)
    )


def read_fastq(path: Path) -> list[list[str]]:
    """FASTQ records as lists of 4 lines (with newlines)"""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        lines = f.readlines()
    return [lines[i : i + 4] for i in range(0, len(lines), 4)]


def write_tsv(path: str, rows: Iterable[Iterable[str]]) -> None:
    with open(path, "w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def write_gz(path: str, text: str) -> None:
    with gzip.GzipFile(path, "wb", compresslevel=9, mtime=0) as f:
        f.write(text.encode())


def shuffle_to_gz(fastq: str, out: str) -> None:
    """seqkit shuffle, kept because the read order (and so the run halves) depends on its RNG"""
    shuffled = subprocess.run(
        ["seqkit", "shuffle", f"--rand-seed={SEED}", fastq], check=True, capture_output=True, text=True
    ).stdout
    write_gz(out, shuffled)


def iss(coverage_file: str, output: str) -> None:
    # HiSeq error model: SPAdes 4.1.0 hangs in error correction on NovaSeq-model reads from ISS 2.0.1.
    # --cpus 1: ISS 2.0.1 crashes with --coverage_file and several cpus.
    subprocess.run(
        [
            "iss",
            "generate",
            "--genomes=tmp/community.fa",
            f"--coverage_file={coverage_file}",
            "--model=hiseq",
            f"--seed={SEED}",
            "--cpus=1",
            f"--output={output}",
            "--quiet",
        ],
        check=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--genomes", type=Path, required=True, help="TSV of genomes and their RefSeq accessions"
    )
    parser.add_argument(
        "--coverage", type=Path, required=True, help="TSV of relative coverage of each genome per sample"
    )
    parser.add_argument(
        "--ont-model", type=Path, required=True, help="real Nanopore reads for readfaker's model"
    )
    parser.add_argument("--outdir", type=Path, required=True, help="output directory")
    args = parser.parse_args()
    main(args.outdir.resolve(), args.genomes.resolve(), args.coverage.resolve(), args.ont_model.resolve())
