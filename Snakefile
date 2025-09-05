import os, re
from glob import glob

# ---------- constants ----------
SIF        = "rnaseq.sif"                           # adjust if needed
BIN        = "/opt/conda/envs/rnaseq/bin"           # inside the SIF
STAR_INDEX = "resources/genome/star_index"          # prebuilt STAR index
OUT        = "results"

THREADS_FASTQC = 2
THREADS_TRIM   = 4
THREADS_STAR   = 8

# ---------- sample discovery ----------
r1s = sorted(glob("data/*_R1.fastq.gz"))
SAMPLES = [re.sub(r"_R1\.fastq\.gz$", "", os.path.basename(p)) for p in r1s if os.path.exists(f"data/{os.path.basename(p).replace('_R1','_R2')}")]
if not SAMPLES:
    raise ValueError("No R1/R2 pairs found in ./data. Expected <sample>_R1.fastq.gz and <sample>_R2.fastq.gz")

# ---------- targets ----------
rule all:
    input:
        # per-sample FastQC
        expand(f"{OUT}" + "/{sample}/fastqc/{sample}_R1_fastqc.html", sample=SAMPLES),
        expand(f"{OUT}" + "/{sample}/fastqc/{sample}_R2_fastqc.html", sample=SAMPLES),
        # per-sample trimmed reads
        expand(f"{OUT}" + "/{sample}/trimmed/{sample}_R1_val_1.fq.gz", sample=SAMPLES),
        expand(f"{OUT}" + "/{sample}/trimmed/{sample}_R2_val_2.fq.gz", sample=SAMPLES),
        # per-sample STAR BAM
        expand(f"{OUT}" + "/{sample}/star/{sample}_Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        # per-sample MultiQC
        expand(f"{OUT}" + "/{sample}/multiqc/multiqc_report.html", sample=SAMPLES)

# ---------- rules ----------
rule fastqc_R1:
    input:  "data/{sample}_R1.fastq.gz"
    output: f"{OUT}" + "/{sample}/fastqc/{sample}_R1_fastqc.html"
    threads: THREADS_FASTQC
    shell:
        r"""
        mkdir -p {OUT}/{wildcards.sample}/fastqc
        singularity exec {SIF} {BIN}/fastqc --threads {threads} -o {OUT}/{wildcards.sample}/fastqc {input}
        """

rule fastqc_R2:
    input:  "data/{sample}_R2.fastq.gz"
    output: f"{OUT}" + "/{sample}/fastqc/{sample}_R2_fastqc.html"
    threads: THREADS_FASTQC
    shell:
        r"""
        mkdir -p {OUT}/{wildcards.sample}/fastqc
        singularity exec {SIF} {BIN}/fastqc --threads {threads} -o {OUT}/{wildcards.sample}/fastqc {input}
        """

rule trim_galore:
    input:
        r1="data/{sample}_R1.fastq.gz",
        r2="data/{sample}_R2.fastq.gz"
    output:
        r1=f"{OUT}" + "/{sample}/trimmed/{sample}_R1_val_1.fq.gz",
        r2=f"{OUT}" + "/{sample}/trimmed/{sample}_R2_val_2.fq.gz"
    threads: THREADS_TRIM
    log: f"{OUT}" + "/logs/trim_galore/{sample}.log"
    shell:
        r"""
        mkdir -p {OUT}/{wildcards.sample}/trimmed {OUT}/logs/trim_galore
        singularity exec {SIF} {BIN}/trim_galore \
          --paired --gzip --cores {threads} \
          -o {OUT}/{wildcards.sample}/trimmed \
          {input.r1} {input.r2} &> {log}
        test -s {output.r1}
        test -s {output.r2}
        """

rule star_align:
    input:
        r1=f"{OUT}" + "/{sample}/trimmed/{sample}_R1_val_1.fq.gz",
        r2=f"{OUT}" + "/{sample}/trimmed/{sample}_R2_val_2.fq.gz"
    output:
        bam=f"{OUT}" + "/{sample}/star/{sample}_Aligned.sortedByCoord.out.bam"
    threads: THREADS_STAR
    log: f"{OUT}" + "/logs/star/{sample}.log"
    params:
        tmp="/tmp/STAR_{sample}_$RANDOM"
    shell:
        r"""
        mkdir -p {OUT}/{wildcards.sample}/star {OUT}/logs/star
        singularity exec {SIF} {BIN}/STAR \
          --runThreadN {threads} \
          --limitBAMsortRAM 28105999387 \
          --genomeDir {STAR_INDEX} \
          --readFilesIn {input.r1} {input.r2} \
          --readFilesCommand "gunzip -c" \
          --outFileNamePrefix {OUT}/{wildcards.sample}/star/{wildcards.sample}_ \
          --outSAMtype BAM SortedByCoordinate \
          --outTmpDir {params.tmp} &> {log}
        test -s {output.bam} || (tail -n 120 {log} >&2; exit 1)
        """

rule multiqc:
    input:
        fq1=f"{OUT}" + "/{sample}/fastqc/{sample}_R1_fastqc.html",
        fq2=f"{OUT}" + "/{sample}/fastqc/{sample}_R2_fastqc.html",
        bam=f"{OUT}" + "/{sample}/star/{sample}_Aligned.sortedByCoord.out.bam"
    output:
        html=f"{OUT}" + "/{sample}/multiqc/multiqc_report.html"
    shell:
        r"""
        mkdir -p {OUT}/{wildcards.sample}/multiqc
        singularity exec {SIF} {BIN}/multiqc \
          {OUT}/{wildcards.sample} \
          -o {OUT}/{wildcards.sample}/multiqc \
          -n multiqc_report.html -f
        """
