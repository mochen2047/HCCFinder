# ==============================================================================
# Snakemake Pipeline for DNA Methylation Deconvolution (Version 1.0)
#
# This pipeline processes whole-genome bisulfite sequencing (WGBS) or targeted
# bisulfite-seq data to generate tissue deconvolution results from cfDNA samples.
# It covers the full workflow from raw FASTQ alignment to methylation calling,
# methylome construction, cell-type proportion estimation, and visualization.
#
# Workflow Stages:
# 1. Alignment:        biscuit align + samblaster + samtools sort/filter/index
# 2. Methylation Call: biscuit pileup & vcf2bed
# 3. CpG Processing:   Intersect with 450K array sites using bedtools
# 4. Methylome Build:  Create sample-specific methylation profile (CpG x beta values)
# 5. Deconvolution:    Estimate tissue contributions using NNLS-based R script
# 6. Visualization:    Pie chart (per sample) and stacked barplot (all samples)
# 7. Post-process:     Merge results, clean temp folders, combine HMS if available
#
# Configuration Flags:
# - save_all_temp_file: Keep all intermediate files (default: False)
# - save_bam_file:      Preserve filtered BAMs and indexes (default: False)
#
# Output Hierarchy:
#   results/
#   ├── biscuit_align/       - SAM files
#   ├── samblaster/          - QC'd SAMs and split reads
#   ├── samtools/            - BAMs and indexes
#   ├── biscuit_pileup/      - VCF methylation calls
#   ├── biscuit_vcf2bed/     - BED format methylation
#   ├── CpG_mapping/         - Intersected CpGs (bedgraph.gz)
#   ├── methylomeCreate/     - Final methylomes (CSV)
#   └── deconvolutionResult/ - Proportions, pie plots, barplots, HMS
#
# Usage:
#   snakemake --cores 12 --snakefile HCCFinder.snakefile
# ==============================================================================


configfile: "config.yaml"

import os
import math
import pandas as pd
import glob
from functools import reduce

# =========================== Configuration Flags =============================
SAVE_TEMP_FILES = config.get("save_all_temp_file", False)
SAVE_BAM_FILES = config.get("save_bam_file", False)


# ============================== Sample Setup =================================
sample_dataframe = pd.read_csv(config["sample_list"], sep="\t")
sample_dict = sample_dataframe.set_index("sample_name").to_dict(orient="index")
samples = list(sample_dict.keys())


# ========================= Output File Collection ============================
files = []

# Core results (always generated)
files.append(
    expand("results/methylomeCreate/{sample}/{sample}_methylome.csv", sample=samples)
)
files.append(
    expand("results/deconvolutionResult/{sample}/{sample}_deconvolution.csv",sample=samples,)
)
files.append(
    expand("results/deconvolutionResult/{sample}/{sample}_pie.pdf", sample=samples)
)

# Optional temp files
if config["save_all_temp_file"]:
    files.append(
        expand("results/biscuit_align/{sample}/{sample}.sam", sample=samples)
    )
    files.append(
        expand("results/samblaster/{sample}/{sample}.qc.sam", sample=samples)
    )
    files.append(
        expand("results/samtools/{sample}/{sample}.bam", sample=samples)
    )
    files.append(
        expand("results/biscuit_pileup/{sample}/{sample}_methylation.vcf", sample=samples)
    )
    files.append(
        expand("results/biscuit_vcf2bed/{sample}/{sample}.bed", sample=samples)
    )
    files.append(
        expand("results/CpG_mapping/{sample}/{sample}.bedgraph.gz", sample=samples)
    )
    files.append(
        expand("results/CpG_mapping/{sample}/{sample}_valid.txt", sample=samples)
    )

# BAM files (if explicitly requested)
if config["save_bam_file"]:
    files.append(
        expand("results/samtools/{sample}/{sample}.qc.bam", sample=samples)
    )
    files.append(
        expand("results/samtools/{sample}/{sample}.qc.bam.bai", sample=samples)
    )

# Multi-sample results (only if ≥2 samples)
if len(samples) >= 2:
    files.append(
        expand("results/methylomeCreate/allSamplesMethylome.csv")
    )
    files.append(
        expand("results/deconvolutionResult/allSamplesDeconvolution.csv")
    )
    files.append(
        expand("results/deconvolutionResult/allSamplesDeconvBarplot.pdf")
    )


# ============ Folders to Clean (only if not saving temp files) ===============
folders_to_clean = []
if not SAVE_TEMP_FILES:
    folders_to_clean = [
        "results/biscuit_align",
        "results/samblaster",
        "results/biscuit_pileup",
        "results/biscuit_vcf2bed",
        "results/CpG_mapping",
        "results/samtools",
    ]
    if SAVE_BAM_FILES and "results/samtools" in folders_to_clean:
        folders_to_clean.remove("results/samtools")


# ================================ Main Rule ==================================
rule all:
    input:
        files,


# ======================== Alignment & Preprocessing ==========================
rule biscuit_align:
    input:
        fastq_R1=lambda wildcards: sample_dict[wildcards.sample]["path_to_R1"],
        fastq_R2=lambda wildcards: sample_dict[wildcards.sample]["path_to_R2"],
    output:
        sam=(
            "results/biscuit_align/{sample}/{sample}.sam"
            if SAVE_TEMP_FILES
            else temp("results/biscuit_align/{sample}/{sample}.sam")
        ),
    params:
        #biscuit=config["biscuitScript"],
        threads=32,
        reference_genome=config["reference_genome"],
    resources:
        mem=24,
    log:
        "logs/biscuit/biscuit_align/{sample}.log",
    shell:
        """
        biscuit align -@ {params.threads} {params.reference_genome} {input.fastq_R1} {input.fastq_R2} > {output.sam} 2> {log}
        """


rule samblaster:
    input:
        "results/biscuit_align/{sample}/{sample}.sam",
    output:
        qc_sam=(
            "results/samblaster/{sample}/{sample}.qc.sam"
            if SAVE_TEMP_FILES
            else temp("results/samblaster/{sample}/{sample}.qc.sam")
        ),
        discordant=(
            "results/samblaster/{sample}/{sample}_discordant.sam"
            if SAVE_TEMP_FILES
            else temp("results/samblaster/{sample}/{sample}_discordant.sam")
        ),
        split=(
            "results/samblaster/{sample}/{sample}_split.sam"
            if SAVE_TEMP_FILES
            else temp("results/samblaster/{sample}/{sample}_split.sam")
        ),
        unmapped_fastq=(
            "results/samblaster/{sample}/{sample}_unmapped.fastq"
            if SAVE_TEMP_FILES
            else temp("results/samblaster/{sample}/{sample}_unmapped.fastq")
        ),
    params:
        #samblaster=config["samblasterScript"],
        mark_duplicates=lambda wc: (
            "-M" if config["samblaster"]["mark_duplicates"] else ""
        ),
        exclude_dups=lambda wc: (
            "--excludeDups" if config["samblaster"]["exclude_dups"] else ""
        ),
        add_mate_tags=lambda wc: (
            "--addMateTags" if config["samblaster"]["add_mate_tags"] else ""
        ),
        ignore_unmated=lambda wc: (
            "--ignoreUnmated" if config["samblaster"]["ignore_unmated"] else ""
        ),
        max_split_count=lambda wc: config["samblaster"]["max_split_count"],
        max_unmapped_bases=lambda wc: config["samblaster"]["max_unmapped_bases"],
        min_indel_size=lambda wc: config["samblaster"]["min_indel_size"],
        min_non_overlap=lambda wc: config["samblaster"]["min_non_overlap"],
        min_clip_size=lambda wc: config["samblaster"]["min_clip_size"],
    resources:
        mem=24,
    log:
        "logs/samblaster/{sample}.log",
    shell:
        """
        samblaster -i {input} -o {output.qc_sam} {params.mark_duplicates} {params.exclude_dups} {params.add_mate_tags} {params.ignore_unmated} \
        --maxSplitCount {params.max_split_count} --maxUnmappedBases {params.max_unmapped_bases} --minIndelSize {params.min_indel_size} \
        --minNonOverlap {params.min_non_overlap} --minClipSize {params.min_clip_size} -d {output.discordant} -s {output.split} -u {output.unmapped_fastq} 2> {log}
        """


rule sam2bam:
    input:
        qc_sam="results/samblaster/{sample}/{sample}.qc.sam",
    output:
        bam=(
            "results/samtools/{sample}/{sample}.bam"
            if SAVE_TEMP_FILES
            else temp("results/samtools/{sample}/{sample}.bam")
        ),
    params:
        #samtools=config["samtoolsScript"],
        threads=8,
    log:
        "logs/samtools/sam2bam/{sample}.log",
    shell:
        """
        samtools sort {input.qc_sam} -@ {params.threads} -o {output.bam} -O BAM 2> {log}
        """


rule bam_filter:
    input:
        bam="results/samtools/{sample}/{sample}.bam",
    output:
        qc_bam=(
            "results/samtools/{sample}/{sample}.qc.bam"
            if SAVE_BAM_FILES
            else temp("results/samtools/{sample}/{sample}.qc.bam")
        ),
    params:
        #samtools=config["samtoolsScript"],
        mapQ=lambda wc: config["samtools"]["mapQ"],
    log:
        "logs/samtools/bam_filter/{sample}.log",
    shell:
        """
        samtools view -b -q {params.mapQ} {input.bam} > {output.qc_bam} 2> {log}
        """


rule bam_index:
    input:
        qc_bam="results/samtools/{sample}/{sample}.qc.bam",
    output:
        index=(
            "results/samtools/{sample}/{sample}.qc.bam.bai"
            if SAVE_BAM_FILES
            else temp("results/samtools/{sample}/{sample}.qc.bam.bai")
        ),
    params:
        #samtools=config["samtoolsScript"],
        threads=4,
    log:
        "logs/samtools/bam_index/{sample}.log",
    shell:
        """
        samtools index -@ {params.threads} {input.qc_bam} 2> {log}
        """


# =========================== Methylation Calling =============================

rule biscuit_pileup:
    input:
        qc_bam="results/samtools/{sample}/{sample}.qc.bam",
        index="results/samtools/{sample}/{sample}.qc.bam.bai",
    output:
        vcf=(
            "results/biscuit_pileup/{sample}/{sample}_methylation.vcf"
            if SAVE_TEMP_FILES
            else temp("results/biscuit_pileup/{sample}/{sample}_methylation.vcf")
        ),
    params:
        #biscuit=config["biscuitScript"],
        threads=12,
        reference_genome=config["reference_genome"],
    log:
        "logs/biscuit/biscuit_pileup/{sample}.log",
    shell:
        """
        biscuit pileup -@ {params.threads} -o {output.vcf} {params.reference_genome} {input.qc_bam} 2> {log}
        """


rule biscuit_vcf2bed:
    input:
        vcf="results/biscuit_pileup/{sample}/{sample}_methylation.vcf",
    output:
        bed=(
            "results/biscuit_vcf2bed/{sample}/{sample}.bed"
            if SAVE_TEMP_FILES
            else temp("results/biscuit_vcf2bed/{sample}/{sample}.bed")
        ),
    params:
        #biscuit=config["biscuitScript"],
        extract_type=lambda wc: config["biscuit"]["extract_type"],
        minimum_coverage=lambda wc: config["biscuit"]["minimum_coverage"],
    log:
        "logs/biscuit/biscuit_vcf2bed/{sample}.log",
    shell:
        """
        biscuit vcf2bed -t {params.extract_type} -k {params.minimum_coverage} {input.vcf} > {output.bed} 2> {log}
        """


# ======================== CpG Mapping & Validation ===========================

rule CpG_mapping:
    input:
        bed="results/biscuit_vcf2bed/{sample}/{sample}.bed",
    output:
        map_bed=(
            "results/CpG_mapping/{sample}/{sample}.bedgraph.gz"
            if SAVE_TEMP_FILES
            else temp("results/CpG_mapping/{sample}/{sample}.bedgraph.gz")
        ),
    params:
        #bedtools=config["bedtoolsScript"],
        cgs_info_450k_array=config["cgs_info_450k_array"],
        genome_size=config["genome_size"],
    log:
        "logs/CpG_mapping/{sample}.log",
    shell:
        """
        bedtools intersect -a <(less {params.cgs_info_450k_array} | bedtools slop -i stdin -r 1 -l 0 -g {params.genome_size}) \
        -b <(zless {input.bed} | awk -v OFS="\t"  '{{print $1,$2,$3,$4}}' ) -wa -wb  | bedtools sort | bgzip -c > {output.map_bed} 2> {log}
        """


rule CpG_mapping_valid:
    input:
        map_bed="results/CpG_mapping/{sample}/{sample}.bedgraph.gz",
    output:
        valid_res=(
            "results/CpG_mapping/{sample}/{sample}_valid.txt"
            if SAVE_TEMP_FILES
            else temp("results/CpG_mapping/{sample}/{sample}_valid.txt")
        ),
    params:
        #bedtools=config["bedtoolsScript"],
        reference_genome=config["reference_genome"],
    shell:
        """
        zless {input.map_bed} | awk -v OFS="\t" '{{print $5,$6,$7,$8}}' | bedtools getfasta -bed stdin -fi {params.reference_genome} | grep -v chr | sort | uniq -c > {output.valid_res}
        """


# ========================= Methylome Construction ============================

rule methylomeCreate:
    input:
        map_bed="results/CpG_mapping/{sample}/{sample}.bedgraph.gz",
    output:
        samp_methylome="results/methylomeCreate/{sample}/{sample}_methylome.csv",
    params:
        #Rscript=config["Rscript"],
        methylomeCreate=config["methylomeCreateScript"],
        cgs_info_450k_array=config["cgs_info_450k_array"],
    log:
        "logs/methylomeCreate/{sample}.log",
    shell:
        """
        Rscript {params.methylomeCreate} -i {input.map_bed} -o {output.samp_methylome} -c {params.cgs_info_450k_array} 2> {log}
        """


rule mergeMethylome:
    input:
        expand(
            "results/methylomeCreate/{sample}/{sample}_methylome.csv",
            sample=samples,
        ),
    output:
        allSamplesMethylome="results/methylomeCreate/allSamplesMethylome.csv",
    run:
        import pandas as pd
        import re
        from functools import reduce

        dfs = []

        for i in sorted(input):
            df = pd.read_csv(i, usecols=[0, 1], sep=",", header=0)
            dfs.append(df)

        result = reduce(lambda x, y: pd.merge(x, y, how="inner", on=["CpGs"]), dfs)
        result.to_csv(output.allSamplesMethylome, index=False, sep=",")


# ============================== Deconvolution ================================

rule deconvolution:
    input:
        samp_methylome="results/methylomeCreate/{sample}/{sample}_methylome.csv",
    output:
        deconv_res="results/deconvolutionResult/{sample}/{sample}_deconvolution.csv",
    params:
        #Rscript=config["Rscript"],
        deconvolution=config["deconvolutionScript"],
        reference_atlas=config["reference_atlas"],
        concentration=(
            lambda wildcards: float(sample_dict[wildcards.sample]["Concentration"])
            if "Concentration" in sample_dict[wildcards.sample] and (not math.isnan(sample_dict[wildcards.sample]["Concentration"]))
            else -1
        )
    log:
        "logs/deconvolution/{sample}.log",
    shell:
        """
        Rscript {params.deconvolution} -i {input.samp_methylome} -o {output.deconv_res} -a {params.reference_atlas} -c {params.concentration} 2> {log}
        """


rule singleSampleVisual:
    input:
        deconv_res="results/deconvolutionResult/{sample}/{sample}_deconvolution.csv",
    output:
        singleSampPlot="results/deconvolutionResult/{sample}/{sample}_pie.pdf",
    params:
        #Rscript=config["Rscript"],
        singleSampleVisual=config["singleSampleVisualScript"],
    log:
        "logs/deconvolutionVisual/singleSampleVisual/{sample}.log",
    shell:
        """
        Rscript {params.singleSampleVisual} -i {input.deconv_res} -o {output.singleSampPlot} 2> {log}
        """


rule mergeDeconvRes:
    input:
        expand(
            "results/deconvolutionResult/{sample}/{sample}_deconvolution.csv",
            sample=samples,
        ),
    output:
        allSamplesDeconvolution="results/deconvolutionResult/allSamplesDeconvolution.csv",
    run:
        import pandas as pd
        import re
        from functools import reduce

        dfs = []

        for i in sorted(input):
            df = pd.read_csv(i, usecols=[0, 1], sep=",", header=0)
            dfs.append(df)

        result = reduce(lambda x, y: pd.merge(x, y, how="inner", on=["Tissue"]), dfs)
        result.to_csv(output.allSamplesDeconvolution, index=False, sep=",")


rule multipleSampleVisual:
    input:
        allSamplesDeconvolution="results/deconvolutionResult/allSamplesDeconvolution.csv",
    output:
        multipleSampPlot="results/deconvolutionResult/allSamplesDeconvBarplot.pdf",
    params:
        #Rscript=config["Rscript"],
        multipleSampleVisual=config["multipleSampleVisualScript"],
    log:
        "logs/deconvolutionVisual/multipleSampleVisual.log",
    shell:
        """
        Rscript {params.multipleSampleVisual} -i {input.allSamplesDeconvolution} -o {output.multipleSampPlot} 2> {log}
        """


# ======================== Cleanup & Post-processing ==========================

onsuccess:
    def cleanup_success():
        """Clean up the temporary folder after the snakemakeRun is successful."""
        import shutil
        import os

        for folder in folders_to_clean:
            if os.path.exists(folder):
                print(f"remove: {folder}")
                shutil.rmtree(folder, ignore_errors=True)

        non_nan_df = 0
        if "Concentration" in sample_dataframe.columns:
            non_nan_df = sample_dataframe["Concentration"].notna().sum()

        if non_nan_df >= 2:
            import glob

            HMS = []
            for file in glob.glob("results/deconvolutionResult/*/*_HMS.csv"):
                df = pd.read_csv(file)
                HMS.append(df)

            combined = pd.concat(HMS, ignore_index=True)
            combined.to_csv("results/deconvolutionResult/allSamplesHMS.csv", index=False)


    cleanup_success()
