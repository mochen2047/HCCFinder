
# *HCCFinder - Hepatocellular Carcinoma Finder*

A snakemake workflow for detecting hepatocellular carcinoma signals from low-depth cell-free DNA whole genome bisulfite sequencing data

## 🔍 Introduction
CfDNA methylation has shown significant promise as a non‑invasive method for cancer diagnosis. However, the high cost of WGBS limits its widespread clinical adoption, particularly for early‑detection biomarker development. Moreover, existing analytical methods typically require strong bioinformatics expertise, which many clinical practitioners lack, and there remains a shortage of truly user‑friendly, “one‑click” cfDNA analysis tools. To address this gap, we developed a liver cancer risk‑scoring method (HMS score) based on **low‑depth cfDNA WGBS data (~0.2× sequencing depth)** and built a complete, automated analysis pipeline—HCCFinder—that runs directly from raw sequencing data(Fastq files) to final **HCC Methylation Score(HMS)**  output. This pipeline provides a simple and reliable analytical solution for clinical application.
|![HCC atlas development and HCCFinder workflow](./image/HCCFinder.png)|
|:---------------------------------------:|
----------
##  🔧 Dependency
### *Python package*
- [pandas](https://pandas.pydata.org/)
### *R package*
- [nnls](https://cran.r-project.org/web/packages/nnls/), [dplyr](https://cran.r-project.org/web/packages/dplyr/), [argparse](https://cran.r-project.org/web/packages/argparse/), [data.table](https://cran.r-project.org/web/packages/data.table/), [ggplot2](https://cran.r-project.org/web/packages/ggplot2/), [tidyr](https://cran.r-project.org/web/packages/tidyr/), [R.utils](https://cran.r-project.org/web/packages/R.utils/)
### *Other tools*
- [biscuit](https://github.com/zwdzwd/biscuit), [samblaster](https://github.com/GregoryFaust/samblaster), [samtools](https://github.com/samtools/samtools), [bedtools](https://bedtools.readthedocs.io/en/latest/), [snakemake](https://github.com/snakemake/snakemake)


----------

## 📦 Installation

Clone the repository and create the Conda environment:
```
git clone https://github.com/mochen2047/HCCFinder.git
cd HCCFinder
conda env create -f environment.yml
conda activate HCCFinder
```

> 💡 Ensure you have `conda` installed for faster dependency resolution.
----------

## 🧱 Prepare Reference Genome

You can use either a local reference genome or download one from the UCSC database. Please ensure that the chromosome names in your reference genome **start with "chr"**, for example "chr1, chr2".
```
# Option 1: Use Local Genomelocal
mkdir configFlies/reference_genome/
mv /path/to/your/hg38.fa configFlies/reference_genome/hg38.genome.fa

# Option 2: Download from UCSC
mkdir configFlies/reference_genome/
curl -C - -O http://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
gunzip hg38.fa.gz && mv hg38.fa configFlies/reference_genome/hg38.genome.fa

# index
samtools faidx configFlies/reference_genome/hg38.genome.fa
biscuit index configFlies/reference_genome/hg38.genome.fa
```
----------

## 🧪 Run Example

```
# Dry-run (test) the workflow without executing
snakemake -np --snakefile HCCFinder.snakefile
# Execute the workflow
snakemake --cores 20 --snakefile HCCFinder.snakefile
```

----------

## 📋 Usage

### *Prepare sample list*
Open sample_list.txt and populate it following the example sample format. The first column is the **sample name**, which you must replace with the actual sample name. The second and third columns are the **sample fastq paths**; it is recommended to use absolute paths, and you need to replace them with the real sample paths. The fourth column is the sample **cfDNA concentration**. If a sample has no cfDNA concentration data, fill in **NA**. Note that each column should be separated by a tab character. Note that samples without cfDNA concentration data will **not have an HMS output**.
|sample_name|path_to_R1|path_to_R2|Concentration|
|---------|---------|----------|------|
|sample1|/path/to/sample1_R1.fastq.gz|/path/to/sample1_R2.fastq.gz|1.29|
|sample2|/path/to/sample2_R1.fastq.gz|/path/to/sample2_R2.fastq.gz|88.7|
|sample3|/path/to/sample3_R1.fastq.gz|/path/to/sample3_R2.fastq.gz|NA|
|··············|··················································|··················································|······|
|sampleN|/path/to/sampleN_R1.fastq.gz|/path/to/sampleN_R2.fastq.gz|3.62|

### *Run real sample*
After preparing the sample list with real samples, you can run the real samples following the same procedure as the example samples.
```
# Dry-run (test) the workflow without executing
snakemake -np --snakefile HCCFinder.snakefile
# Execute the workflow
snakemake --cores 20 --snakefile HCCFinder.snakefile
```

----------

## ⚙️ Parameter Configuration

The HCCFinder pipeline uses a configuration file (config.yaml) to set various parameters for the workflow execution. This file is divided into four main sections:
1. Script Paths: Specifies the paths to the R scripts used in different stages of the pipeline, such as methylome creation, deconvolution, and visualization.
2. Config File Paths: Defines the paths to essential input files, including the sample list, reference genome, reference atlas, and other configuration files.
3. Intermediate Files Control: Allows you to control whether intermediate files and BAM files are retained after pipeline execution, which can help manage disk space.
4. Tool Parameters: Provides adjustable parameters for key tools used in the pipeline (samblaster, samtools, and biscuit), allowing fine-tuning of the alignment and methylation calling steps.

You can modify the config.yamlfile to adapt the pipeline to your specific data and requirements. Below is the structure of the configuration file:
```
#========================= Script path =========================
methylomeCreateScript:  scripts/methylomeCreate.R
deconvolutionScript:  scripts/deconvolution.R
singleSampleVisualScript:  scripts/singleSampleVisual.R
multipleSampleVisualScript:  scripts/multipleSampleVisual.R
#====================== Config file path =======================
#====== Sample list path ======
sample_list:  sample_list.txt
#=== Reference genome path ====
reference_genome:  configFlies/reference_genome/hg38.genome.fa
#==== Reference atlas path ====
reference_atlas:  configFlies/HCC_atlas.csv
#== Other config files path ===
cgs_info_450k_array:  configFlies/illumina-methyl-450k-manifest.cgs.0based.hg38.bed
genome_size:  configFlies/hg38_genome_size
#================ Intermediate files control ===================
# Save all the intermediate files
save_all_temp_file:  false
# Save all the bam files
save_bam_file:  true
#====================== Tool Parameters ========================
#===== samblaster params ======
samblaster:
  mark_duplicates: true           # -M
  exclude_dups: true              # --excludeDups
  add_mate_tags: true             # --addMateTags
  ignore_unmated: true            # --ignoreUnmated
  max_split_count: 2              # --maxSplitCount
  max_unmapped_bases: 50          # --maxUnmappedBases
  min_indel_size: 50              # --minIndelSize
  min_non_overlap: 20             # --minNonOverlap
  min_clip_size: 20               # --minClipSize  
#====== samtools params =======
samtools:
  mapQ: 20                        # -q
#=== biscuit pileup params ====
biscuit:
  extract_type: cg                # vcf2bed -t
  minimum_coverage: 1             # vcf2bed -k
```
----------

## 📁 Output Structure

The following is the output directory for the main results. When the number of samples is greater than or equal to 2, the files `allSamplesDeconvolution.csv` and `allSamplesDeconvBarplot.pdf` will be generated additionally. For samples with provided cfDNA concentration data, a corresponding `sample_HMS.csv` file will be generated. If two or more samples have cfDNA concentration data available, an additional file `allSamplesHMS.csv` will be generated.
```
deconvolutionResult/
├── sample1/
│   ├── sample1_pie.pdf               # Proportion pie chart
│   ├── sample1_HMS.csv               # HMS scores per sample
│   └── sample1_deconvolution.csv     # Deconvolution results (cell type proportions)
├── sample2/
│   ├── sample2_pie.pdf
│   ├── sample2_HMS.csv
│   └── sample2_deconvolution.csv
├── ...
├── sampleN/
│   ├── sampleN_pie.pdf
│   ├── sampleN_HMS.csv
│   └── sampleN_deconvolution.csv
│
├── allSamplesHMS.csv                 # Aggregated HMS scores across all samples
├── allSamplesDeconvolution.csv       # Combined deconvolution results (all samples)
└── allSamplesDeconvBarplot.pdf       # Bar plot of cell type proportions across all samples
```

----------

## 🧾 Real Data Example

This section presents the analytical results of the HCCFinder pipeline based on 18 real clinical samples. The samples are sourced from the National Genomics Data Center (NGDC) database `https://ngdc.cncb.ac.cn/gsa/browse/CRA001537`, covering the full disease spectrum from healthy individuals to various stages of liver disease, including acute/chronic hepatitis, cirrhosis, early- and advanced-stage HCC, and post-surgery patients.

|Accession|Clinical diagnosis|BCLC stage|Concentration|Depth|
|:-----------:|:-----------:|:-----------:|:-----------:|:-----------:|
|CRR053084|healthy|NA|1.29|0.77|
|CRR053085|healthy|NA|1.45|0.53|
|CRR053086|healthy|NA|0.51|0.50|
|CRR053087|acute hepatitis|NA|1.9|0.78|
|CRR053088|chronic hepatitis|NA|1.38|0.91|
|CRR053089|chronic hepatitis|NA|3.24|0.75|
|CRR053118|cirrhosis|NA|3.86|0.72|
|CRR053119|cirrhosis|NA|2.38|0.78|
|CRR053120|cirrhosis|NA|3.14|0.54|
|CRR053121|early stage HCC|A|16.7|1.02|
|CRR053122|early stage HCC|A|6.2|0.76|
|CRR053123|early stage HCC|A|5.62|0.41|
|CRR053125|advanced HCC|C|5.2|0.81|
|CRR053126|advanced HCC|D|33|0.68|
|CRR053127|advanced HCC|C|88.7|0.34|
|CRR053131|after surgery|B|14.3|0.43|
|CRR053134|after surgery|A|1.98|0.40|
|CRR053137|after surgery|A|1.87|0.60|
----------


### 📊 *Single sample result*
----------
#### *CRR053084_pie.pdf*
This image illustrates the proportional contribution of each tissue or cell type to the cfDNA.
|![CRR053084_pie.pdf](./image/CRR053084_pie.png)|
|:---------------------------------------:|

#### *CRR053084_deconvolution.csv*
The table records the proportional contribution of each tissue or cell type to cfDNA.
| Tissue                          | CRR053084 |
|:----------------------------------|---------:|
| Monocytes_EPIC                   |  0.205   |
| B-cells_EPIC                     |  0.000   |
| CD4T-cells_EPIC                  |  0.000   |
| NK-cells_EPIC                    |  0.048   |
| CD8T-cells_EPIC                  |  0.000   |
| Neutrophils_EPIC                 |  0.293   |
| Erythrocyte_progenitors          |  0.381   |
| Adipocytes                       |  0.038   |
| Cortical_neurons                 |  0.000   |
| Lung_cells                       |  0.000   |
| Pancreatic_beta_cells            |  0.000   |
| Pancreatic_acinar_cells          |  0.000   |
| Pancreatic_duct_cells            |  0.000   |
| Vascular_endothelial_cells       |  0.000   |
| Colon_epithelial_cells           |  0.000   |
| Left_atrium                      |  0.035   |
| Bladder                          |  0.000   |
| Breast                           |  0.000   |
| Head_and_neck_larynx             |  0.000   |
| Kidney                           |  0.000   |
| Prostate                         |  0.000   |
| Thyroid                          |  0.000   |
| Upper_GI                         |  0.000   |
| Uterus_cervix                    |  0.000   |
| HCC                              |  0.000   |


#### *CRR053084_HMS.csv*
The table records the HMS value for each individual sample.
|sample|HMS|
|:----:|:----:|
|CRR053084|0|

----------

### 📊 *All sample result*
----------
#### *allSamplesDeconvBarplot.pdf*
|![allSamplesDeconvBarplot.pdf](./image/allSamplesDeconvBarplot.png)|
|:---------------------------------------:|

#### *allSamplesDeconvolution.csv*
| Tissue                     | CRR053084 | CRR053085 | CRR053086 | CRR053087 | CRR053088 | CRR053089 | CRR053118 | CRR053119 | CRR053120 | CRR053121 | CRR053122 | CRR053123 | CRR053125 | CRR053126 | CRR053127 | CRR053131 | CRR053134 | CRR053137 |
|:----------------------------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|
| Monocytes_EPIC             | 0.205   | 0.174   | 0.085   | 0.152   | 0.15    | 0.06    | 0.238   | 0.172   | 0.231   | 0.267   | 0.198   | 0.298   | 0.219   | 0.05    | 0.096   | 0.194   | 0.144   | 0.146   |
| B-cells_EPIC               | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.014   | 0.0     |
| CD4T-cells_EPIC            | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| NK-cells_EPIC              | 0.048   | 0.053   | 0.0     | 0.022   | 0.025   | 0.008   | 0.0     | 0.038   | 0.038   | 0.009   | 0.021   | 0.051   | 0.0     | 0.0     | 0.0     | 0.024   | 0.007   | 0.0     |
| CD8T-cells_EPIC            | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Neutrophils_EPIC           | 0.293   | 0.319   | 0.426   | 0.283   | 0.352   | 0.583   | 0.433   | 0.274   | 0.421   | 0.395   | 0.43    | 0.205   | 0.073   | 0.19    | 0.164   | 0.184   | 0.591   | 0.343   |
| Erythrocyte_progenitors    | 0.381   | 0.311   | 0.402   | 0.449   | 0.418   | 0.301   | 0.229   | 0.464   | 0.237   | 0.221   | 0.181   | 0.251   | 0.122   | 0.192   | 0.191   | 0.255   | 0.194   | 0.446   |
| Adipocytes                 | 0.038   | 0.05    | 0.049   | 0.053   | 0.012   | 0.013   | 0.065   | 0.052   | 0.063   | 0.055   | 0.042   | 0.016   | 0.0     | 0.026   | 0.0     | 0.021   | 0.0     | 0.065   |
| Cortical_neurons           | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Lung_cells                 | 0.0     | 0.02    | 0.0     | 0.0     | 0.0     | 0.014   | 0.0     | 0.0     | 0.0     | 0.006   | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Pancreatic_beta_cells      | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Pancreatic_acinar_cells    | 0.0     | 0.029   | 0.0     | 0.0     | 0.0     | 0.0     | 0.012   | 0.0     | 0.0     | 0.007   | 0.0     | 0.0     | 0.014   | 0.016   | 0.0     | 0.0     | 0.0     | 0.0     |
| Pancreatic_duct_cells      | 0.0     | 0.005   | 0.001   | 0.0     | 0.0     | 0.001   | 0.0     | 0.0     | 0.0     | 0.001   | 0.0     | 0.0     | 0.0     | 0.04    | 0.0     | 0.0     | 0.02    | 0.0     |
| Vascular_endothelial_cells | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.056   | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Colon_epithelial_cells     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.025   | 0.0     | 0.0     |
| Left_atrium                | 0.035   | 0.041   | 0.037   | 0.023   | 0.042   | 0.007   | 0.023   | 0.0     | 0.01    | 0.021   | 0.0     | 0.037   | 0.0     | 0.0     | 0.0     | 0.0     | 0.03    | 0.0     |
| Bladder                    | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Breast                     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Head_and_neck_larynx       | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Kidney                     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Prostate                   | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Thyroid                    | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Upper_GI                   | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| Uterus_cervix              | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     | 0.0     |
| HCC                        | 0.0     | 0.0     | 0.0     | 0.018   | 0.0     | 0.013   | 0.0     | 0.0     | 0.0     | 0.019   | 0.071   | 0.141   | 0.573   | 0.486   | 0.549   | 0.297   | 0.0     | 0.0     |



#### *allSamplesHMS.csv*
HMS not only has the potential to distinguish early-stage HCC from non-HCC samples, serving as a promising liquid biopsy biomarker for HCC, but also can dynamically monitor the prognosis of postoperative samples.
| sample     | HMS      |
|------------|----------|
| CRR053084  | 0.0      |
| CRR053085  | 0.0      |
| CRR053086  | 0.0      |
| CRR053087  | 0.0342   |
| CRR053088  | 0.0      |
| CRR053089  | 0.04212  |
| CRR053118  | 0.0      |
| CRR053119  | 0.0      |
| CRR053120  | 0.0      |
| CRR053121  | 0.3173   |
| CRR053122  | 0.4402   |
| CRR053123  | 0.79242  |
| CRR053125  | 2.9796   |
| CRR053126  | 16.038   |
| CRR053127  | 48.6963  |
| CRR053131  | 4.2471   |
| CRR053134  | 0.0      |
| CRR053137  | 0.0      |

----------

## 📌 Conclusion

HCCFinder enables robust, cost-effective, and accessible detection of HCC signals from low-depth WGBS data. The **HMS** serves as a promising liquid biopsy biomarker for:

-   🩺 Early HCC detection
-   📈 Disease progression tracking
-   🔁 Post-operative recurrence monitoring

With minimal setup and full automation, HCCFinder lowers the barrier for clinical researchers to adopt epigenetic-based cancer screening.

----------

## 📚 Citation

If you use HCCFinder in your work, please cite:

> _HCCFinder: A snakemake pipeline for non-invasive hepatocellular carcinoma detection using low-depth whole genome bisulfite sequencing_. (in prep).

> 🏷️ Keywords: HCC, Cell-free DNA, Methylation, WGBS, Liquid biopsy, Deconvolution, Cancer detection, Early diagnosis
----------
