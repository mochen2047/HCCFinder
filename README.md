# *HCCFinder - Hepatocellular Carcinoma Finder*

A snakemake workflow for detecting hepatocellular carcinoma signals from low-depth cell-free DNA whole genome bisulfite sequencing data

## *Introduction*
CfDNA methylation has shown significant promise as a non‑invasive method for cancer diagnosis. However, the high cost of WGBS limits its widespread clinical adoption, particularly for early‑detection biomarker development. Moreover, existing analytical methods typically require strong bioinformatics expertise, which many clinical practitioners lack, and there remains a shortage of truly user‑friendly, “one‑click” cfDNA analysis tools. To address this gap, we developed a liver cancer risk‑scoring method (HMS score) based on **low‑depth cfDNA WGBS data (~0.2× sequencing depth)** and built a complete, automated analysis pipeline—HCCFinder—that runs directly from raw sequencing data(Fastq files) to final **HCC Methylation Score(HMS)**  output. This pipeline provides a simple and reliable analytical solution for clinical application.
|![HCC atlas development and HCCFinder workflow](./image/HCCFinder.png)|
|:---------------------------------------:|
##  *Dependency*
#### *Python package*
- [pandas](https://pandas.pydata.org/)
#### *R package*
- [nnls](https://cran.r-project.org/web/packages/nnls/), [dplyr](https://cran.r-project.org/web/packages/dplyr/), [argparse](https://cran.r-project.org/web/packages/argparse/), [data.table](https://cran.r-project.org/web/packages/data.table/), [ggplot2](https://cran.r-project.org/web/packages/ggplot2/), [tidyr](https://cran.r-project.org/web/packages/tidyr/), [R.utils](https://cran.r-project.org/web/packages/R.utils/)
#### *Other tools*
- [biscuit](https://github.com/zwdzwd/biscuit), [samblaster](https://github.com/GregoryFaust/samblaster), [samtools](https://github.com/samtools/samtools), [bedtools](https://bedtools.readthedocs.io/en/latest/), [snakemake](https://github.com/snakemake/snakemake)

## *Installation*
```
git clone https://github.com/mochen2047/HCCFinder.git
cd HCCFinder
conda env create -f environment.yml
conda activate HCCFinder
```

