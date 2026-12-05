# HCC/PVTT Multi-omics Analysis Code

This repository contains code for organizing processed sequencing data and generating figures for the study. The workflow is:

```text
Raw data processing
    ↓
02_Rdata_organization
    ↓
03_Figure
```

The proteomics and phosphoproteomics Excel files are used as inputs for `02_Rdata_organization`.

## Data Availability

- Raw transcriptome and whole-exome sequencing data: HRA016731.
- Raw proteomics and phosphoproteomics data: OMIX015023.
- Clinical information: `HCC_PVTT_clinical_combined.xlsx`.
- Proteomics quantification table: `LQ_human.xlsx`.
- Phosphoproteomics quantification table: `LPST_human.xlsx`.

## Directory Structure

```text
02_Rdata_organization/           Clinical, RNA, WES, proteomics, and multi-omics data processing
03_Figure/                       Main and supplementary figures
04_shared_library/               Shared R functions
05_config/                       Project path configuration
```

## Upstream Data Processing

### Transcriptome Data

Raw transcriptome sequencing data are deposited under accession HRA016731.

The processing workflow is:

```text
Raw FASTQ files
→ Quality assessment using FastQC
→ Adapter and low-quality sequence removal using Trimmomatic
→ Alignment using STAR
→ Expression quantification using RSEM
```

The original workflow used hg19 reference resources and GENCODE v19 annotations. After obtaining the RSEM quantification results for each sample, organize the data using:

```text
02_Rdata_organization/01_tidy_data_clinical_RNA.R
```

### Whole-exome Sequencing Data

Whole-exome sequencing data are deposited under accession HRA016731.

The processing workflow is:

```text
Raw FASTQ files
→ Quality assessment and adapter removal
→ Alignment to GRCh37/b37 using BWA-MEM
→ Duplicate read marking using Picard
→ Base quality score recalibration using GATK
→ Paired tumor–normal somatic variant calling using Mutect2
→ Variant filtering and annotation using Funcotator/ANNOVAR
```

Copy-number analysis was performed using Sequenza and GISTIC2.0.

After obtaining the variant annotations and copy-number results, organize the data using:

```text
02_Rdata_organization/01_tidy_data_WES_protein_phosp.R
```

### Other Inputs

Raw proteomics and phosphoproteomics data are deposited under accession OMIX015023. The following processed data files and corresponding clinical information are provided with the study:

- Clinical information: `HCC_PVTT_clinical_combined.xlsx`
- Proteomics quantification table: `LQ_human.xlsx`
- Phosphoproteomics quantification table: `LPST_human.xlsx`

## Important Input Layout

The two primary data-processing scripts currently use the relative paths shown below. Before running the scripts, organize the files accordingly or modify the paths in the scripts.

```text
data/
├── alignment/
│   ├── RNA/                     RSEM/STAR results
│   └── WES/b37_10_annovar/      ANNOVAR/MAF results
├── clinical/
│   ├── clinical_info.Rdata
│   └── clinical_clean_for_analysis_PTN.Rdata
├── references/
│   ├── GRCh37_GRCh38_id.Rdata
│   ├── gtf_v19_df_pcGENEs.Rdata
│   └── Additional gene sets and pathway files
└── processed/
    └── Downstream Rdata files

02data/ClinicalInfo/
└── HCC_PVTT_clinical_combined.xlsx

MS/
├── LQ_human.xlsx
└── LPST_human.xlsx
```

`LQ_human.xlsx` and `LPST_human.xlsx` may also be placed in the directories specified in the scripts. Their input locations are defined by `LQ_dir` and `LPST_dir`, respectively.

## Main Workflow

### 1. Alignment and Upstream Processing

`01_alignmant` generates the following results:

- RNA-seq: cleaned FASTQ files, STAR BAM files, and RSEM quantification results;
- WES: recalibrated BAM files, Mutect2 VCF files, and Funcotator/ANNOVAR results;
- Sequenza: seqz files, segmentation results, and cellularity/ploidy estimates;
- GISTIC2.0: significant regions of copy-number alteration.

### 2. Generate the Initial Rdata Objects

Run the following scripts first:

```bash
Rscript 02_Rdata_organization/01_tidy_data_clinical_RNA.R
Rscript 02_Rdata_organization/01_tidy_data_WES_protein_phosp.R
```

These scripts contain uncommented `save()` commands and are expected to generate:

```text
clinical_info.Rdata
clinical_clean_PTN.Rdata
clean_RNA_data.Rdata
clean_WES_data.Rdata
clean_LQ_data.Rdata
clean_LPST_data.Rdata
phosphoprotein.Rdata
```

### 3. Generate Downstream Rdata Files

Run the following scripts according to their dependencies:

```text
02_tumor_states.R
03_states_regulation.R
04_mutational_signature.R
05_Tissues_DEGs.R
06_immune_states.R
07_omics_integration.R
08_omics_TH.R
09_RNA_subtypes.R
10_subtypes_transition.R
11_experiment_data.R
12_radiotherapy.R
13_supplementary_data.R
14_omics_states_regulation.R
```

Note: Some `save()` commands in these scripts are still commented out, and several scripts directly load other intermediate Rdata files. Before running the workflow, verify the dependency order and uncomment the required saving commands.

### 4. Generate Figures

After all required intermediate Rdata files are available in `data/processed/`, run the figure scripts in `03_Figure/`. These scripts depend on the functions in `04_shared_library/`.

## Reproducibility Statement

This repository provides the custom analysis and figure-generation scripts used in the study. Third-party software was run using the versions and parameters specified in the Key Resources Table and Methods. Raw sequencing, proteomics, and phosphoproteomics data can be accessed through the accession numbers listed above. Clinical information and restricted-access data should be shared in accordance with applicable ethical and data-sharing requirements.

## License

The original code in this repository is licensed under the MIT License.
See the LICENSE file for details. Third-party code retains its original license.
