## What is the SpliceDecoder?
<img width="2436" height="1359" alt="image" src="https://github.com/user-attachments/assets/6d2ba86c-181c-41da-aa0f-a6205cf87509" />

- Provides functional annotation of differential splicing events (DSEs) by evaluating their potential consequences at the transcript and protein levels.
- Identifies potential functional alterations, including nonsense-mediated decay (NMD), protein domain gain/loss, coding sequence (CDS) alterations, and untranslated region (UTR) alterations.
- Calculates an effect score based on multiple biological features to prioritize DSEs according to their potential functional impact.
- Supports human (hg38) and mouse (mm10) reference genomes.
  
## Workflow overview
<img width="1407" height="509" alt="image" src="https://github.com/user-attachments/assets/ef6b3535-982c-483c-b30f-d2f486092c4d" />

| Step | Process | Main output |
|---|---|---|
| 1. Input Processing | Converts event-based splicing results into standardized splicing cases. | Standardized DSEs |
| 2. Map Splicing Events |. Identifies reference transcripts (Ref-TXs) with matching exon structures and assigns candidate ORFs. | Ref-TXs and ORFs |
| 3. Simulate Splicing Events | Generates alternative transcript models (Sim-TXs) representing the corresponding splicing changes. | Sim-TXs |
| 4. Functional Annotation | Evaluates changes in coding sequences, protein domains, and NMD-related features between Ref-TXs and Sim-TXs. | Functional annotations |
| 5. Calculate Effect Score | Integrates multiple biological features to prioritize DSEs according to their potential functional impact. | Effect scores |

<br>

# Installation
## Start with Apptainer
SpliceDecoder SIF can be downloaded from [https://github.com/hyeon9/SpliceDecoder/Release/](https://github.com/hyeon9/SpliceDecoder/releases/download/untagged-101c0334b335241abac9/splicedecoder_env.sif)

      wget https://github.com/hyeon9/SpliceDecoder/releases/download/untagged-101c0334b335241abac9/splicedecoder_env.sif
  
## Start with conda
SpliceDecoder can be downloaded from https://github.com/hyeon9/SpliceDecoder/

      git clone https://github.com/hyeon9/SpliceDecoder.git
  
Install SpliceDecoder by using the install script
  
      cd ./SpliceDecoder && bash install.sh

<br>

# Running SpliceDecoder

## TEST Run with toy data
You should make a toy configuration file through an interactive way [You can find more details here](#Configuration-File-Guide)

**For Apptainer users:**

    cd code/
    apptainer exec ../splicedecoder_env.sif bash Make_config.sh toy

**For Conda users:**

    cd code/
    bash Make_config.sh toy

Once the `Your_toy.config` is created successfully, you can perform the test run

**For Apptainer users:**

      apptainer exec splicedecoder_env.sif bash Run_SD.sh all ${Your_toy.config}

**For Conda users:**

      bash Run_SD.sh all ${Your_toy.config}

Once the test run is completed successfully, [you will see the following output files](#outputs) (except for the Effect_score.tsv)

<br>

## Running with your own data

**For Apptainer users:**

    cd code/
    apptainer exec ../splicedecoder_env.sif bash Make_config.sh
    cd ..
    apptainer exec splicedecoder_env.sif bash Run_SD.sh all ${Your.config}

**For Conda users:**

    cd code/
    bash Make_config.sh
    cd ..
    bash Run_SD.sh all ${Your.config}

You can get some helps using `bash Run_SD.sh -h`

    Usage:
        bash Run_SD.sh <job> <Your_config>
    Example:
        bash Run_SD.sh all config.txt

| Job | Description |
|---|---|
| Make_input | Prepares standardized input files from differential splicing results. |
| DS_mapping | Maps differential splicing events to reference transcripts. |
| ORF_mapping | Identifies candidate ORFs for mapped transcripts. |
| Simulation | Generates alternative transcript models. |
| Scoring | Calculates effect scores for differential splicing events. |
| all | Executes all pipeline steps sequentially. |
  
If you want to annotate your GTF file instead of rMATS or SUPPA2 outputs [you can find more details here](./code/transcript-toolkit/README.md)

<br>

# Configuration File Guide

SpliceDecoder requires a configuration file specifying input data, reference annotations, analysis parameters, and software dependencies.

You can generate a configuration file interactively using `Make_config.sh` or manually modify an existing configuration file (e.g., `example.config`).

## Configuration Parameters

### Basic Settings and Input Data

| Variable | Description | Input / Allowed values |
|---|---|---|
| `Main` | Absolute path to the SpliceDecoder installation directory. | Directory path |
| `code` | Path to the SpliceDecoder code directory. | Automatically assigned |
| `input` | Working directory where intermediate and output files will be stored. | Directory path |
| `Tool_name` | Splicing analysis tool used to generate differential splicing events. | `rmats` or `suppa2` |
| `Splicing_event` | Directory containing the output files generated by the selected splicing tool. | Directory path |
| `target_gene` | Target genes for functional analysis. Use `all` to analyze all genes or provide a gene list file. | `all` or file path |

### Reference Annotations and Sequencing Information

| Variable | Description | Input / Allowed values |
|---|---|---|
| `Your_GTF` | GTF annotation file used for transcript and genomic coordinate information. | GTF file path |
| `species` | Species of the input data. | `human` or `mouse` |
| `seq_type` | Sequencing type used to generate the GTF annotation. | `SR` or `LR` |

### Differential Splicing Analysis

| Variable | Description | Input / Allowed values |
|---|---|---|
| `get_score` | Whether to calculate the effect score for each DSE. | `yes` or `no` |
| `FDR` | Maximum adjusted P-value for filtering differential splicing events. | Float between 0 and 1 (default: `0.05`) |
| `PSI` | Minimum absolute ΔPSI threshold for filtering differential splicing events. | Float between 0 and 1 (default: `0.1`) |
| `nmd_met` | NMD classification criterion. | `default` or `sensitive` |

### Expression Data and TPM Calculation

| Variable | Description | Input / Allowed values |
|---|---|---|
| `Your_TPM` | TPM expression matrix. Set to `N` to calculate TPM using StringTie. | File path or `N` |
| `bam_list` | Text file containing the full paths to BAM files, one per line. | File path or `N` |
| `tpm` | Specifies the source of TPM information. | `N`, `Y`, or `Y_own` |

### Software Dependencies

| Variable | Description | Input / Allowed values |
|---|---|---|
| `conda` | Path to the Conda environment containing third-party software dependencies. | Directory path |
| `cpatdb` | Path to the directory containing CPAT reference data. | Automatically assigned |
| `cpat` | Path to the CPAT executable. | Automatically assigned |
| `bedtools` | Path to the bedtools executable. | Automatically assigned |

### Computational Resources

| Variable | Description | Input / Allowed values |
|---|---|---|
| `njobs` | Number of CPUs used for parallel processing. | Integer (default: `5`) |

---

## Detailed Configuration Guide

### 2.1. Effect Score Calculation (`get_score`)

The effect score is calculated using transcript expression information.

- `get_score = yes`: Calculate effect scores using TPM information.
- `get_score = no`: Skip effect score calculation.

When `get_score = yes`, specify the TPM source using `Your_TPM`.

| `Your_TPM` | Description | Automatically assigned `tpm` |
|---|---|---|
| `N` | Calculate TPM using StringTie. | `Y` |
| File path | Use a precomputed TPM expression matrix. | `Y_own` |

If TPM is calculated using StringTie, provide a BAM list through `bam_list` when available.

If effect score calculation is disabled (`get_score = no`), TPM calculation is not performed and `tpm` is set to `N`.

### NMD Classification (`nmd_met`)

SpliceDecoder provides two criteria for NMD classification.

| Setting | Description |
|---|---|
| `default` | Applies the conventional 50–55 nt NMD rule. |
| `sensitive` | Applies additional criteria to identify potential NMD-escaping transcripts, including start-proximal and long-exon PTCs. |

### Differential Splicing Event Filtering (`FDR` and `PSI`)

These parameters control the filtering of differential splicing events.

| Parameter | Description | Default |
|---|---|---|
| `FDR` | Maximum adjusted P-value. | `0.05` |
| `PSI` | Minimum absolute ΔPSI. | `0.1` |

**Note:** These thresholds are used for rMATS-based input filtering. For SUPPA2 input, the corresponding differential splicing statistics are retrieved from SUPPA2 output files.

### Species and GTF Annotation (`species` and `seq_type`)

| Parameter | Allowed values | Description |
|---|---|---|
| `species` | `human`, `mouse` | Species of the input data. |
| `seq_type` | `SR`, `LR` | Short-read or long-read sequencing, respectively. |

<br>

# Outputs
```
├── table/
│   ├── *_w_Pfam.txt: Assigned domain information of simulated transcripts (Sim-TXs)
│   └── *_wo_Pfam.txt: Assigned domain information of reference transcripts (Ref-TXs)
├── result/
│   ├── *Main_table.tsv: Integrated functional annotation of DSEs.
│   ├── *Domain_alt.tsv: Details in protein domain alterations between Ref-TXs and Sim-TXs.
│   ├── *NMD.tsv: Transcript-level NMD-related annotations.
│   └── Effect_score.tsv: Integrated effect scores and associated features.
├── figure/
│   ├── mapping_rate.pdf: Mapping rates for each splicing type
│   ├── mat_tx_numbers.pdf: Distribution of Ref-TX for each splicing type
│   ├── splicing_categories_stacked_plot.pdf: description
│   ├── merged_stacked_plot.pdf: description
│   ├── Summary.html: HTML file to make summary pages (pdf_1_page_1.png, pdf_2_page_2.png, pdf_3_page_3.png, and pdf_4_page_4.png)
│   └── consequence: Output directory of visualization script
├── AF2/: Contains AlphaFold2 input (amino acid FASTA will be saved)
├── temp/: Contains all intermediate files
├── post_input/: Contains files used in downstream analyiss e.g., visualization and 3D structure generation
├── mapping.stats: Mappeing rates for each splicing type
└── SD.log: The log file
```
* Example of summary HTML
![image](https://github.com/user-attachments/assets/fdfff5a3-b923-45d7-b5aa-4dfcd932c767)
  
<br>

## Details of Outputs

### 1. Effect_score.tsv

*Example of the `Effect_score.tsv`*

<img width="1040" height="62" alt="Effect_score.tsv example" src="https://github.com/user-attachments/assets/22dcc503-fb7e-4f89-8bfa-0d543e949c63" />

#### Key Metrics

| Metric | Description |
| --- | --- |
| `LongID` | Unique identifier of the differential splicing (DS) event. |
| `Gene symbol` | Gene symbol associated with the DS event. |
| `Reference_transcript` | Matched reference transcript (Ref-TX). |
| `Simulated_event` | Alternative splicing event type represented in the Sim-TX (e.g., ES: exon skipping; EI: exon inclusion; SI: skipped intron; RI: retained intron; Can A3/5SS: canonical 3'/5' splice site; Alt A3/5SS: alternative 3'/5' splice site). |
| `Frame_check` | Reading-frame status of the Sim-TX relative to the Ref-TX: `In-frame`, `Frameshift`, `No_Overlapping_CDS`, or `Loss`. |
| `Effect_Score` | Score used to prioritize DS events based on their predicted functional consequences [0, 2]. |
| `Domain_change_rate` | Average rate of protein domain changes in the Sim-TX relative to the Ref-TX [0, 1]. |
| `Probability_of_NMD` | Encoded NMD-related consequence: NMD-associated event (-1), PTC removal (1), or no NMD-related event (0). |
| `Functional_class` | Functional consequence category: `GoD` (Gain of Domain), `LoD` (Loss of Domain), `NMD`, `CDS_alts`, or `UTR_alts`. |

#### Supplementary Metrics

| Metric | Description |
| --- | --- |
| `Delta_PSI` | Difference in PSI between the two comparison groups (Group 2 − Group 1) [-1, 1]. |
| `Transcript_usage` | Proportion of gene expression attributed to the reference transcript [0, 1]. |
| `ORF` | Open reading frame used for the analysis. This file includes only pORF1, which has the highest coding potential. |
| `AUG (Ref-Sim)` | Start codon positions in the Ref-TX and Sim-TX, respectively. |
| `Stop_codon (Ref-Sim)` | Stop codon positions in the Ref-TX and Sim-TX, respectively. |
| `CDS_difference (nt)` | Difference in coding sequence length (Ref-TX − Sim-TX), in nucleotides. |
| `5'UTR_difference (nt)` | Difference in 5' UTR length (Ref-TX − Sim-TX), in nucleotides. |
| `3'UTR_difference (nt)` | Difference in 3' UTR length (Ref-TX − Sim-TX), in nucleotides. |
| `Domain_integrity` | Relative domain length calculated as (Sim-TX domain length / Ref-TX domain length) × 100 [0, ∞). |
| `Length_of_simulated_tx_domain` | Total domain length in the Sim-TX. |
| `Length_of_reference_tx_domain` | Total domain length in the Ref-TX. |
| `rMATS_FDR(-log10)` | Negative log10-transformed FDR value obtained from rMATS. |

---

### 2. Domain_alt.tsv

*Example of the `Domain_alt.tsv`*

![Domain_alt.tsv example](https://github.com/user-attachments/assets/266bcdec-d4aa-4e5b-a0bb-3bf0db247a14)

#### Key Metrics

| Metric | Description |
| --- | --- |
| `Pair_info` | Contains the LongID, Ref-TX ID, and simulated event type, in that order. |
| `pORF` | Priority of the open reading frame used in the simulation. |
| `altered_domain` | Name of the protein domain affected by the alternative splicing event. |
| `Domain_change_ratio` | Ratio representing the extent of functional domain alteration caused by alternative splicing. |
| `Change direction` | Indicates the direction of domain alteration in the Sim-TX: gain (1) or loss (-1). |

---

### 3. NMD.tsv

*Example of the `NMD.tsv`*

<img width="1061" height="177" alt="image" src="https://github.com/user-attachments/assets/c14ca640-4ba6-4feb-a5cd-bef2be03bde2" />

#### Key Metrics

| Metric | Description |
| --- | --- |
| `LongID` | Contains the LongID, Ref-TX ID, and simulated event type, in that order. |
| `AUG` | Relative position of the start codon (AUG) in the corresponding transcript (Ref-TX or Sim-TX). |
| `pORF` | Priority of the open reading frame used in the simulation. |
| `distance(last_exon_junction-stop)` | Distance between the last exon–exon junction and the stop codon, calculated as the last exon junction position minus the stop codon position. |
| `total_domain_length` | Total length of annotated protein domains in the corresponding transcript (Ref-TX or Sim-TX). |
| `key(Ref/Sim)` | Indicates the transcript type: reference (Ref) or simulated (Sim). |
| `NMD_possibility` | NMD classification based on the selected prediction mode. In default mode, values are `HIGH (55nt)` or `No`. In advanced mode, values include `HIGH (55nt)`, `INTERMEDIATE (Long-exon)`, `INTERMEDIATE (Start-proximal)`, `LOW (less than 55nt)`, or `No`. Only events classified as `HIGH` are considered NMD-associated. |
| `contain_PTC` | Indicates whether the corresponding transcript contains a premature termination codon (PTC): `Y` (yes) or `N` (no). |

<br>

# Visualize your alternative splicing simulation
* Based on your Main_table file, you can pick ceratin DS event to visualize it using this code

      conda activate spliceDecoder
      python code/02-3_v3_Draw_consequence.py \
             --input ${input} \
             --splicing_event RI \
             --gene MYLK2 \
             --sim_splicing_event RI \
             --transcript ENSMUST00000028970.7
      python code/02-3_v3_Draw_consequence.py -h  # You can get more details
![RI;ENSMUSG00000027470 9;chr2;+;152919325;152919453;152919454;152920285;152920286;152920438_ENSMUST00000028970 7_splicing_map](https://github.com/user-attachments/assets/9a9e69b1-5ae7-4efb-9228-47c829a0ff40)


* If you want to `remove some information` in figure space, using `ri` option (all categories should be separated by space)
      
      python code/02-3_v3_Draw_consequence.py \
             --input ${input} \
             --splicing_event A3SS \
             --gene MYLK2 \
             --sim_splicing_event Can_A3SS \
             --transcript ENSMUST00000195957.4 \
             -ri proteome chain
![image](https://github.com/user-attachments/assets/3306e051-8fa7-47c3-ab25-13c6df061da1)

* All figures will be saved at `${input}/figure/consequence/`

<br>

# Create a 3D Protein structure based on simulated 
* You can use `Make_aa_fa.py` to extract amino acid sequences from your interesting targets
* This function requires the `Effect_score.tsv`, Toy data is not eligible for this function
* You can find the `${input}` and `${Main}` in your `.config` file

      conda activate spliceDecoder
      python code/Make_aa_fa.py \
             -i ${input} \
             -r human \
             -t ENST00000438015.6 \
             -e ES \
             -d ${Main}
      python code/Make_aa_fa.py -h # You can get more details

* You can copy and paste the amino acid sequences to the Alphafold server (https://alphafoldserver.com) as input

## Please cite this article if you use SpliceDecoder in your research
* https://doi.org/10.1101/2025.10.01.679902
