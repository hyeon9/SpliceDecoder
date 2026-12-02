#!/usr/bin/env python3
import questionary
import os
import sys

def validate_directory(path, name):
    if not os.path.isdir(path):
        print(f"ERROR: {name} directory does not exist: {path}")
        sys.exit(1)

def validate_file(path, name):
    if not os.path.isfile(path):
        print(f"ERROR: {name} file does not exist: {path}")
        sys.exit(1)

def validate_choice(value, allowed, name):
    if value.lower() not in allowed:
        print(f"ERROR: Invalid {name}: {value}")
        print(f"Allowed values: {', '.join(allowed)}")
        sys.exit(1)

def validate_not_empty(value, name):
    if not value or not value.strip():
        print(f"ERROR: {name} cannot be empty.")
        sys.exit(1)

config = {}

output_prefix = questionary.text("Specify your config file name (e.g. HGjob)").ask()
validate_not_empty(output_prefix, "Config file name")
if not output_prefix.replace("_", "").replace("-", "").isalnum():
    print("ERROR: Config file name can only contain letters, numbers, '_' and '-'.")
    sys.exit(1)

## SpliceDecoder directory
main_path = questionary.text("Enter the path of SpliceDecoder (e.g. /User/usr/Tool/Splice-decoder-main/)").ask()
validate_not_empty(main_path, "SpliceDecoder path")
validate_directory(main_path, "SpliceDecoder")
config['Main'] = os.path.join(os.path.abspath(main_path), "")
config['code'] = os.path.join(config['Main'], "code/")
config['cpatdb'] = os.path.join(config['Main'], "dat/")
validate_directory(config['code'], "SpliceDecoder code")
validate_directory(config['cpatdb'], "SpliceDecoder dat")

## Prevent overwritten
config_path = os.path.join(config['Main'], f"{output_prefix}.config")
if os.path.exists(config_path):
    print(f"ERROR: Config file already exists: {config_path}")
    sys.exit(1)


## Working directory
working_path = questionary.text("Enter your working directory (e.g. /User/usr/Tool/Splice-decoder-main/project1)").ask()
validate_not_empty(working_path, "Working directory")
config['input'] = os.path.join(os.path.abspath(working_path), "")

## rMATS output directory
rmats_path = questionary.text("Enter your rMATS output path (e.g. /User/usr/Tool/Splice-decoder-main/toy_data)").ask()
validate_not_empty(rmats_path, "rMATS output path")
validate_directory(rmats_path, "rMATS output")
config['Your_rMATS'] = os.path.join(os.path.abspath(rmats_path), "")

## Target gene list
target_gene = questionary.text("Enter your target gene list (e.g. all OR /User/usr/Tool/Splice-decoder-main/target_genes.tsv)").ask()
validate_not_empty(target_gene, "Target gene list")
if target_gene.lower() != "all":
    validate_file(target_gene, "Target gene list")
config['target_gene'] = target_gene

## GTF file
gtf_path = questionary.text("Enter your GTF file with its full path (e.g. /path/to/toy.gtf)").ask()
validate_not_empty(gtf_path, "GTF file")
validate_file(gtf_path, "GTF file")
config['Your_GTF'] = gtf_path

## Scoring
if sys.argv[2] != "toy":
    get_score = questionary.text("Do you want to calculate the effect score? [yes/no]").ask()
    validate_not_empty(get_score, "Effect score option")
    validate_choice(get_score, ["yes", "no"], "effect score option")
    config['get_score'] = get_score.lower()
    if config['get_score'] == "no":
        config['Your_TPM'] = "N"
        config['bam_list'] = "N"
        config['tpm'] = "N"
    else:
        your_tpm = questionary.text("Enter your TPM matrix with full path (e.g. /User/usr/Tool/Splice-decoder-main/toy_data/tpm.tsv or N)").ask()
        validate_not_empty(your_tpm, "TPM matrix")
        config['Your_TPM'] = your_tpm
        if your_tpm.upper() == "N":	# SpliceDecoder will calculate TPM by using stringtie with the given bamfiles
            bam_list = questionary.text("Enter your bamlist which should contains bamfile with their full path in each line\n(e.g. /User/usr/Tool/Splice-decoder-main/toy_data/bam_list.txt or N)").ask()
            validate_not_empty(bam_list, "BAM list")
            validate_file(bam_list, "BAM list")
            with open(bam_list) as f:
                bam_files = [line.strip() for line in f if line.strip()]
            if not bam_files:
                print("ERROR: BAM list is empty.")
                sys.exit(1)
            for bam in bam_files:
                if not os.path.isfile(bam):
                    print(f"ERROR: BAM file does not exist: {bam}")
                    sys.exit(1)
                    
            config['bam_list'] = bam_list
            config['tpm'] = "Y"
        else:	# SpliceDecoder will use the given TPM matrix
            validate_file(your_tpm, "TPM matrix")
            config['bam_list'] = "N"
            config['tpm'] = "Y_own"

    ## Species
    species = questionary.text("Enter a species of your data (human or mouse)").ask()
    validate_not_empty(species, "Species")
    validate_choice(species, ["human", "mouse"], "species")
    config['species'] = species.lower()

    ## GTF type
    seq_type = questionary.text("Enter a type of GTF (SR or LR)").ask()
    validate_not_empty(seq_type, "GTF type")
    validate_choice(seq_type, ["sr", "lr"], "GTF type")
    config['seq_type'] = seq_type.upper()
   
else:	# For toy data set
	config['get_score'] = "no"
	config['Your_TPM'] = "N"
	config['bam_list'] = "N"
	config['tpm'] = "N"
	config["species"] = "mouse"
	config['seq_type'] = "LR"

nmd_met = questionary.text("Specify a NMD definition method (default or sensitive)").ask()
validate_not_empty(nmd_met, "NMD definition method")
validate_choice(nmd_met, ["default", "sensitive"], "NMD definition method")
config['nmd_met'] = nmd_met.lower()

## rMATS filtering
fdr_input = questionary.text("Enter a FDR cut off for your rMATS (float [0-1], default 0.05)").ask()
try:
    config['FDR'] = float(fdr_input) if fdr_input else 0.05
except ValueError:
    print("ERROR: FDR must be a numeric value.")
    sys.exit(1)

if not 0 <= config['FDR'] <= 1:
    print("ERROR: FDR must be between 0 and 1.")
    sys.exit(1)
    
psi_input = questionary.text("Enter a |dPSI| cut off for your rMATS (float [0-1], default 0.1)").ask()
try:
    config['PSI'] = float(psi_input) if psi_input else 0.1
except ValueError:
    print("ERROR: PSI must be a numeric value.")
    sys.exit(1)

if not 0 <= config['PSI'] <= 1:
    print("ERROR: PSI cutoff must be between 0 and 1.")
    sys.exit(1)
    
njobs_input = questionary.text("Enter the number of CPUs (integer >= 5, default 5)").ask()
try:
    config['njobs'] = int(njobs_input) if njobs_input else 5
except ValueError:
    print("ERROR: Number of CPUs must be an integer.")
    sys.exit(1)
if config['njobs'] < 0:
    print("ERROR: Number of CPUs must be at least 1")
    sys.exit(1)

## Specify 3rd party tool path
config['conda'] = sys.argv[1]
config['cpat'] = os.path.join(config['conda'], "bin/cpat")
config['bedtools'] = os.path.join(config['conda'], "bin/bedtools")

with open(f"{config['Main']}{output_prefix}.config", "w") as f:
    for key, value in config.items():
        f.write(f'{key}="{value}"\n')

print(f"### Your {output_prefix}.config is available here: {config['Main']} \nYou can use `bash Main.sh $Function {output_prefix}.config` or `sbatch Main.sh $Function {output_prefix}.config` in your terminal.")
print(f"### You can get more information for the Function variable of Main.sh by using bash `Main.sh -h`")
