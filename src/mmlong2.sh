#!/bin/bash
# DESCRIPTION: Wrapper script for running mmlong2 Snakemake workflow
# AUTHOR: Mantas Sereika, mase@bio.aau.dk, 2026
# LICENSE: GNU General Public License

# Pre-set default settings
set -eo pipefail
script="$(dirname $(realpath "$0"))"
config1=$script/config/mmlong2-lite.yaml
snakefile1=$script/mmlong2-lite.smk
sing1=$script/sing-mmlong2-lite
config2=$script/config/mmlong2-proc.yaml
snakefile2=$script/mmlong2-proc.smk
sing2=$script/sing-mmlong2-proc
help=$script/help.txt
sing_bind=$(grep sing_bind $config1 | cut -d" " -f2 | tr -d '\r')
version=$(grep version $config2 | cut -d" " -f2 | tr -d '\r')
zenodo_id=$(grep zenodo_id $config2 | cut -d" " -f2 | tr -d '\r')
mode=$(grep mode $config1 | cut -d" " -f2 | tr -d '\r')
fastq=$(grep fastq $config1 | cut -d" " -f2 | tr -d '\r')
sample=$(grep sample $config1 | cut -d" " -f2 | tr -d '\r')
loc=$(grep loc $config1 | cut -d" " -f2 | tr -d '\r')
proc=$(grep -w proc $config1 | cut -d" " -f2 | tr -d '\r')
cov=$(grep reads_diffcov $config1 | cut -d" " -f2 | tr -d '\r')
assembler=$(grep assembler $config1 | cut -d" " -f2 | tr -d '\r')
custom_assembly=$(grep custom_assembly $config1 | cut -d" " -f2 | tr -d '\r')
assembly_info=$(grep assembly_info $config1 | cut -d" " -f2 | tr -d '\r')
asm_extra=$(grep asm_extra $config1 | cut -d" " -f2 | tr -d '\r')
medaka_status=$(grep medaka_status $config1 | cut -d" " -f2 | tr -d '\r')
medak_mod_pol=$(grep medak_mod_pol $config1 | cut -d" " -f2 | tr -d '\r')
curation_status=$(grep curation_status $config1 | cut -d" " -f2 | tr -d '\r')
rename_status=$(grep rename_status $config1 | cut -d" " -f2 | tr -d '\r')
tiara_status=$(grep tiara_status $config1 | cut -d" " -f2 | tr -d '\r')
eukfilt_status=$(grep eukfilt_status $config1 | cut -d" " -f2 | tr -d '\r')
euk_status=$(grep euk_status $config1 | cut -d" " -f2 | tr -d '\r')
prok_status=$(grep prok_status $config1 | cut -d" " -f2 | tr -d '\r')
min_contig_len=$(grep min_contig_len $config1 | cut -d" " -f2 | tr -d '\r')
min_prok_cov=$(grep min_prok_cov $config1 | cut -d" " -f2 | tr -d '\r')
min_euk_cov=$(grep min_euk_cov $config1 | cut -d" " -f2 | tr -d '\r')
min_prok_len=$(grep min_prok_len $config1 | cut -d" " -f2 | tr -d '\r')
min_euk_len=$(grep min_euk_len $config1 | cut -d" " -f2 | tr -d '\r')
semibin_mod=$(grep semibin_mod $config1 | cut -d" " -f2 | tr -d '\r')
min_compl_euk=$(grep min_compl_euk $config1 | cut -d" " -f2 | tr -d '\r')
skip_metabat2_euk=$(grep skip_metabat2_euk $config1 | cut -d" " -f2 | tr -d '\r')
skip_quickbin_euk=$(grep skip_quickbin_euk $config1 | cut -d" " -f2 | tr -d '\r')
skip_vamb_euk=$(grep skip_vamb_euk $config1 | cut -d" " -f2 | tr -d '\r')
skip_semibin2_euk=$(grep skip_semibin2_euk $config1 | cut -d" " -f2 | tr -d '\r')
skip_remag_euk=$(grep skip_remag_euk $config1 | cut -d" " -f2 | tr -d '\r')
lorbin_status=$(grep lorbin_status $config1 | cut -d" " -f2 | tr -d '\r')
bakta_plot=$(grep bakta_plot $config2 | cut -d" " -f2 | tr -d '\r')
bakta_extra=$(grep bakta_extra $config2 | cut -d" " -f2 | tr -d '\r')
db_rrna_prok=$(grep db_rrna_prok $config2 | cut -d" " -f2 | tr -d '\r')
db_rrna_euk=$(grep db_rrna_euk $config2 | cut -d" " -f2 | tr -d '\r')
db_gunc=$(grep db_gunc $config2 | cut -d" " -f2 | tr -d '\r')
db_bakta=$(grep db_bakta $config2 | cut -d" " -f2 | tr -d '\r')
db_busco=$(grep db_busco $config2 | cut -d" " -f2 | tr -d '\r')
db_metabuli=$(grep db_metabuli $config2 | cut -d" " -f2 | tr -d '\r')
db_gtdb=$(grep db_gtdb $config2 | cut -d" " -f2 | tr -d '\r')
dl_rrna_prok=$(grep dl_rrna_prok $config2 | cut -d" " -f2 | tr -d '\r')
dl_rrna_euk=$(grep dl_rrna_euk $config2 | cut -d" " -f2 | tr -d '\r')
dl_gunc=$(grep dl_gunc $config2 | cut -d" " -f2 | tr -d '\r')
dl_bakta=$(grep dl_bakta $config2 | cut -d" " -f2 | tr -d '\r')
dl_metabuli=$(grep dl_metabuli $config2 | cut -d" " -f2 | tr -d '\r')
dl_gtdb=$(grep dl_gtdb $config2 | cut -d" " -f2 | tr -d '\r')
dl_busco=$(grep dl_busco $config2 | cut -d" " -f2 | tr -d '\r')
cleanup_status=$(grep cleanup_status $config1 | cut -d" " -f2 | tr -d '\r')
apptainer_status=$(grep apptainer_status $config1 | cut -d" " -f2 | tr -d '\r')
env_1=$(grep env_1: $config1 | cut -d" " -f2 | tr -d '\r')
env_2=$(grep env_2 $config1 | cut -d" " -f2 | tr -d '\r')
env_3=$(grep env_3 $config1 | cut -d" " -f2 | tr -d '\r')
env_4=$(grep env_4 $config1 | cut -d" " -f2 | tr -d '\r')
env_5=$(grep env_5 $config1 | cut -d" " -f2 | tr -d '\r')
env_6=$(grep env_6 $config1 | cut -d" " -f2 | tr -d '\r')
env_7=$(grep env_7 $config1 | cut -d" " -f2 | tr -d '\r')
env_8=$(grep env_8 $config1 | cut -d" " -f2 | tr -d '\r')
env_9=$(grep env_9 $config1 | cut -d" " -f2 | tr -d '\r')
env_10=$(grep env_10 $config1 | cut -d" " -f2 | tr -d '\r')
env_11=$(grep env_11 $config2 | cut -d" " -f2 | tr -d '\r')
env_12=$(grep env_12 $config2 | cut -d" " -f2 | tr -d '\r')
env_13=$(grep env_13 $config2 | cut -d" " -f2 | tr -d '\r')
env_14=$(grep env_14 $config2 | cut -d" " -f2 | tr -d '\r')
env_15=$(grep env_15 $config2 | cut -d" " -f2 | tr -d '\r')
db_install="FALSE"
db_dir=$(pwd)
dryrun=""
touch=""
conda_prefix=""
stage="OFF"
stages=("OFF" "assembly" "curation" "filtering" "coverage" "singletons" "prokaryotes" "eukaryotes" "binning" "taxonomy" "annotation" "extraqc" "stats")
binmode=$(grep binmode $config1 | cut -d" " -f2 | tr -d '\r')
binmodes=("fast" "default" "extended")
rerun="OFF"
rule1="Finalise_prok"
rule2="Finalise"
extra1=""
extra2=""
apptainer="apptainer"
tmp=$TMPDIR

# Assign inputs
while test $# -gt 0; do
           case "$1" in
                -h | --help) eval "echo \"$(<"$help")\""; exit 0;;
                -v | --version) printf -- "mmlong2, version $version\n"; exit 0;;
                -db | --install_databases) db_install="TRUE"; shift;;	
                -dbd | --database_dir) shift; db_dir=$1 && db_install="TRUE"; shift;;
                -n | --dryrun) dryrun="-n"; shift;;	
                -t | --touch) touch="--touch"; shift;;	
                -env | --conda_envs_only) apptainer="" && apptainer_status="FALSE" && conda_prefix="--conda-prefix $script/conda"; shift;;
                -np | --nanopore_reads) shift; fastq=$1 && mode="Nanopore-simplex"; shift;;
                -pb | --pacbio_reads) shift; fastq=$1 && mode="PacBio-HiFi"; shift;;
                -o | --output_dir) shift; sample=$1; shift;;
                -p | --processes) shift; proc=$1; shift;;
                -med | --use_medaka) medaka_status="TRUE"; shift;;
                -who | --use_whokaryote) tiara_status="FALSE"; shift;;	
                -srn | --skip_rename) rename_status="FALSE"; shift;;
                -sef | --skip_eukfilt) eukfilt_status="FALSE"; shift;;
                -euk | --bin_eukaryote) euk_status="TRUE"; shift;;
                -spk | --skip_prokaryote) prok_status="FALSE" && euk_status="TRUE" && rule1="Finalise_euk"; shift;;
                -cov | --coverage) shift; cov=$1; shift;;
                -bin | --binning_mode) shift; binmode=$1; shift;;
                -run | --run_until) shift; stage=$1; shift;;
                -tmp | --temporary_dir) shift; tmp=$1; shift;;
                -ca | --custom_assembly) shift; custom_assembly=$1 && assembler="custom"; shift;; 
                -cai | --custom_assembly_info) shift; assembly_info=$1; shift;;
                -mm | --medaka_model) shift; medak_mod_pol=$1 && medaka_status="TRUE"; shift;;					
                -mcl | --min_contig_len) shift; min_contig_len=$1; shift;;
                -mpc | --min_prok_cov) shift; min_prok_cov=$1; shift;;
                -mec | --min_euk_cov) shift; min_euk_cov=$1; shift;;
                -mlp | --min_len_prok) shift; min_prok_len=$1; shift;;
                -mle | --min_len_euk) shift; min_euk_len=$1; shift;;
                -sem | --semibin_model) shift; semibin_mod=$1; shift;;
                -fly | --use_metaflye) assembler="metaflye"; shift;;
                -dbg | --use_metamdbg) assembler="metamdbg"; shift;;
                -myl | --use_myloasm) assembler="myloasm"; shift;;
                -lrb | --use_lorbin) lorbin_status="TRUE" && binmode="extended"; shift;;
                -mce | --min_compl_euk) shift; min_compl_euk=$1; shift;;
                -sme | --skip_metabat2_euk) skip_metabat2_euk="TRUE"; shift;;
                -sqe | --skip_quickbin_euk) skip_quickbin_euk="TRUE"; shift;;
                -sve | --skip_vamb_euk) skip_vamb_euk="TRUE"; shift;;
                -sse | --skip_semibin2_euk) skip_semibin2_euk="TRUE"; shift;;
                -sre | --skip_remag_euk) skip_remag_euk="TRUE"; shift;;
                -scr | --skip_curation) curation_status="FALSE"; shift;;
                -scl | --skip_cleanup) cleanup_status="FALSE"; shift;;
                -re | --rerun-recovery) rerun="ON"; shift;;	
                -drp | --database_rrna_prok) shift; db_rrna_prok=$1; shift;;		
                -dre | --database_rrna_euk) shift; db_rrna_euk=$1; shift;;
                -gunc | --database_gunc) shift; db_gunc=$1; shift;;	
                -bkt | --database_bakta) shift; db_bakta=$1; shift;;	
                -bsc | --database_busco) shift; db_busco=$1; shift;;	
                -mtb | --database_metabuli) shift; db_metabuli=$1; shift;;	
                -gtdb | --database_gtdb) shift; db_gtdb=$1; shift;;
                -r1 | --rule1) shift; rule1=$1; shift;;	
                -r2 | --rule2) shift; rule2=$1; shift;;					
                -x1 | --extra_inputs1) shift; extra1=$1; shift;;	
                -x2 | --extra_inputs2) shift; extra2=$1; shift;;		
                -xb | --extra_bakta) shift; bakta_extra=$(printf '%s' "$1" | tr ' ' ','); shift;;					
                -xa | --extra_asm) shift; asm_extra=$(printf '%s' "$1" | tr ' ' ','); shift;;
                -xbp | --extra_bind_path) shift; sing_bind=$1; shift;;
                *)
                   printf "ERROR: $1 is not a recognized input! \nType mmlong2 --help for more information on workflow usage.\n"
                   exit 1;
                   ;;
          esac
  done  

# Run database installation
if [ "$db_install" == "TRUE" ]; then source mmlong2-db; fi

# Basic checks
if [[ ! " ${stages[@]} " =~ " ${stage} " ]]; then echo "ERROR: provided input for early stoppage not recognized" && exit 1; fi
if [[ ! " ${binmodes[@]} " =~ " ${binmode} " ]]; then echo "ERROR: provided setting for binning mode not recognized" && exit 1; fi
if [ $fastq == "none" ]; then printf -- "$usage_text" && echo "ERROR: Sequencing reads not provided" && exit 1; fi
if [ ! -f $fastq ]; then printf -- "$usage_text" && echo "ERROR: Provided sequencing read file not found" && exit 1; fi
if [ ! $cov == "none" ] && [ ! -f $cov ]; then printf -- "$usage_text" && echo "ERROR: Provided dataframe for differential coverage binning not found" && exit 1; fi
if [ $assembler == "custom" ]; then if [ ! -f $custom_assembly ]; then printf -- "$usage_text" && echo "ERROR: Provided custom assembly not found" && exit 1; fi; fi
if [ ! $assembly_info == "FALSE" ]; then if [ ! -f $assembly_info ]; then printf -- "$usage_text" && echo "ERROR: Provided custom assembly information file not found" && exit 1; fi; fi 
bytes_left="$(df --output=avail -B 1 "$(pwd)" | tail -n 1)" && gigabytes_left=$(($bytes_left/1024**3))
if [ $gigabytes_left -lt 100 ]; then  echo "ERROR: Less than 100 GB of free space left in working directory" && exit 1; else echo "$gigabytes_left GB of free space available in working directory"; fi
if ! command -v conda &> /dev/null; then echo "ERROR: Dependency (((conda))) could not be found" && exit 1; fi
if ! command -v snakemake &> /dev/null; then echo "ERROR: Dependency (((snakemake))) could not be found" && exit 1; fi
if ! command -v singularity &> /dev/null; then echo "ERROR: Dependency (((singularity))) could not be found" && exit 1; fi
if ! command -v dirname &> /dev/null; then echo "ERROR: Dependency (((dirname))) could not be found" && exit 1; fi
if [[ "$euk_status" == "TRUE" ]] && [[ "$skip_metabat2_euk" == "TRUE" ]] && [[ "$skip_vamb_euk" == "TRUE" ]] && [[ "$skip_quickbin_euk" == "TRUE" ]] && [[ "$skip_semibin2_euk" == "TRUE" ]] && [[ "$skip_remag_euk" == "TRUE" ]]; then echo "ERROR: No binners selected for eukaryote genome recovery" && exit 1; fi
if [ $mode == "PacBio-HiFi" ]; then medaka_status="FALSE"; fi

# Setup singularity container
if [[ "$apptainer" == "apptainer" ]] && [[ ! -d  "$script/sing-mmlong2-lite" || ! -d  "$script/sing-mmlong2-proc" ]]
then
	echo "Pre-built Singularity containers not found. Starting download and extraction..."
	sleep 10s
	zenodo_get -r $zenodo_id -o $script -v 3
	if [[ ! -d  "$script/sing-mmlong2-lite" ]]; then echo "Extracting containers (1/2)..." && pv $script/sing-mmlong2-lite-*.tar.gz | pigz -dc - | tar xf - -C $script/. && rm $script/sing-mmlong2-lite-*.tar.gz; fi
	if [[ ! -d  "$script/sing-mmlong2-proc" ]]; then echo "Extracting containers (2/2)..." && pv $script/sing-mmlong2-proc-*.tar.gz | pigz -dc - | tar xf - -C $script/. && rm $script/sing-mmlong2-proc-*.tar.gz; fi
fi

# Configure early stoppage
if [ $stage == "assembly" ]; then if [ $assembler == "myloasm" ]; then rule1="Assembly_myloasm"; fi ; fi
if [ $stage == "assembly" ]; then if [ $assembler == "metaflye" ]; then rule1="Assembly_metaFlye"; fi ; fi
if [ $stage == "assembly" ]; then if [ $assembler == "metamdbg" ]; then rule1="Assembly_metaMDBG"; fi ; fi
if [ $stage == "assembly" ]; then if [ $assembler == "custom" ]; then rule1="Assembly_custom"; fi ; fi
if [ $stage == "curation" ]; then rule1="Curation_selection" && curation_status="TRUE"; fi
if [ $stage == "filtering" ]; then rule1="Filtering_euk"; fi
if [ $stage == "coverage" ]; then rule1="Coverage_aggregate"; fi
if [ $stage == "singletons" ]; then rule1="Singletons_checkm2"; fi
if [ $stage == "prokaryotes" ]; then rule1="Binning_checkm1" && prok_status="TRUE" && euk_status="FALSE"; fi
if [ $stage == "eukaryotes" ]; then rule1="Binning_aggregate_euk" && prok_status="FALSE" && euk_status="TRUE"; fi
if [ $stage == "binning" ]; then rule2="OFF" && rerun="ON"; fi
if [ $stage == "taxonomy" ]; then rule2="Taxonomy_aggregate"; fi
if [ $stage == "annotation" ]; then rule2="Annotation_aggregate"; fi
if [ $stage == "extraqc" ]; then rule2="ExtraQC_aggregate"; fi
if [ $stage == "stats" ]; then rule2="Stats_aggregate"; fi
if [ ! $rule1 == "Finalise_prok" ] && [ ! $rule1 == "Finalise_euk" ]; then rule2="OFF" && rerun="ON"; fi

# Configure input paths
if [[ "$sample" = *"/"* ]]; then if [[ "$sample" = /* ]]; then loc="$(dirname $sample)" && sample="$(basename $sample)"; else loc="$(pwd)/$(dirname $sample)" && sample="$(basename $sample)"; fi; else loc=$(pwd); fi
if [[ ! "$fastq" = /* ]]; then fastq="$(pwd)/$fastq"; fi
if [[ ! "$tmp" = /* ]]; then tmp="$(pwd)/$tmp"; fi
if [[ ! "$cov" = /* && ! "$cov" = "none" ]]; then cov="$(pwd)/$cov"; fi
if [[ ! "$custom_assembly" = /* && ! "$custom_assembly" = "FALSE" ]]; then custom_assembly="$(pwd)/$custom_assembly"; fi
if [[ ! "$assembly_info" = /* && ! "$assembly_info" = "FALSE" ]]; then assembly_info="$(pwd)/$assembly_info"; fi

# Configure cache, temporary file paths, log verbosity, and locale
if [ ! -d ".pycache" ]; then mkdir .pycache; fi
export PYTHONPYCACHEPREFIX="$(pwd)/.pycache"
export TMPDIR=$tmp
export SNAKEMAKE_SOURCE_CACHE=$tmp
export SNAKEMAKE_OUTPUT_CACHE=$tmp
export XDG_CACHE_HOME=$tmp
export PYTHONWARNINGS="ignore::SyntaxWarning"
export LC_ALL=C.UTF-8
export LANG=C.UTF-8

# Configure environments for conda-only mode
if [[ "$apptainer" == "" ]]
then
export CONDA_CHANNEL_PRIORITY=flexible
env_1=$script/envs/env_1.yaml
env_2=$script/envs/env_2.yaml
env_3=$script/envs/env_3.yaml
env_4=$script/envs/env_4.yaml
env_5=$script/envs/env_5.yaml
env_6=$script/envs/env_6.yaml
env_7=$script/envs/env_7.yaml
env_8=$script/envs/env_8.yaml
env_9=$script/envs/env_9.yaml
env_10=$script/envs/env_10.yaml
env_11=$script/envs/env_11.yaml
env_12=$script/envs/env_12.yaml
env_13=$script/envs/env_13.yaml
env_14=$script/envs/env_14.yaml
env_15=$script/envs/env_15.yaml
fi

# Configure Singularity bindings for MAG recovery workflow
singularity_binds="-B $(pwd) -B $TMPDIR -B $(dirname $fastq) -B $loc "
if [ ! $custom_assembly == "FALSE" ]; then singularity_binds=$(echo "$singularity_binds -B $(dirname $custom_assembly)"); fi
if [ ! $assembly_info == "FALSE" ]; then singularity_binds=$(echo "$singularity_binds -B $(dirname $assembly_info)"); fi
if [ ! "$sing_bind" == "none" ]; then singularity_binds=$(echo "$singularity_binds -B $sing_bind"); fi
if [ ! $cov == "none" ]; then singularity_binds=$(echo "$singularity_binds -B $(dirname $cov)"); fi
if [ ! $cov == "none" ]; then while read line || [ -n "$line" ]; do
	type="$(echo $line | cut -f1 -d",")"
	reads="$(echo $line | cut -f2 -d",")"
	if [[ ! -f "$reads" ]]; then printf "ERROR: provided read file for differential coverage binning not found \n$reads\n" && exit 1; fi;
	if [[ ! "$type" = "PB" ]] && [[ ! "$type" = "IL" ]] && [[ ! "$type" = "NP" ]]; then printf "ERROR: unrecognised read type for differential coverage binning\n $type with $reads\n" && exit 1; fi;
	singularity_binds=$(echo "$singularity_binds -B $(dirname $reads)")
done < $cov; fi;

# Run snakemake workflow for MAG recovery 
if [ "$rerun" == "ON" ] || ([ ! -f "$loc/$sample/results/${sample}_bins_prok.tsv" ] && [ "$prok_status" == "TRUE" ]) || ([ ! -f "$loc/$sample/results/${sample}_bins_euk.tsv" ] && [ "$euk_status" == "TRUE" ]); then
echo "Starting Snakemake workflow (MAG recovery) for $sample with $mode reads and $proc multi-threading instances..."
snakemake $dryrun $touch --software-deployment-method conda $apptainer $conda_prefix --apptainer-args "$singularity_binds" --cores $proc --resources usage=100 --rerun-incomplete --nolock -s $snakefile1 --configfile $config1 -R $rule1 --until $rule1 \
	--config sing=$sing1 sample=$sample loc=$loc fastq=$fastq proc=$proc mode=$mode reads_diffcov=$cov assembler=$assembler custom_assembly=$custom_assembly assembly_info=$assembly_info asm_extra=$asm_extra \
	medaka_status=$medaka_status medak_mod_pol=$medak_mod_pol curation_status=$curation_status rename_status=$rename_status eukfilt_status=$eukfilt_status tiara_status=$tiara_status binmode=$binmode min_contig_len=$min_contig_len min_prok_cov=$min_prok_cov min_euk_cov=$min_euk_cov prok_status=$prok_status euk_status=$euk_status min_compl_euk=$min_compl_euk \
	min_prok_len=$min_prok_len min_euk_len=$min_euk_len semibin_mod=$semibin_mod lorbin_status=$lorbin_status skip_metabat2_euk=$skip_metabat2_euk skip_quickbin_euk=$skip_quickbin_euk skip_vamb_euk=$skip_vamb_euk skip_semibin2_euk=$skip_semibin2_euk skip_remag_euk=$skip_remag_euk cleanup_status=$cleanup_status apptainer_status=$apptainer_status env_1=$env_1 env_2=$env_2 env_3=$env_3 env_4=$env_4 env_5=$env_5 env_6=$env_6 env_7=$env_7 env_8=$env_8 env_9=$env_9 env_10=$env_10 $extra1 2> >(stdbuf -oL grep -Ev "here-document|While bind mounting|underlay of" >&2); fi

# Database checks
if [ ! -f $db_rrna_prok ]; then printf "ERROR: Provided prokaryotic rRNA database not found at $db_rrna_prok \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -f $db_rrna_euk ]; then printf "ERROR: Provided eukaryotic rRNA database not found at $db_rrna_euk \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -f $db_gunc ]; then printf "ERROR: Provided GUNC database not found at $db_gunc \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -d $db_metabuli ]; then printf "ERROR: Provided Metabuli database not found at $db_metabuli \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -d $db_gtdb ]; then printf "ERROR: Provided GTDB database not found at $db_gtdb \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -d $db_bakta ]; then printf "ERROR: Provided Bakta database not found at $db_bakta \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi
if [ ! -d $db_busco ]; then printf "ERROR: Provided Busco database not found at $db_busco \nDatabase can be installed by running the workflow with --install_databases option\n" && exit 1; fi

# MAG recovery check
mags_type="FALSE"
if ls "$loc/$sample/results/bins_prok/"*.fa >/dev/null 2>&1 && ls "$loc/$sample/results/bins_euk/"*.fa >/dev/null 2>&1; then mags_type="both";
elif ls "$loc/$sample/results/bins_euk/"*.fa >/dev/null 2>&1; then mags_type="euk";
elif ls "$loc/$sample/results/bins_prok/"*.fa >/dev/null 2>&1; then mags_type="prok";
else mags_type="FALSE"; fi

# Run snakemake workflow for MAG analysis
if [ ! $rule2 == "OFF" ] && [ ! $mags_type == "FALSE" ]; then
echo "Starting Snakemake workflow (MAG analysis) for $sample with $mode reads and $proc multi-threading instances..."
singularity_binds="-B $(pwd) -B $TMPDIR -B $(dirname $fastq) -B $loc -B $(dirname $db_rrna_prok) -B $(dirname $db_rrna_euk) -B $(dirname $db_gunc) -B $db_bakta -B $db_busco -B $db_gtdb -B $db_metabuli"
snakemake $dryrun $touch --software-deployment-method conda $apptainer $conda_prefix --apptainer-args "$singularity_binds" --cores $proc --resources usage=100 --rerun-incomplete --nolock -s $snakefile2 --configfile $config2 -R $rule2 --until $rule2 \
	--config sing=$sing2 sample=$sample loc=$loc fastq=$fastq proc=$proc mode=$mode binmode=$binmode cleanup_status=$cleanup_status apptainer_status=$apptainer_status mags_type=$mags_type bakta_plot=$bakta_plot bakta_extra=$bakta_extra \
	db_rrna_prok=$db_rrna_prok db_rrna_euk=$db_rrna_euk db_gunc=$db_gunc db_bakta=$db_bakta db_metabuli=$db_metabuli db_gtdb=$db_gtdb db_busco=$db_busco env_11=$env_11 env_12=$env_12 env_13=$env_13 env_14=$env_14 env_15=$env_15 $extra2 2> >(stdbuf -oL grep -Ev "here-document|While bind mounting|underlay of" >&2)

# Result info for early stoppage
if [ $stage == "taxonomy" ] && [ -f $loc/$sample/tmp/taxa/contigs_taxonomy.tsv ]; then
if [ -f $loc/$sample/tmp/taxa/bins_prok_taxonomy.tsv ]; then rsync $loc/$sample/tmp/taxa/bins_prok_taxonomy.tsv $loc/$sample/results/${sample}_bins_prok_taxonomy.tsv; fi
if [ -f $loc/$sample/tmp/taxa/bins_euk_taxonomy.tsv ]; then rsync $loc/$sample/tmp/taxa/bins_euk_taxonomy.tsv $loc/$sample/results/${sample}_bins_euk_taxonomy.tsv; fi
rsync $loc/$sample/tmp/taxa/contigs_taxonomy.tsv $loc/$sample/results/${sample}_contigs_taxonomy.tsv
printf "\nEnd of partial genome analysis workflow\nTaxonomy results can be found at:\n$loc/$sample/results\n"; fi

if [ $stage == "annotation" ] && [ -f $loc/$sample/tmp/annotation/annotation.done ]; then
if [ -f $loc/$sample/tmp/annotation/bins_prok_annotation.tsv ]; then rsync $loc/$sample/tmp/annotation/bins_prok_annotation.tsv $loc/$sample/results/${sample}_bins_prok_annotation.tsv; fi
if [ -f $loc/$sample/tmp/annotation/bins_euk_annotation.tsv ]; then rsync $loc/$sample/tmp/annotation/bins_euk_annotation.tsv $loc/$sample/results/${sample}_bins_euk_annotation.tsv; fi
printf "\nEnd of partial genome analysis workflow\nAnnotation results can be found at:\n$loc/$sample/results\n"; fi

if [ $stage == "extraqc" ] && [ -f $loc/$sample/tmp/extra_qc/contigs_extraqc.tsv ]; then 
if [ -f $loc/$sample/tmp/extra_qc/bins_prok_extraqc.tsv ]; then rsync $loc/$sample/tmp/extra_qc/bins_prok_extraqc.tsv $loc/$sample/results/${sample}_bins_prok_extraqc.tsv; fi
if [ -f $loc/$sample/tmp/extra_qc/bins_euk_extraqc.tsv ]; then rsync $loc/$sample/tmp/extra_qc/bins_euk_extraqc.tsv $loc/$sample/results/${sample}_bins_euk_extraqc.tsv; fi
rsync $loc/$sample/tmp/extra_qc/contigs_extraqc.tsv $loc/$sample/results/${sample}_contigs_extraqc.tsv
printf "\nEnd of partial genome analysis workflow\nExtra QC results can be found at:\n$loc/$sample/results\n"; fi

if [ $stage == "stats" ] && [ -f $loc/$sample/tmp/stats/gen_stats.tsv ]; then
rsync $loc/$sample/tmp/stats/gen_stats.tsv $loc/$sample/results/${sample}_gen_stats.tsv
rsync $loc/$sample/tmp/stats/contigs_stats.tsv $loc/$sample/results/${sample}_contigs_stats.tsv
printf "\nEnd of partial genome analysis workflow\nRead and assembly stats can be found at:\n$loc/$sample/results/${sample}_gen_stats.tsv\n$loc/$sample/results/${sample}_contigs_stats.tsv\n"; fi; fi
exit 0
