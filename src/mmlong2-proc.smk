# DESCRIPTION: Snakemake workflow for analysing metagenomic bins
# AUTHOR: Mantas Sereika (mase@bio.aau.dk)
# LICENSE: GNU General Public License

import os
import re
import sys
import glob
import pandas as pd
import numpy as np

shell.executable("/bin/bash")
singularity: config["sing"]

wf_v=config["version"]
binmode=config["binmode"]

mode=config["mode"]
modes=['Nanopore-simplex', 'PacBio-HiFi']

dbs_barrnap=['bac', 'arc', 'euk', 'mito']
dbs_trnascan=['G', 'B', 'A', 'E']

proc=config["proc"]
proc_sub=config["proc_sub"]

loc=config["loc"]
sample=config["sample"]
fastq=config["fastq"]

def get_bins_prok():	
    bins_full=glob.glob(os.path.join(loc, sample, "results/bins_prok/*.fa"))
    bins = [os.path.splitext(os.path.basename(file))[0] for file in bins_full]
    return bins

def get_bins_euk():	
    bins_full=glob.glob(os.path.join(loc, sample, "results/bins_euk/*.fa"))
    bins = [os.path.splitext(os.path.basename(file))[0] for file in bins_full]
    return bins

def get_splits(split_max):
    contigs = len(open(os.path.join(loc, sample, "tmp/binning/contig_bin.tsv")).readlines())
    return min(contigs, split_max)

def get_mapping(mode):
    if mode == "PacBio-HiFi": return "PB"
    else: return "NP"

def get_bakta_params(bakta_extra):
    if bakta_extra == "FALSE": return " "
    else: return re.sub(","," ",bakta_extra)

onstart:
    from snakemake.utils import min_version
    min_version("9.9.0")
    if not os.path.exists(config["db_metabuli"]): sys.exit(print("Metabuli database input (((",config["db_metabuli"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_bakta"]): sys.exit(print("Bakta database input (((",config["db_bakta"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_busco"]): sys.exit(print("Busco database input (((",config["db_busco"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_gtdb"]): sys.exit(print("GTDB-tk database input (((",config["db_gtdb"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_rrna_prok"]): sys.exit(print("Prokaryotic rRNA database input (((",config["db_rrna_prok"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_rrna_euk"]): sys.exit(print("Eukaryotic rRNA database input (((",config["db_rrna_euk"],"))) not found. Aborting..."))
    if not os.path.exists(config["db_gunc"]): sys.exit(print("GUNC database input (((",config["db_gunc"],"))) not found. Aborting..."))
    if not os.path.exists(fastq): sys.exit(print("Read input (((",fastq,"))) not found. Aborting..."))
    if not config["barrnap_prok"] in dbs_barrnap: sys.exit(print("Provided Barrnap database (((",config["barrnap_prok"],"))) not recognised. Aborting..."))
    if not config["barrnap_euk"] in dbs_barrnap: sys.exit(print("Provided Barrnap database (((",config["barrnap_euk"],"))) not recognised. Aborting..."))
    if not config["barrnap_arc"] in dbs_barrnap: sys.exit(print("Provided Barrnap database (((",config["barrnap_arc"],"))) not recognised. Aborting..."))
    if not config["db_trnascan_prok"] in dbs_trnascan: sys.exit(print("Provided tRNAscan-SE database (((",config["db_trnascan_prok"],"))) not recognised. Aborting..."))
    if not config["db_trnascan_euk"] in dbs_trnascan: sys.exit(print("Provided tRNAscan-SE database (((",config["db_trnascan_euk"],"))) not recognised. Aborting..."))
    if not mode in modes: sys.exit(print("Provided workflow mode (((",mode,"))) not recognised. Aborting..."))
    if len(os.path.join(loc, sample)) > 85: sys.exit(print("Path for provided output too long: (((",os.path.join(loc, sample),")))\nPlease re-run with different output location."))
    if not os.path.exists(os.path.join(loc, sample)): os.makedirs(os.path.join(loc, sample))
    if not os.path.exists(os.path.join(loc, sample, "results")): os.makedirs(os.path.join(loc, sample, "results"))
    if not os.path.exists(os.path.join(loc, sample, "tmp")): os.makedirs(os.path.join(loc, sample, "tmp"))
    if not os.path.exists(os.path.join(loc, sample, "tmp", "logs")): os.makedirs(os.path.join(loc, sample, "tmp", "logs"))
    if not os.path.exists(os.path.join(loc, sample, "tmp", "dep_mmlong2-proc.csv")): 
	    with open(os.path.join(loc, sample, "tmp", "dep_mmlong2-proc.csv"), 'w') as f:
		    f.write("dependency,version\n")
    if not os.path.exists(os.path.join(loc, sample, "tmp", "db_mmlong2-proc.csv")): 
	    with open(os.path.join(loc, sample, "tmp", "db_mmlong2-proc.csv"), 'w') as f:
		    f.write("database,path\n")

onsuccess:
    from datetime import datetime
    now = datetime.now()
    print("MAG analysis for", sample, "with version", wf_v, "completed at", now.strftime("%Y/%m/%d %H:%M:%S"))
    print("Thank you for using mmlong2")

onerror:
    from datetime import datetime
    now = datetime.now()
    print(f"[{now.strftime('%Y/%m/%d %H:%M:%S')}]: ERROR during MAG analysis for '{sample}'")
    print("Inspect Snakemake log files for troubleshooting")

include: "rules/4-taxonomy.smk"
include: "rules/5-annotation.smk"
include: "rules/6-extraqc.smk"
include: "rules/7-stats.smk"
