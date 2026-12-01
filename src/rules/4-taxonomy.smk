# DESCRIPTION: Snakemake rules for running the taxonomic classification sections of the mmlong2 pipeline
# AUTHOR: Mantas Sereika (mase@bio.aau.dk)
# LICENSE: GNU General Public License

rule Taxonomy_gtdb_prok:
    conda: config["env_12"]
    input:
        expand("{loc}/{sample}/results/bins_prok/{bin}.fa",sample=sample,loc=loc,bin=get_bins_prok())
    output:
        os.path.join(loc, sample, "tmp/taxa/gtdb/gtdb.tsv")
    params:
        db=config["db_gtdb"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_taxonomy_gtdb.tsv")
    resources: usage=100
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/taxa" ]; then mkdir {loc}/{sample}/tmp/taxa; fi
        if [ -d "{loc}/{sample}/tmp/taxa/gtdb" ]; then rm -r {loc}/{sample}/tmp/taxa/gtdb; fi
        export GTDBTK_DATA_PATH="{params.db}"
		
        org_dir=$(pwd) && cd {loc}/{sample}/tmp/taxa
        gtdbtk classify_wf --cpus {threads} --genome_dir {loc}/{sample}/results/bins_prok --extension .fa --out_dir gtdb --tmpdir $(pwd) --place_species
        cat {loc}/{sample}/tmp/taxa/gtdb/classify/gtdbtk.bac120.summary.tsv > {output}
        if [ -f "{loc}/{sample}/tmp/taxa/gtdb/classify/gtdbtk.ar53.summary.tsv" ]; then tail -n+2 {loc}/{sample}/tmp/taxa/gtdb/classify/gtdbtk.ar53.summary.tsv >> {output}; fi
        cd $org_dir

        if grep -q "GTDB," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/GTDB,/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "GTDB,{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "gtdbtk" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "gtdbtk " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi  
        """

rule Taxonomy_contigs:
    conda: config["env_11"]
    input:
        os.path.join(loc, sample, "results", f"{sample}_assembly.fasta")
    output:
        res=os.path.join(loc, sample, "tmp/taxa/metabuli/contigs_classifications.tsv"),
        res_filt=os.path.join(loc, sample, "tmp/taxa/metabuli/metabuli_c.tsv")
    params:
        db=config["db_metabuli"],
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_taxonomy_metabuli.tsv")
    resources: usage=100
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/taxa" ]; then mkdir {loc}/{sample}/tmp/taxa; fi
        if [ -d "{loc}/{sample}/tmp/taxa/metabuli" ]; then rm -r {loc}/{sample}/tmp/taxa/metabuli; fi

        metabuli classify {input} {params.db} {loc}/{sample}/tmp/taxa/metabuli contigs --threads {threads} --seq-mode 3 --lineage 1
        cut -f2,8 {output.res} > {output.res_filt}

        if grep -q "Metabuli," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/Metabuli,/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "Metabuli,{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "metabuli" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "metabuli " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Taxonomy_rrna_extract:
    conda: config["env_14"]
    input:
        contigs=os.path.join(loc, sample, "results", f"{sample}_assembly.fasta"),
    output:
        rrna_prok=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_prok.fa"),
        rrna_euk=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_euk.fa"),
        ssu_prok=os.path.join(loc, sample, "tmp/taxa/rrna/ssu_prok.fa"),
        ssu_euk=os.path.join(loc, sample, "tmp/taxa/rrna/ssu_euk.fa"),
    params:
        model_prok=config["barrnap_prok"],
        model_euk=config["barrnap_euk"],
        ssu_prok=config["ssu_prok"],
        ssu_euk=config["ssu_euk"],
        min_len=config["min_len_ssu"],
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_taxonomy_barrnap.tsv")
    resources: usage=100
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/taxa" ]; then mkdir {loc}/{sample}/tmp/taxa; fi
        if [ -d "{loc}/{sample}/tmp/taxa/rrna" ]; then rm -r {loc}/{sample}/tmp/taxa/rrna; fi
        mkdir {loc}/{sample}/tmp/taxa/rrna
        
        barrnap {input.contigs} --threads {threads} --kingdom {params.model_prok} --outseq {output.rrna_prok}
        barrnap {input.contigs} --threads {threads} --kingdom {params.model_euk} --outseq {output.rrna_euk}
        if [ -f "{input.contigs}.fai" ]; then rm {input.contigs}.fai; fi

        grep -A1 -e ">{params.ssu_prok}" {output.rrna_prok} | seqkit seq -m {params.min_len} -o {output.ssu_prok}
        grep -A1 -e ">{params.ssu_euk}" {output.rrna_euk} | seqkit seq -m {params.min_len} -o {output.ssu_euk}
        if ! grep -q "barrnap" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "barrnap " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Taxonomy_rrna_classify:
    conda: config["env_11"]
    input:
        ssu="{loc}/{sample}/tmp/taxa/rrna/ssu_{mode}.fa",
        links=os.path.join(loc, sample, "tmp/binning/contig_bin.tsv"),
    output:
        tax="{loc}/{sample}/tmp/taxa/rrna/rrna_{mode}.tsv",
        ssu="{loc}/{sample}/results/{sample}_rrna_{mode}.fa",
        id="{loc}/{sample}/tmp/taxa/rrna/ssu_{mode}.txt",
    params:
        min_aln_len=config["min_aln_len_ssu"],
        min_aln_frac=config["min_aln_frac_ssu"],
        min_id=config["min_id_ssu"],
        db=lambda wildcards: config["db_rrna_prok"] if wildcards.mode == "prok" else config["db_rrna_euk"],
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_taxonomy_usearch-{mode}.tsv"
    resources: usage=50
    threads: proc / 2
    shell:
        """
        if [ -f "{loc}/{sample}/results/{sample}_rrna_{wildcards.mode}.fa" ]; then rm {loc}/{sample}/results/{sample}_rrna_{wildcards.mode}.fa; fi
        usearch --usearch_global {input.ssu} --db {params.db} --threads {threads} --strand both --id {params.min_id} --mincols {params.min_aln_len} --top_hit_only --maxaccepts 0 --maxrejects 0 --blast6out {output.tax}

        grep ">" {input.ssu} | cut -c2- > {output.id}
        rsync {input.ssu} {output.ssu}
        cat {output.id} | while read id; do
        contig=$(echo "$id" | cut -f3 -d":" -)
        if grep -wq $contig {input.links}; then bin=$(grep -w $contig {input.links} | cut -f2); else bin="{sample}.unbinned"; fi
        sed -i "s/${{id}}/${{bin}}:${{id}}/g" {output.ssu}; done
        sed -i "s/::/:/g" {output.ssu}

        if grep -q "rRNA-{wildcards.mode}," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/rRNA-{wildcards.mode},/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "rRNA-{wildcards.mode},{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "usearch" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "usearch " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Taxonomy_rrna_aggregate:
    conda: config["env_11"]
    input:
        rrna_prok=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_prok.tsv"),
        rrna_euk=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_euk.tsv"),
    output:
        rrna_contigs="{loc}/{sample}/tmp/taxa/rrna/rrna_contigs.tsv",
        rrna_bins="{loc}/{sample}/tmp/taxa/rrna/rrna_bins.tsv",
    params:
        rrna_pattern_prok=config["rrna_pattern_prok"],
        rrna_pattern_euk=config["rrna_pattern_euk"],
        rrna_aln_len=config["rrna_aln_len_warn"],
        rrna_tophit=config["rrna_tophit_warn"],
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_taxonomy_aggregate-rrna.tsv"
    shell:
        """
        R --no-echo --silent --args << 'aggregate' > {loc}/{sample}/tmp/taxa/rrna/aggregate.log 2>&1
        options(scipen=999)
        library(dplyr)
        library(stringi)
        library(stringr)

        # Functions
        load_rrna <- function(df,name_tax,name_tophit,name_alnlen) {{
            df <- read.delim(df, sep="\t", header=F)
            df <- cbind(df, data.frame(do.call('rbind', strsplit(as.character(df$V1),':',fixed=TRUE))))
            df <- df[c("X3","V2","V3","V4")]
            colnames(df) <- c("contig",name_tax,name_tophit,name_alnlen)
            return (df) }}
        
        taxonomy_tophit <- function(df) {{
            df <- df[order(df[,4],decreasing=TRUE),]
            df <- df[order(df[,3],decreasing=TRUE),]
            df <- df[!duplicated(df[,1]),]
            return (df) }}
        
        taxonomy_tophit_bin <- function(df,asm) {{
            df <- merge(asm,df,by="contig")
            df <- df[!is.na(df$bin),]
            df <- df[,c(3,4,5,6)]
            df <- taxonomy_tophit(df)
            return (df) }}  
        
        taxonomy_qc <- function(df1,df2,pattern,ident,alnlen,note) {{
            df1$taxon <- str_extract(df1[,2],pattern)
            df1$id <- paste(df1[,1],df1$taxon,sep="_")
            df1 <- df1[!duplicated(df1$id),]
            df1 <- df1[duplicated(df1[,1]),]
            
            df2[,note] <- paste0(
                ifelse(df2[,1] %in% df1[,1], "Discordant multi-rRNA taxonomy. ", ""),
                ifelse(df2[,3] < ident, "Low rRNA identity. ", ""),
                ifelse(df2[,4] < alnlen, "Low rRNA alignment length. ", "") )
            df2[,note] <- trimws(df2[,note], which = "right")
            df2[,note] <- ifelse(df2[,note] == "", NA, df2[,note])
            return (df2) }}

        taxonomy_qc_bin <- function(df1,df2,pattern,ident,alnlen,note,asm) {{
            df1 <- merge(asm,df1,by="contig")
            df1 <- df1[!is.na(df1$bin),]
            df1 <- df1[,c(3,4,5,6)]
            df2 <- taxonomy_qc(df1,df2,pattern,ident,alnlen,note)
            return (df2) }}  
                
        # Load data
        assembly_info <- read.delim("{loc}/{sample}/tmp/filtering/assembly_info.tsv", sep="\t", header=F)
        assembly_info <- assembly_info[,c(1,4)]
        colnames(assembly_info) <- c("contig","status_circular")
        
        links <- read.delim("{loc}/{sample}/tmp/binning/contig_bin.tsv", sep="\t", header=F)
        colnames(links) <- c("contig","bin")
        contigs <- merge(assembly_info,links,by="contig",all=T)
        
        rrna_prok <- load_rrna("{input.rrna_prok}","rrna_prok_tax","rrna_prok_tophit","rrna_prok_alnlen")
        rrna_euk <- load_rrna("{input.rrna_euk}","rrna_euk_tax","rrna_euk_tophit","rrna_euk_alnlen")

        # Get top hit taxonomy 
        rrna_prok_con <- taxonomy_tophit(rrna_prok)
        rrna_euk_con <- taxonomy_tophit(rrna_euk)
        
        rrna_prok_bin <- taxonomy_tophit_bin(rrna_prok,contigs)
        rrna_euk_bin <- taxonomy_tophit_bin(rrna_euk,contigs)

        # Add warning notes
        rrna_prok_con_ <- taxonomy_qc(rrna_prok,rrna_prok_con,"{params.rrna_pattern_prok}",{params.rrna_tophit},{params.rrna_aln_len},"rrna_prok_note")
        rrna_euk_con_ <- taxonomy_qc(rrna_euk,rrna_euk_con,"{params.rrna_pattern_euk}",{params.rrna_tophit},{params.rrna_aln_len},"rrna_euk_note")
    
        rrna_prok_bin_ <- taxonomy_qc_bin(rrna_prok,rrna_prok_bin,"{params.rrna_pattern_prok}",{params.rrna_tophit},{params.rrna_aln_len},"rrna_prok_note",contigs)
        rrna_euk_bin_ <- taxonomy_qc_bin(rrna_euk,rrna_euk_bin,"{params.rrna_pattern_euk}",{params.rrna_tophit},{params.rrna_aln_len},"rrna_euk_note",contigs)

        # Aggregate dataframes
        rrna_contigs <- merge(contigs,rrna_prok_con_,by="contig",all=T)
        rrna_contigs <- merge(rrna_contigs,rrna_euk_con_,by="contig",all=T)
        write.table(rrna_contigs,"{output.rrna_contigs}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")

        rrna_bins <- merge(rrna_prok_bin_,rrna_euk_bin_, all=T)
        write.table(rrna_bins,"{output.rrna_bins}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        """

rule Taxonomy_aggregate:
    conda: config["env_11"]
    input:
        rrna_contigs=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_contigs.tsv"),
        rrna_bins=os.path.join(loc, sample, "tmp/taxa/rrna/rrna_bins.tsv"),
        metabuli=os.path.join(loc, sample, "tmp/taxa/metabuli/metabuli_c.tsv"),
        gtdb_prok=os.path.join(loc, sample, "tmp/taxa/gtdb/gtdb.tsv") if config["mags_type"] != "euk" else [],
    output:
        contigs=os.path.join(loc, sample, "tmp/taxa/contigs_taxonomy.tsv"),
    params:
        type=config["mags_type"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_taxonomy_aggregate.tsv")
    shell:
        """
        R --no-echo --silent --args << 'aggregate' > {loc}/{sample}/tmp/taxa/aggregate.log 2>&1
        options(scipen=999)
        type <- "{params.type}"
        library(dplyr)
        library(stringr)

        # Aggregate contig dataframes
        rrna_contigs <- read.delim("{input.rrna_contigs}", sep="\t", header=T)
        metabuli <- read.delim("{input.metabuli}", sep="\t", header=T)
        colnames(metabuli) <- c("contig","metabuli_tax")

        contigs <- read.delim("{loc}/{sample}/tmp/binning/mapping/cov_all.tsv", sep="\t", header=T)
        contigs <- contigs[,c(1,2,3)]
        colnames(contigs) <- c("contig","len_bp","cov")
        contigs <- merge(contigs,rrna_contigs,by="contig",all=F)
        contigs <- merge(contigs,metabuli,by="contig",all=F)
        write.table(contigs,"{output.contigs}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")

        # Agregate bins dataframes
        rrna_bins <- read.delim("{input.rrna_bins}", sep="\t", header=T)  

        if (type != "euk") {{
            gtdb <- read.delim("{input.gtdb_prok}", sep="\t", header=T)
            gtdb <- gtdb[,c(1,2,8,11,12,17,19,20)]
            colnames(gtdb) <- c("bin","gtdb_tax","gtdb_ref","gtdb_ani","gtdb_af","gtdb_msa","gtdb_red","gtdb_warning") 
        
            bins_prok <- merge(gtdb, rrna_bins, by="bin", all=TRUE)
            bins_prok <- bins_prok[!grepl("bin.e", bins_prok$bin, fixed=TRUE),]
            bins_prok[,c(13:16)] <- NULL
            write.table(bins_prok,"{loc}/{sample}/tmp/taxa/bins_prok_taxonomy.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        }}

        if (type != "prok") {{
            bins_euk <- rrna_bins[grepl("bin.e", rrna_bins$bin, fixed=TRUE),]
            bins_euk <- bins_euk[,c(1,6:9)]
            write.table(bins_euk,"{loc}/{sample}/tmp/taxa/bins_euk_taxonomy.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        }}
        """
