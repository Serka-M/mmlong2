# DESCRIPTION: Snakemake rules for acquiring and aggregating miscellaneous statistics
# AUTHOR: Mantas Sereika (mase@bio.aau.dk)
# LICENSE: GNU General Public License

rule Stats_seq:
    conda: config["env_14"]
    input:
        reads={fastq},
        contigs=os.path.join(loc, sample, "results", f"{sample}_assembly.fasta"),
    output:
        reads=os.path.join(loc, sample, "tmp/stats/reads.txt"),
        contigs=os.path.join(loc, sample, "tmp/stats/contigs.txt"),
        gc=os.path.join(loc, sample, "tmp/stats/gc.tsv")
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_stats_seq.tsv")
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/stats" ]; then mkdir {loc}/{sample}/tmp/stats; fi
        seqkit fx2tab -n --gc {loc}/{sample}/results/{sample}_assembly.fasta > {output.gc}
        nanoq -i {input.contigs} -s -t {threads} --report {output.contigs}
        nanoq -i {input.reads} -s -t {threads} --report {output.reads}
        if ! grep -q "nanoq" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "nanoq " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Stats_map:
    conda: config["env_14"]
    input:
        expand("{loc}/{sample}/tmp/binning/mapping/1-{map}.bam",sample=sample,loc=loc,map=get_mapping(mode))
    output:
        innit=os.path.join(loc, sample, "tmp/stats/map.tsv"),
        filt=os.path.join(loc, sample, "tmp/stats/map_filt.tsv"),
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_stats_map.tsv")
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/stats" ]; then mkdir {loc}/{sample}/tmp/stats; fi
        cramino --threads {threads} {input} > {output.innit}
        awk 'BEGIN {{FS = "\t"}} {{col1[NR] = $1; col2[NR] = $2}} END {{print col1[6] "\t" col1[5] "\t" col1[13] "\t" col1[14]; print col2[6] "\t" col2[5] "\t" col2[13] "\t" col2[14];}}' {output.innit} > {output.filt}
        if ! grep -q "cramino" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "cramino " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Stats_aggregate:
    conda: config["env_11"]
    input:
        reads=os.path.join(loc, sample, "tmp/stats/reads.txt"),
        contigs=os.path.join(loc, sample, "tmp/stats/contigs.txt"),
        gc=os.path.join(loc, sample, "tmp/stats/gc.tsv"),
        map=os.path.join(loc, sample, "tmp/stats/map_filt.tsv"),
    output:
        contigs=os.path.join(loc, sample, "tmp/stats/contigs_stats.tsv"),
        gen=os.path.join(loc, sample, "tmp/stats/gen_stats.tsv")
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_stats_aggregate.tsv")
    shell:
        """
        R --no-echo --silent --args << 'df' > /dev/null 2>&1
        options(scipen=999)

        # Sample-level stats
        reads=read.delim("{input.reads}", sep=" ", header=F)
        colnames(reads) <- c("reads_n", "reads_yield_bp", "reads_n50_bp","reads_len_max_bp","reads_len_min_bp", "reads_mean_len_bp","reads_median_len_bp","reads_mean_q","reads_median_q")
        
        contigs_gen=read.delim("{input.contigs}", sep=" ", header=F)
        colnames(contigs_gen) <- c("contigs_n", "contigs_yield_bp", "contigs_n50_bp","contigs_len_max_bp","contigs_len_min_bp", "contigs_mean_len_bp","contigs_median_len_bp","del1","del2")   
        contigs_gen$del1 <- NULL
        contigs_gen$del2 <- NULL
        
        map=read.delim("{input.map}", sep="\t", header=T)
        colnames(map) <- c("mean_cov","map_yield_gbp", "map_ident_median", "map_ident_mean")
        
        gen <- cbind(reads,contigs_gen,map)
        write.table(gen,"{output.gen}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        
        # Contig-level stats
        contigs=read.delim("{input.gc}", sep="\t", header=F)
        colnames(contigs) <- c("contig", "gc")
        write.table(contigs,"{output.contigs}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        """

rule Cleanup:
    conda: config["env_11"]
    input:
        gen_stats=os.path.join(loc, sample, "tmp/stats/gen_stats.tsv"),
        contigs_taxonomy=os.path.join(loc, sample, "tmp/taxa/contigs_taxonomy.tsv"),
        contigs_extraqc=os.path.join(loc, sample, "tmp/extra_qc/contigs_extraqc.tsv"),
        bins_annotation=os.path.join(loc, sample, "tmp/annotation/annotation.done"),
    output:
        os.path.join(loc, sample, "tmp/logs/cleanup_proc.txt")
    params:
        cleanup=config["cleanup_status"],
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_cleanup_proc.tsv")
    threads: proc
    shell:
        """
        if [ "{params.cleanup}" == "TRUE" ]; then

        size_pre=$(du -sb {loc}/{sample}/tmp | awk '{{printf "%.1f", $1/1024/1024/1024}}')
        files_pre=$(find {loc}/{sample}/tmp -type f -printf '.' | wc -c)
        echo "Status before cleanup (bin processing): $files_pre files and $size_pre GB of storage" > {output}

        if [ -d "{loc}/{sample}/tmp/extra_qc/tmp" ]; then rm -r {loc}/{sample}/tmp/extra_qc/tmp; fi
        if [ -d "{loc}/{sample}/tmp/extra_qc/gunc/gene_calls" ]; then rm -r {loc}/{sample}/tmp/extra_qc/gunc/gene_calls; fi
        if [ -f "{loc}/{sample}/tmp/extra_qc/variants/contigs.fasta" ]; then pigz {loc}/{sample}/tmp/extra_qc/variants/contigs.fasta; fi
        if [ -f "{loc}/{sample}/tmp/extra_qc/variants/variants_sorted.vcf" ]; then pigz {loc}/{sample}/tmp/extra_qc/variants/*.vcf; fi
        if ls {loc}/{sample}/tmp/extra_qc/variants/*.bam >/dev/null 2>&1; then rm {loc}/{sample}/tmp/extra_qc/variants/*.bam*; fi

        if ls {loc}/{sample}/tmp/extra_qc/busco/*/tmp/*.faa >/dev/null 2>&1; then rm -r {loc}/{sample}/tmp/extra_qc/busco/*/tmp; fi
        if ls {loc}/{sample}/tmp/extra_qc/busco/*/run_*/metaeuk_output/*.faa >/dev/null 2>&1; then rm -r {loc}/{sample}/tmp/extra_qc/busco/*/run_*/metaeuk_output; fi
        if ls {loc}/{sample}/tmp/extra_qc/busco/*/run_*/hmmer_output/initial_run_results/*.out >/dev/null 2>&1; then rm -r {loc}/{sample}/tmp/extra_qc/busco/*/run_*/hmmer_output; fi
        if ls {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.fna >/dev/null 2>&1; then pigz {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.fna; fi
        if ls {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.faa >/dev/null 2>&1; then pigz {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.faa; fi
        if ls {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.gff >/dev/null 2>&1; then pigz {loc}/{sample}/tmp/extra_qc/busco/*/run_*/busco_sequences/*/*.gff; fi

        if [ -d "{loc}/{sample}/tmp/annotation/tmp" ]; then rm -r {loc}/{sample}/tmp/annotation/tmp; fi
        if [ -d "{loc}/{sample}/tmp/annotation/bins" ]; then rm -r {loc}/{sample}/tmp/annotation/bins; fi
        if ls {loc}/{sample}/tmp/taxa/rrna/*.fa >/dev/null 2>&1; then pigz {loc}/{sample}/tmp/taxa/rrna/*.fa; fi

        if [ -f "{loc}/{sample}/results/{sample}_bins_prok_annotation.tsv" ]; then rm {loc}/{sample}/results/{sample}_bins_prok_annotation.tsv; fi
        if [ -f "{loc}/{sample}/results/{sample}_bins_euk_annotation.tsv" ]; then rm {loc}/{sample}/results/{sample}_bins_euk_annotation.tsv; fi
        if [ -f "{loc}/{sample}/results/{sample}_contigs_taxonomy.tsv" ]; then rm {loc}/{sample}/results/{sample}_*_taxonomy.tsv; fi
        if [ -f "{loc}/{sample}/results/{sample}_contigs_extraqc.tsv" ]; then rm {loc}/{sample}/results/{sample}_*_extraqc.tsv; fi
        if [ -f "{loc}/{sample}/results/{sample}_contigs_stats.tsv" ]; then rm {loc}/{sample}/results/{sample}_*_stats.tsv; fi

        size_post=$(du -sb {loc}/{sample}/tmp | awk '{{printf "%.1f", $1/1024/1024/1024}}')
        files_post=$(find {loc}/{sample}/tmp -type f -printf '.' | wc -c)
        echo "Status after cleanup (bin processing): $files_post files and $size_post GB of storage" >> {output}

        else echo "Cleanup skipped for bin processing" > {output}; fi
        """

rule Summary_usage:
    conda: config["env_11"]
    input:
        clean=os.path.join(loc, sample, "tmp/logs/cleanup_proc.txt"),
    output:
        os.path.join(loc, sample, "tmp/logs/summary_mmlong2-proc.tsv"),
    params:
        cleanup=config["cleanup_status"],
    threads: proc
    shell:
        """
        head -n1 "$(ls {loc}/{sample}/tmp/logs/usage_*.tsv | head -n1)" | sed 's/^/stage\tstep\t/' > {output}.tmp
        for log in {loc}/{sample}/tmp/logs/usage_*.tsv; do
            name=$(basename $log)
            IFS=_ read _ stage step <<< "${{name%.tsv}}"
            sed 1d $log | sed "s/^/${{stage}}\t${{step}}\t/" >> {output}.tmp
        done

        awk 'BEGIN {{
        order["stage"]=1; order["assembly"]=2; order["polishing"]=3; order["curation"]=4; 
        order["filtering"]=5; order["singletons"]=6; order["coverage"]=7; order["binning"]=8;
        order["summary"]=9; order["stats"]=10; order["extraqc"]=11; order["taxonomy"]=12; 
        order["annotation"]=13; order["cleanup"]=14;
        }}{{
            key = ($1 in order) ? order[$1] : 9999
            print key "\t" $0
        }}' {output}.tmp | sort -k1,1n | cut -f2- \
        | awk -F'\t' 'BEGIN{{OFS="\t"}} NR==1{{$(NF+1)="wf_name"}} NR>1{{$(NF+1)="{sample}"}} 1' \
        | awk -F'\t' 'BEGIN{{OFS="\t"}} NR==1{{$(NF+1)="wf_read_mode"}} NR>1{{$(NF+1)="{mode}"}} 1' \
        | awk -F'\t' 'BEGIN{{OFS="\t"}} NR==1{{$(NF+1)="wf_bin_mode"}} NR>1{{$(NF+1)="{binmode}"}} 1' \
        | awk -F'\t' 'BEGIN{{OFS="\t"}} NR==1{{$(NF+1)="wf_v"}} NR>1{{$(NF+1)="{wf_v}"}} 1' \
        | awk -F'\t' -v d="$(date +'%Y-%m-%d')" 'BEGIN{{OFS="\t"}} NR==1{{$(NF+1)="wf_date"}} NR>1{{$(NF+1)=d}} 1' > {output}

        rm {output}.tmp

        if [ "{params.cleanup}" == "TRUE" ]; then
        rsync {output} {loc}/{sample}/tmp/logs/summary_mmlong2-proc_$(date +"%Y%m%d-%Hh%Mm%Ss").tsv 
        rm {loc}/{sample}/tmp/logs/usage_*.tsv
        cat {loc}/{sample}/tmp/logs/summary_mmlong2-lite.tsv <(tail -n +2 {output}) > {loc}/{sample}/results/{sample}_usage.tsv
        else rsync {output} {loc}/{sample}/results/{sample}_usage.tsv; fi
        """

rule Finalise:
    conda: config["env_11"]
    input:
        gen_stats=os.path.join(loc, sample, "tmp/stats/gen_stats.tsv"),
        contigs_stats=os.path.join(loc, sample, "tmp/stats/contigs_stats.tsv"),
        contigs_extraqc=os.path.join(loc, sample, "tmp/extra_qc/contigs_extraqc.tsv"),
        contigs_taxonomy=os.path.join(loc, sample, "tmp/taxa/contigs_taxonomy.tsv"),
        usage=os.path.join(loc, sample, "tmp/logs/summary_mmlong2-proc.tsv"),
        clean=os.path.join(loc, sample, "tmp/logs/cleanup_proc.txt"),
    output:
        dep=os.path.join(loc, sample, "results/dependencies.csv"),
        db=os.path.join(loc, sample, "results/databases.csv"),
        gen=os.path.join(loc, sample, "results", f"{sample}_general.tsv"),
        contigs=os.path.join(loc, sample, "results", f"{sample}_contigs.tsv"),
    params:
        type=config["mags_type"],
        cov_sd=config["cov_sd"],
        cov_cv=config["cov_cv"],
        cov_diff=config["cov_diff"],
    shell:
        """
        cat {loc}/{sample}/tmp/dep_mmlong2-lite.csv > {output.dep}
        tail -n+2 {loc}/{sample}/tmp/dep_mmlong2-proc.csv >> {output.dep}
        cat {loc}/{sample}/tmp/db_mmlong2-proc.csv > {output.db}

        R --no-echo --silent --args << 'df' > /dev/null 2>&1
        library(dplyr)
        options(scipen=999)
        type <- "{params.type}"

        add_metadata <- function(df) {{
            df$wf_name <- NULL
            df$wf_read_mode <- NULL
            df$wf_bin_mode <- NULL
            df$wf_v <- NULL
            df$wf_date <- NULL

            df$wf_name <- "{sample}"
            df$wf_read_mode <- "{mode}"
            df$wf_bin_mode <- "{binmode}" 
            df$wf_v <- "{wf_v}"
            df$wf_date <- Sys.Date()
            return (df) }} 

        cov_inspect <- function(contigs,bins) {{
            contigs <- contigs[!is.na(contigs$bin),]
  
            stats <- contigs %>% group_by(bin) %>%
                summarise(bin_len = sum(len_bp, na.rm=TRUE),
                mean_cov = sum(cov * len_bp, na.rm=TRUE) / sum(len_bp[!is.na(cov)]),
                sd_cov = sqrt(sum(len_bp * (cov - mean_cov)^2, na.rm=TRUE) / sum(len_bp[!is.na(cov)])),
                coeff_var = sd_cov / mean_cov * 100, .groups = "drop")
  
            stats <- merge(stats, bins[,c("bin","cov")], by="bin")
            stats$cov_diff <- ifelse(stats$mean_cov >= stats$cov, (stats$mean_cov/stats$cov-1)*100, (stats$cov/stats$mean_cov-1)*100)
  
            var_contig <- stats[stats$sd_cov >= {params.cov_sd} & stats$coeff_var >= {params.cov_cv},]
            var_bin <- stats[stats$cov_diff >= {params.cov_diff},]
  
            bins$cov_note <- paste0(
                ifelse(bins$bin %in% var_contig$bin, "Substantial contig coverage variation. ", ""),
                ifelse(bins$bin %in% var_bin$bin, "Discordant contig and bin coverage estimates. ", "") )
            bins$cov_note <- trimws(bins$cov_note, which = "right")
            bins$cov_note <- ifelse(bins$cov_note == "", NA, bins$cov_note)
            return (bins) }}  
        
        # Load data
        gen <- read.delim("{input.gen_stats}", sep="\t", header=T)
        quast <- read.delim("{loc}/{sample}/tmp/binning/quast.tsv", sep="\t", header=T)
        coverm <- read.delim("{loc}/{sample}/tmp/binning/bin_cov.tsv", sep="\t", header=T)
        coverm_r <- read.delim("{loc}/{sample}/tmp/binning/bin_abund.tsv", sep="\t", header=T)
        contigs <- read.delim("{input.contigs_taxonomy}", sep="\t", header=T)
        contigs_qc <- read.delim("{input.contigs_extraqc}", sep="\t", header=T)
        contigs_stats <- read.delim("{input.contigs_stats}", sep="\t", header=T)

        if (type != "euk") {{
            bins_prok <- read.delim("{loc}/{sample}/tmp/binning/bins_mmlong2-lite.tsv", sep="\t", header=T)
            bins_prok_tax <- read.delim("{loc}/{sample}/tmp/taxa/bins_prok_taxonomy.tsv", sep="\t", header=T)
            bins_prok_annot <- read.delim("{loc}/{sample}/tmp/annotation/bins_prok_annotation.tsv", sep="\t", header=T)
            bins_prok_qc <- read.delim("{loc}/{sample}/tmp/extra_qc/bins_prok_extraqc.tsv", sep="\t", header=T)
        }}

        if (type != "prok") {{
            bins_euk <- read.delim("{loc}/{sample}/tmp/binning/bins_euk_mmlong2-lite.tsv", sep="\t", header=T)
            bins_euk_tax <- read.delim("{loc}/{sample}/tmp/taxa/bins_euk_taxonomy.tsv", sep="\t", header=T)
            bins_euk_annot <- read.delim("{loc}/{sample}/tmp/annotation/bins_euk_annotation.tsv", sep="\t", header=T)
            bins_euk_qc <- read.delim("{loc}/{sample}/tmp/extra_qc/bins_euk_extraqc.tsv", sep="\t", header=T)
        }}

        # Combine contig data
        contigs <- merge(contigs,contigs_stats,by="contig")
        contigs <- merge(contigs,contigs_qc,by="contig", all=TRUE)
        contigs$var_n[is.na(contigs$var_n)] <- 0
        contigs$var_perc <- round((as.numeric(contigs$var_n)/as.numeric(contigs$len_bp))*100,3)
        contigs <- add_metadata(contigs)
        write.table(contigs, "{output.contigs}", quote=F, row.names=FALSE, col.names=TRUE, sep="\t")

        # Combine eukaryote bin data
        if (type != "prok") {{
            bins_euk <- cov_inspect(contigs, bins_euk)
            bins_euk <- merge(bins_euk, bins_euk_qc, by="bin")
            bins_euk$var_perc <- round((as.numeric(bins_euk$var_n)/as.numeric(bins_euk$genome_size))*100,3)
            bins_euk <- merge(bins_euk, bins_euk_annot, by="bin")

            bins_euk$bin_status <- ifelse(bins_euk$completeness_eukcc >= 90 & bins_euk$contamination_eukcc <= 5, "HQ",
			    ifelse(bins_euk$completeness_eukcc >= 50 & bins_euk$contamination_eukcc <= 10, "MQ",
			    ifelse(bins_euk$completeness_eukcc <= 50 & bins_euk$contamination_eukcc <= 10, "LQ", "Contaminated")))

            bins_euk <- merge(bins_euk,bins_euk_tax, by="bin", all=TRUE)
            bins_euk <- add_metadata(bins_euk)
            write.table(bins_euk, "{loc}/{sample}/results/{sample}_bins_euk.tsv", quote=F, row.names=FALSE, col.names=TRUE, sep="\t")
        }}

        # Combine prokaryote bin data
        if (type != "euk") {{
            bins_prok <- cov_inspect(contigs, bins_prok)
            bins_prok <- merge(bins_prok, bins_prok_annot, by="bin")
            bins_prok$bakta_cds_dens <- round(bins_prok$bakta_cds_dens/100,3)

            bins_prok$bin_status <- ifelse((bins_prok$completeness_checkm2 >= 90 & bins_prok$contamination_checkm2 <= 5 &
			    (bins_prok$bakta_trna_uniq >= 18 | bins_prok$custom_trna_uniq >= 18) &
			    (bins_prok$bakta_5s >= 1 | bins_prok$barrnap_5s >= 1) &
			    (bins_prok$bakta_16s >= 1 | bins_prok$barrnap_16s >= 1) &
			    (bins_prok$bakta_23s >= 1 | bins_prok$barrnap_23s >= 1)), "HQ",
			    ifelse(bins_prok$completeness_checkm2 >= 50 & bins_prok$contamination_checkm2 <= 10, "MQ",
			    ifelse(bins_prok$completeness_checkm2 <= 50 & bins_prok$contamination_checkm2 <= 10, "LQ", "Contaminated")))
        
            bins_prok$cbin_status <- ifelse(grepl("bin.c",bins_prok$bin),"Y","N")
            bins_prok <- merge(bins_prok,bins_prok_qc , by="bin")
            bins_prok$var_perc <- round((as.numeric(bins_prok$var_n)/as.numeric(bins_prok$genome_size))*100,3)
            bins_prok <- merge(bins_prok,bins_prok_tax, by="bin")            
            bins_prok <- add_metadata(bins_prok)
            write.table(bins_prok, "{loc}/{sample}/results/{sample}_bins_prok.tsv", quote=F, row.names=FALSE, col.names=TRUE, sep="\t")
        }}

        # Make general dataframe
        gen$contigs_circ <- nrow(contigs[(contigs$status_circular == "Y"), ])

        if (type != "euk") {{
            gen$bins_prok_all <- nrow(bins_prok)
            gen$bins_prok_circ <- nrow(bins_prok[(bins_prok$cbin_status == "Y"), ])
            gen$bins_prok_hq <- nrow(bins_prok[(bins_prok$bin_status == "HQ"), ])
            gen$bins_prok_mq <- nrow(bins_prok[(bins_prok$bin_status == "MQ"), ])
        }} else {{
            gen$bins_prok_all <- 0
            gen$bins_prok_circ <- 0
            gen$bins_prok_hq <- 0
            gen$bins_prok_mq <- 0

        }}

        if (type != "prok") {{
            gen$bins_euk_all <- nrow(bins_euk)
            gen$bins_euk_hq <- nrow(bins_euk[(bins_euk$bin_status == "HQ"), ])
            gen$bins_euk_mq <- nrow(bins_euk[(bins_euk$bin_status == "MQ"), ])
        }} else {{
            gen$bins_euk_all <- 0
            gen$bins_euk_hq <- 0
            gen$bins_euk_mq <- 0
        }}
        
        gen$bin_cov_median <- median(coverm[,2])
        gen$yield_assembled <- round(gen$map_yield_gbp*10**9/gen$reads_yield_bp*100,3)
        gen$yield_binned <- round(gen$yield_assembled*sum(coverm_r[coverm_r[[1]] != "unmapped", 2])/100,3)
        gen$assembly_binned <- round(sum(quast[[4]])/gen$contigs_yield_bp*100,3)
        gen[,"map_yield_gbp"] <- NULL
        gen <- add_metadata(gen)
        write.table(gen, "{output.gen}", quote=F, row.names=FALSE, col.names=TRUE, sep="\t")
        """
