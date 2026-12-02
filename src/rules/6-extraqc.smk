# DESCRIPTION: Snakemake rules for running additional bin QC (chimerism, microdiversity and extra quality checks) of the mmlong2 pipeline
# AUTHOR: Mantas Sereika (mase@bio.aau.dk)
# LICENSE: GNU General Public License

rule ExtraQC_gunc:
    conda: config["env_14"]
    input:
        expand("{loc}/{sample}/results/bins_prok/{bin}.fa",sample=sample,loc=loc,bin=get_bins_prok())
    output:
        raw=os.path.join(loc, sample, "tmp/extra_qc/gunc/gunc_raw.tsv"),
        trunc=os.path.join(loc, sample, "tmp/extra_qc/gunc.tsv")
    params:
        db=config["db_gunc"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_extraqc_gunc.tsv")
    resources: usage=100
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/extra_qc" ]; then mkdir {loc}/{sample}/tmp/extra_qc; fi
        if [ ! -d "{loc}/{sample}/tmp/extra_qc/tmp" ]; then mkdir {loc}/{sample}/tmp/extra_qc/tmp; fi
        if [ -d "{loc}/{sample}/tmp/extra_qc/gunc" ]; then rm -r {loc}/{sample}/tmp/extra_qc/gunc; fi

        mkdir {loc}/{sample}/tmp/extra_qc/gunc
        gunc run --db_file {params.db} --input_dir {loc}/{sample}/results/bins_prok --out_dir {loc}/{sample}/tmp/extra_qc/gunc --threads {threads} --temp_dir {loc}/{sample}/tmp/extra_qc/tmp --verbose
        mv {loc}/{sample}/tmp/extra_qc/gunc/*.tsv {output.raw}
        cut -f1,8,12,13 {output.raw} > {output.trunc}

        if grep -q "GUNC," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/GUNC,/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "GUNC,{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "gunc" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "gunc " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule ExtraQC_variants_prep:
    conda: config["env_15"]
    input:
        expand("{loc}/{sample}/results/bins_euk/{bin}.fa",sample=sample,loc=loc,bin=get_bins_euk()) if config["mags_type"] != "prok" else [],
        expand("{loc}/{sample}/results/bins_prok/{bin}.fa",sample=sample,loc=loc,bin=get_bins_prok()) if config["mags_type"] != "euk" else [],
    output:
        contigs=os.path.join(loc, sample, "tmp/extra_qc/variants/contigs.fasta"),
        list=os.path.join(loc, sample, "tmp/extra_qc/variants/contigs.txt"),
        ids=expand("{loc}/{sample}/tmp/extra_qc/variants/contigs_{split}.txt",sample=sample,loc=loc,split=[f"{i:02}" for i in range(1, get_splits(config["split_max"])+1)]),
    params:
        splits=get_splits(config["split_max"]),
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_extraqc_variants-prep.tsv")
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/extra_qc" ]; then mkdir {loc}/{sample}/tmp/extra_qc; fi
        if [ -d "{loc}/{sample}/tmp/extra_qc/variants" ]; then rm -r {loc}/{sample}/tmp/extra_qc/variants; fi
        mkdir {loc}/{sample}/tmp/extra_qc/variants
        
        cut -f1 {loc}/{sample}/tmp/binning/contig_bin.tsv > {output.list}
        split -n l/{params.splits} --numeric-suffixes=1 --additional-suffix=.txt -d {output.list} {loc}/{sample}/tmp/extra_qc/variants/contigs_
        
        cat {loc}/{sample}/results/bins_*/*.fa > {output.contigs}
        samtools faidx {output.contigs}
        """

rule ExtraQC_variants_call:
    conda: config["env_15"]
    input:
        "{loc}/{sample}/tmp/extra_qc/variants/contigs_{split}.txt",
    output:
        map="{loc}/{sample}/tmp/extra_qc/variants/contigs_{split}.bam",
        var="{loc}/{sample}/tmp/extra_qc/variants/contigs_{split}.vcf",
    params:
        map=get_mapping(mode),
        min_cov=config["min_cov"],
        min_mapq=config["min_mapq"],
        min_frac=config["min_frac"],
        min_count=config["min_count"],
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_extraqc_variants-{split}.tsv"
    resources: usage=config["longshot_usage"]
    threads: proc_sub
    shell:
        """
        samtools view --threads $(({threads} / 2)) -bh {loc}/{sample}/tmp/binning/mapping/1-{params.map}.bam $(cat {input}) | samtools sort --threads $(({threads} / 2)) --write-index -o {output.map}##idx##{output.map}.bai
        longshot --bam {output.map} --ref {loc}/{sample}/tmp/extra_qc/variants/contigs.fasta --out {output.var} -n --min_cov {params.min_cov} --min_mapq {params.min_mapq} --min_alt_frac {params.min_frac} --min_alt_count {params.min_count}
        """

rule ExtraQC_variants_sum:
    conda: config["env_15"]
    input:
        expand("{loc}/{sample}/tmp/extra_qc/variants/contigs_{split}.vcf",sample=sample,loc=loc,split=[f"{i:02}" for i in range(1, get_splits(config["split_max"])+1)]),
    output:
        var_sort=os.path.join(loc, sample, "tmp/extra_qc/variants/variants_sorted.vcf"),
        var_sum=os.path.join(loc, sample, "tmp/extra_qc/variants/variants.tsv"),
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_extraqc_variants-sum.tsv")
    threads: proc
    shell:
        """
        grep -hv '^#' {input} | awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k2,2n"}}' > {output.var_sort} || true
        awk -F "\t" '{{ if ($7 == "PASS") {{print $1}} }}' {output.var_sort} | uniq -c - | awk '{{$1=$1;print}}' | awk -F" " '{{print $2,$1}}' OFS='\t' > {output.var_sum}
        if ! grep -q "longshot" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "longshot " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule ExtraQC_busco_bins:
    conda: config["env_15"]
    input:
        bin="{loc}/{sample}/results/bins_euk/{bin}.fa",
    output:
        "{loc}/{sample}/tmp/extra_qc/busco/BUSCO_{bin}.fa/{bin}.csv"
    params:
        db=config["db_busco"],
        prot=config["busco_prot"],
        lineage=config["busco_lineage"],
        bin="{bin}"
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_extraqc_busco-{bin}.tsv"
    resources: usage=config["busco_usage"]
    threads: proc_sub
    shell:
        """
        if [ -d "{loc}/{sample}/tmp/extra_qc/busco/BUSCO_{params.bin}.fa" ]; then rm -r {loc}/{sample}/tmp/extra_qc/busco/BUSCO_{params.bin}.fa; fi
        busco -i {input.bin} --out_path {loc}/{sample}/tmp/extra_qc/busco -l {params.lineage} --cpu {threads} -m genome --{params.prot} --skip_bbtools --opt-out-run-stats --download_path {params.db} --offline 
        jq -r '.results["Complete percentage"],.results["Single copy percentage"],.results["Multi copy percentage"],.results["Fragmented percentage"],.results["n_markers"]' {loc}/{sample}/tmp/extra_qc/busco/BUSCO_{params.bin}.fa/short_summary.*.json | paste -sd "," | sed 's/^/{params.bin},/' > {output}
        """

rule ExtraQC_busco_sum:
    conda: config["env_15"]
    input:
        expand("{loc}/{sample}/tmp/extra_qc/busco/BUSCO_{bin}.fa/{bin}.csv",sample=sample,loc=loc,bin=get_bins_euk())
    output:
        df=os.path.join(loc, sample, "tmp/extra_qc/busco_stats.csv")
    params:
        db=config["db_busco"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_extraqc_busco-sum.tsv")
    threads: proc
    shell:
        """
        echo "bin,busco_complete,busco_single,busco_multi,busco_fragmented,busco_n" > {output}
        cat {input} >> {output}

        if grep -q "BUSCO," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/BUSCO,/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "BUSCO,{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "busco" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "busco " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi  
        """

rule ExtraQC_aggregate:
    conda: config["env_11"]
    input:
        variants=os.path.join(loc, sample, "tmp/extra_qc/variants/variants.tsv"),
        links=os.path.join(loc, sample, "tmp/binning/contig_bin.tsv"),
        gunc=os.path.join(loc, sample, "tmp/extra_qc/gunc.tsv") if config["mags_type"] != "euk" else [],
        busco=os.path.join(loc, sample, "tmp/extra_qc/busco_stats.csv") if config["mags_type"] != "prok" else [],
    output:
        contigs=os.path.join(loc, sample, "tmp/extra_qc/contigs_extraqc.tsv"),
    params:
        type=config["mags_type"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_extraqc_aggregate.tsv")
    shell:
        """
        R --no-echo --silent --args << 'df' > /dev/null 2>&1
        options(scipen=999)
        type <- "{params.type}"
        
        # Contig-level stats
        variants <- if (file.info("{input.variants}")$size > 0) {{ read.delim("{input.variants}", sep="\t", header=F) 
        }} else {{ data.frame(V1 = character(), V2 = numeric()) }}

        colnames(variants) <- c("contig","var_n")
        write.table(variants,"{output.contigs}", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        
        # Bin-level stats
        links <- read.delim("{input.links}", sep="\t", header=F)
        colnames(links) <- c("contig","bin")

        variants <- merge(variants,links,by="contig",all=TRUE)
        variants$var_n[is.na(variants$var_n)] <- 0

        bins <- aggregate(variants$var_n, by=list(variants$bin), FUN=sum)
        colnames(bins) <- c("bin", "var_n")
        
        if (type != "euk") {{
            gunc <- read.delim("{input.gunc}", sep="\t", header=T)
            colnames(gunc) <- c("bin", "gunc_css", "gunc_rrs", "gunc_pass")
        
            bins_prok <- merge(gunc,bins,by="bin")
            write.table(bins_prok,"{loc}/{sample}/tmp/extra_qc/bins_prok_extraqc.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep="\t")
        }}

        if (type != "prok") {{
            busco <- read.delim("{input.busco}", sep=",", header=T)        
            bins_euk <- merge(busco,bins,by="bin")
            write.table(bins_euk,"{loc}/{sample}/tmp/extra_qc/bins_euk_extraqc.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep="\t")
        }}
        """
