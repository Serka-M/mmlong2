# DESCRIPTION: Snakemake rules for running the bin annotation sections of the mmlong2 pipeline
# AUTHOR: Mantas Sereika (mase@bio.aau.dk)
# LICENSE: GNU General Public License

rule Annotation_bins_prok:
    conda: config["env_13"]
    input:
        bin="{loc}/{sample}/results/bins_prok/{bin}.fa",
        barrnap_prok=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_prok.csv") if config["mags_type"] != "euk" else [],
        barrnap_euk=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_euk.csv") if config["mags_type"] != "prok" else [],
    output:
        "{loc}/{sample}/tmp/annotation/bins/{bin}/{bin}.tsv"
    params:
        plot=config["bakta_plot"],
        db=config["db_bakta"],
        extra=get_bakta_params(config["bakta_extra"]),
        bin="{bin}"
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_annotation_bakta-{bin}.tsv"
    resources: usage=config["bakta_usage"]
    threads: proc_sub
    shell:
        """
        if [ -d "{loc}/{sample}/tmp/annotation/bins/{params.bin}" ]; then rm -r {loc}/{sample}/tmp/annotation/bins/{params.bin}; fi
        export TMPDIR={loc}/{sample}/tmp/annotation/tmp
        bakta --db {params.db} --prefix {params.bin} --output {loc}/{sample}/tmp/annotation/bins/{params.bin} --keep-contig-headers --tmp-dir {loc}/{sample}/tmp/annotation/tmp --threads {threads} {input.bin} --meta --force --skip-plot {params.extra}
        if [ "{params.plot}" == "TRUE" ]; then bakta_plot --prefix {params.bin} --output {loc}/{sample}/tmp/annotation/bins/{params.bin} --force {loc}/{sample}/tmp/annotation/bins/{params.bin}/{params.bin}.json; fi
        """

rule Annotation_bins_prok_sum:
    conda: config["env_13"]
    input:
        expand("{loc}/{sample}/tmp/annotation/bins/{bin}/{bin}.tsv",sample=sample,loc=loc,bin=get_bins_prok())
    output:
        df=os.path.join(loc, sample, "tmp/annotation/bakta_stats.csv")
    params:
        db=config["db_bakta"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_annotation_bakta-sum.tsv")
    threads: proc
    shell:
        """
        echo "bin,bakta_cds_all,bakta_cds_hyp,bakta_cds_dens,bakta_trna_all,bakta_trna_uniq,bakta_16s,bakta_23s,bakta_5s" > {output.df}
        for file in {loc}/{sample}/tmp/annotation/bins/*; do
        name=$(basename $file )
        CDS_all=$(awk -F "\t" '{{ if ($2 == "cds") {{print $2}} }}' $file/${{name}}.tsv | grep -c "cds" -) || true
        CDS_hyp=$(awk -F "\t" '{{ if ($2 == "cds") {{print $8}} }}' $file/${{name}}.tsv | grep -c "hypothetical protein" -) || true
        CDS_dens=$(grep "coding density:" $file/${{name}}.txt | cut -f3 -d" ") || true
        tRNA_all=$(awk -F "\t" '{{ if ($2 == "tRNA") {{print $7}} }}' $file/${{name}}.tsv | grep -c "trn" -) || true
        tRNA_uniq=$(awk -F "\t" '{{ if ($2 == "tRNA") {{print $7}} }}' $file/${{name}}.tsv | sort -u - | grep -c "trn" -) || true
        rRNA_16S=$(awk -F "\t" '{{ if ($7 == "rrs") {{print $2}} }}' $file/${{name}}.tsv | grep -c "rRNA" -) || true
        rRNA_23S=$(awk -F "\t" '{{ if ($7 == "rrl") {{print $2}} }}' $file/${{name}}.tsv | grep -c "rRNA" -) || true
        rRNA_5S=$(awk -F "\t" '{{ if ($7 == "rrf") {{print $2}} }}' $file/${{name}}.tsv | grep -c "rRNA" -) || true
        echo "$name,$CDS_all,$CDS_hyp,$CDS_dens,$tRNA_all,$tRNA_uniq,$rRNA_16S,$rRNA_23S,$rRNA_5S" >> {output.df}; done

        if [ -d "{loc}/{sample}/results/bakta" ]; then rm -r "{loc}/{sample}/results/bakta"; fi
        mkdir {loc}/{sample}/results/bakta
        rsync -r {loc}/{sample}/tmp/annotation/bins/* {loc}/{sample}/results/bakta/.

        if grep -q "Bakta," {loc}/{sample}/tmp/db_mmlong2-proc.csv; then sed -i '/Bakta,/d' {loc}/{sample}/tmp/db_mmlong2-proc.csv; fi
        echo "Bakta,{params.db}" >> {loc}/{sample}/tmp/db_mmlong2-proc.csv
        if ! grep -q "bakta" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "bakta " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi  
        """

rule Annotation_trna:
    conda: config["env_13"]
    input:
        bin="{loc}/{sample}/results/bins_{mode}/{bin}.fa",
        barrnap_prok=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_prok.csv") if config["mags_type"] != "euk" else [],
        barrnap_euk=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_euk.csv") if config["mags_type"] != "prok" else [],
    output:
        "{loc}/{sample}/tmp/annotation/trna/trna_{mode}_{bin}.txt"
    params:
        db=lambda wildcards: config["db_trnascan_prok"] if wildcards.mode == "prok" else config["db_trnascan_euk"],
        bin="{bin}"
    benchmark:
        "{loc}/{sample}/tmp/logs/usage_annotation_trnascan-{mode}-{bin}.tsv"
    wildcard_constraints: mode="prok|euk"
    resources: usage=config["trnascan_usage"]
    threads: proc_sub
    shell:
        """
        if [ -f "{loc}/{sample}/tmp/annotation/trna/trna_{wildcards.mode}_{params.bin}.txt" ]; then rm {loc}/{sample}/tmp/annotation/trna/trna_{wildcards.mode}_{params.bin}.txt; fi
        if [ -f "{loc}/{sample}/tmp/annotation/trna/stats_{wildcards.mode}_{params.bin}.txt" ]; then rm {loc}/{sample}/tmp/annotation/trna/stats_{wildcards.mode}_{params.bin}.txt; fi
        tRNAscan-SE -{params.db} -o {loc}/{sample}/tmp/annotation/trna/trna_{wildcards.mode}_{params.bin}.txt -m {loc}/{sample}/tmp/annotation/trna/stats_{wildcards.mode}_{params.bin}.txt -d {input.bin} --thread {threads}
        sed -i -e '1,3'd -e "s/$/\t{params.bin}/g" {loc}/{sample}/tmp/annotation/trna/trna_{wildcards.mode}_{params.bin}.txt
        """

rule Annotation_trna_sum:
    conda: config["env_13"]
    input:
        lambda wildcards: expand("{loc}/{sample}/tmp/annotation/trna/trna_{mode}_{bin}.txt", sample=sample, loc=loc, mode=wildcards.mode, bin=get_bins_prok()) if wildcards.mode != "euk" else [],
        lambda wildcards: expand("{loc}/{sample}/tmp/annotation/trna/trna_{mode}_{bin}.txt", sample=sample, loc=loc, mode=wildcards.mode, bin=get_bins_euk()) if wildcards.mode != "prok" else [],
    output:
        df=os.path.join(loc, sample, "tmp/annotation/trna_stats_{mode}.csv")
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_annotation_trnascan-{mode}-sum.tsv")
    threads: proc
    shell:
        """
        cat {loc}/{sample}/tmp/annotation/trna/trna_{wildcards.mode}_*.txt | cut -f11,5 | sed 's/\t/,/g' | sed '/Undet/d' | sed '/Sup/d' > {loc}/{sample}/tmp/annotation/trna/stats_{wildcards.mode}.csv
        awk -F $',' ' {{ t = $1; $1 = $2; $2 = t; print; }} ' OFS=$',' {loc}/{sample}/tmp/annotation/trna/stats_{wildcards.mode}.csv > {loc}/{sample}/tmp/annotation/trna/stats_inv_{wildcards.mode}.csv
        echo "bin,custom_trna_uniq" > {output.df}
        sort -u < {loc}/{sample}/tmp/annotation/trna/stats_inv_{wildcards.mode}.csv | cut -d, -f1 | uniq -c | awk -vOFS=, '{{ print $2,$1 }}' >> {output.df}
        if ! grep -q "trnascan-se" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "trnascan-se " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi  
        """

rule Annotation_rrna:
    conda: config["env_14"]
    input:
        lambda wildcards: expand("{loc}/{sample}/results/bins_prok/{bin}.fa", sample=sample, loc=loc, bin=get_bins_prok()) if wildcards.mode != "euk" else [],
        lambda wildcards: expand("{loc}/{sample}/results/bins_euk/{bin}.fa", sample=sample, loc=loc, bin=get_bins_euk()) if wildcards.mode != "prok" else [],
    output:
        df=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_{mode}.csv")
    params:
        bins=lambda wildcards: "prok" if wildcards.mode == "prok" else "euk",
        db=lambda wildcards: config["barrnap_arc"] if wildcards.mode == "prok" else config["barrnap_euk"],
        rrna1=lambda wildcards: config["rrna1_prok"] if wildcards.mode == "prok" else config["rrna1_euk"],
        rrna2=lambda wildcards: config["rrna2_prok"] if wildcards.mode == "prok" else config["rrna2_euk"],
        rrna3=lambda wildcards: config["rrna3_prok"] if wildcards.mode == "prok" else config["rrna3_euk"],
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_annotation_barrnap-{mode}.tsv")
    threads: proc
    shell:
        """
        if [ ! -d "{loc}/{sample}/tmp/annotation" ]; then mkdir {loc}/{sample}/tmp/annotation; fi
        if [ ! -d "{loc}/{sample}/tmp/annotation/tmp" ]; then mkdir {loc}/{sample}/tmp/annotation/tmp; fi
        if [ -d "{loc}/{sample}/tmp/annotation/trna" ]; then rm -r {loc}/{sample}/tmp/annotation/trna; fi
        if [ -d "{loc}/{sample}/tmp/annotation/bins" ]; then rm -r {loc}/{sample}/tmp/annotation/bins; fi
        mkdir {loc}/{sample}/tmp/annotation/trna
        mkdir {loc}/{sample}/tmp/annotation/bins
        
        function rrna_stats {{
        FILE=$1
        FILE_NAME=${{FILE##*/}}
        FILE_NAME=${{FILE_NAME%%.*}}
        BIN=$(basename $FILE | sed "s/.fa//")
        S=`barrnap --threads {threads} --kingdom {params.db} --quiet $FILE |\
        awk -F "=" -v bin=$BIN '
        NR == FNR {{a[$1]=0; next}}
        /^[^#]/{{gsub(/ .*/, "", $3); a[$3]++}}
        END{{OFS = ","; print bin, a["{params.rrna1}S"], a["{params.rrna2}S"], a["{params.rrna3}S"]}}
        ' <(printf "%s\n" {params.rrna1}S {params.rrna2}S {params.rrna3}S) -` 
        echo "$S"; }}
        
        echo "bin, barrnap_{params.rrna1}s, barrnap_{params.rrna2}s, barrnap_{params.rrna3}s" > {output.df}
        find {loc}/{sample}/results/bins_{params.bins} -name "*.fa" | while read file; do rrna_stats "$file" >> {output.df}; done
        if ! grep -q "barrnap" {loc}/{sample}/tmp/dep_mmlong2-proc.csv; then conda list | grep -w "barrnap " | tr -s ' ' | awk '{{print $1","$2}}' >> {loc}/{sample}/tmp/dep_mmlong2-proc.csv; fi
        """

rule Annotation_aggregate:
    conda: config["env_11"]
    input:
        bakta=os.path.join(loc, sample, "tmp/annotation/bakta_stats.csv") if config["mags_type"] != "euk" else [],
        barrnap_prok=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_prok.csv") if config["mags_type"] != "euk" else [],
        trnascan_prok=os.path.join(loc, sample, "tmp/annotation/trna_stats_prok.csv") if config["mags_type"] != "euk" else [],
        barrnap_euk=os.path.join(loc, sample, "tmp/annotation/barrnap_stats_euk.csv") if config["mags_type"] != "prok" else [],
        trnascan_euk=os.path.join(loc, sample, "tmp/annotation/trna_stats_euk.csv") if config["mags_type"] != "prok" else [],
    output:
        touch(os.path.join(loc, sample, "tmp/annotation/annotation.done"))
    params:
        type=config["mags_type"]
    benchmark:
        os.path.join(loc, sample, "tmp/logs/usage_annotation_aggregate.tsv")
    shell:
        """
        R --no-echo --silent --args << 'df' > /dev/null 2>&1
        options(scipen=999)
        type <- "{params.type}"

        if (type != "euk") {{
            bakta=read.delim("{input.bakta}", sep=",", header=T)
            barrnap_prok=read.delim("{input.barrnap_prok}", sep=",", header=T)
            trnascan_prok=read.delim("{input.trnascan_prok}", sep=",", header=T)
            annot_prok=merge(merge(bakta,barrnap_prok,by="bin"),trnascan_prok,by="bin")
            write.table(annot_prok,"{loc}/{sample}/tmp/annotation/bins_prok_annotation.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        }}

        if (type != "prok") {{
            barrnap_euk=read.delim("{input.barrnap_euk}", sep=",", header=T)
            trnascan_euk=read.delim("{input.trnascan_euk}", sep=",", header=T)
            annot_euk=merge(barrnap_euk,trnascan_euk,by="bin") 
            write.table(annot_euk,"{loc}/{sample}/tmp/annotation/bins_euk_annotation.tsv", quote=F,row.names=FALSE, col.names=TRUE, sep = "\t")
        }}
        """
