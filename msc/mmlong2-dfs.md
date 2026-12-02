## Description of mmlong2 result dataframes

### Column names for <output_name>_general.tsv

| Category | Description |
| --- | --- |
| reads_n | Number of reads, reported by Nanoq |
| reads_yield_bp | Read yield, reported by Nanoq |
| reads_n50_bp | Read length N50 value, reported by Nanoq |
| reads_len_max_bp | Length of the longest read, reported by Nanoq |
| reads_len_min_bp | Length of the shortest read, reported by Nanoq |
| reads_mean_len_bp | Mean read length, reported by Nanoq |
| reads_median_len_bp | Median read length, reported by Nanoq |
| reads_mean_q | Mean read Phred quality score, reported by Nanoq |
| reads_median_q | Median read Phred quality score, reported by Nanoq |
| contigs_n | Number of assembled contigs, reported by Nanoq |
| contigs_yield_bp | Metagenome assembly size, reported by Nanoq |
| contigs_n50_bp | Contig length N50 value, reported by Nanoq |
| contigs_len_max_bp | Length of the longest contig, reported by Nanoq |
| contigs_len_min_bp | Length of the shortest contig, reported by Nanoq |
| contigs_mean_len_bp | Mean contig length, reported by Nanoq |
| contigs_median_len_bp | Median contig length, reported by Nanoq |
| mean_cov | Mean contig coverage, reported by Cramino |
| map_ident_median | Median read identity (%) to the assembled metagenome, reported by Cramino |
| map_ident_mean | Mean read identity (%) to the assembled metagenome, reported by Cramino |
| contigs_circ | Number of circular contigs, reported by the assembler |
| bins_prok_all | Total number of prokaryotic genome bins |
| bins_prok_circ | Number of circular prokaryotic genome bins |
| bins_prok_hq | Number of high-quality prokaryotic genome bins |
| bins_prok_mq | Number of medium-quality prokaryotic genome bins |
| bins_euk_all | Total number of eukaryotic genome bins |
| bins_euk_hq | Number of high-quality eukaryotic genome bins |
| bins_euk_mq | Number of medium-quality eukaryotic genome bins |
| bin_cov_median | Median genome bin coverage |
| yield_assembled | Percentage of sequenced data assembled into contigs |
| yield_binned | Percentage of sequenced data that was binned |
| assembly_binned | Percentage of assembly size that was binned |
| wf_name | Workflow output name |
| wf_read_mode | Workflow long-read mode |
| wf_bin_mode | Workflow binning mode |
| wf_v | Workflow version |
| wf_date | Date of workflow completion |

<br/>

### Column names for <output_name>_contigs.tsv

| Category | Description |
| --- | --- |
| contig | Contig identifier |
| len_bp | Contig length |
| cov | Contig mean coverage for the main read dataset, based on read mapping |
| status_circular | Contig circularity status (Y or N), reported by the assembler |
| bin | Identifier for genome bin that contains the contig |
| rrna_prok_tax | Contig taxonomy, based on 16S rRNA classification to the prokaryotic rRNA reference database |
| rrna_prok_tophit | Percent identity of the top hit in the prokaryotic rRNA reference database, reported by Usearch |
| rrna_prok_alnlen | Alignment length (bp) of the top hit in the prokaryotic rRNA reference database, reported by Usearch |
| rrna_prok_note | Note for the prokaryotic rRNA classification (e.g. `Discordant multi-rRNA taxonomy.`, `Low rRNA identity.`, `Low rRNA alignment length.`) |
| rrna_euk_tax | Contig taxonomy, based on 18S rRNA classification to the eukaryotic rRNA reference database |
| rrna_euk_tophit | Percent identity of the top hit in the eukaryotic rRNA reference database, reported by Usearch |
| rrna_euk_alnlen | Alignment length (bp) of the top hit in the eukaryotic rRNA reference database, reported by Usearch |
| rrna_euk_note | Note for the eukaryotic rRNA classification (e.g. `Discordant multi-rRNA taxonomy.`, `Low rRNA identity.`, `Low rRNA alignment length.`) |
| metabuli_tax | Contig taxonomy, reported by Metabuli |
| gc | Contig guanine-cytosine content (%), reported by SeqKit |
| var_n | Number of detected nucleotide variants, reported by Longshot |
| var_perc | Percentage of contig with nucleotide variants |
| wf_name | Workflow output name |
| wf_read_mode | Workflow long-read mode |
| wf_bin_mode | Workflow binning mode |
| wf_v | Workflow version |
| wf_date | Date of workflow completion |

<br/>

### Column names for <output_name>_bins_prok.tsv

| Category | Description |
| --- | --- |
| bin | Genome bin (MAG) identifier |
| completeness_checkm1 | Genome bin completeness estimate (%), reported by CheckM |
| contamination_checkm1 | Genome bin contamination estimate (%), reported by CheckM |
| strain_heterogeneity_checkm1 | Genome bin strain heterogeneity index, reported by CheckM |
| completeness_checkm2 | Genome bin completeness estimate (%), reported by CheckM2 |
| contamination_checkm2 | Genome bin contamination estimate (%), reported by CheckM2 |
| model_checkm2 | Model used for the completeness estimate (general or specific), reported by CheckM2 |
| coding_density_checkm2 | Genome bin coding density (fraction), reported by CheckM2 |
| contigs | Number of contigs, reported by Quast |
| longest_contig | Longest contig length (bp), reported by Quast |
| genome_size | Genome bin size (bp), reported by Quast |
| gc | Genome bin guanine-cytosine content (%), reported by Quast |
| contig_n50 | Genome bin N50 (bp), reported by Quast |
| contig_n90 | Genome bin N90 (bp), reported by Quast |
| [aun](http://lh3.github.io/2020/04/08/a-new-metric-on-assembly-contiguity) | Nx area under the curve, reported by Quast |
| n_per_100kb | Rate of Ns in a genome bin per 100 kbp, reported by Quast |
| cov | Genome bin mean coverage for the main read dataset, reported by CoverM |
| r_abund | Genome bin relative abundance (%) for the main read dataset, reported by CoverM |
| cov_note | Note on genome bin coverage (e.g. `Substantial contig coverage variation.`, `Discordant contig and bin coverage estimates.`) |
| bakta_cds_all | Number of protein coding genes, reported by Bakta |
| bakta_cds_hyp | Number of hypothetical protein coding genes, reported by Bakta |
| bakta_cds_dens | Genome coding density (fraction), reported by Bakta |
| bakta_trna_all | Number of all tRNA genes, reported by Bakta |
| bakta_trna_uniq | Number of unique tRNA genes, reported by Bakta |
| bakta_16s | Number of 16S rRNA genes, reported by Bakta |
| bakta_23s | Number of 23S rRNA genes, reported by Bakta |
| bakta_5s | Number of 5S rRNA genes, reported by Bakta |
| barrnap_16s | Number of 16S rRNA genes, reported by Barrnap |
| barrnap_23s | Number of 23S rRNA genes, reported by Barrnap |
| barrnap_5s | Number of 5S rRNA genes, reported by Barrnap |
| custom_trna_uniq | Number of unique tRNA genes, reported by tRNAscan-SE |
| bin_status | Genome bin quality ranking (HQ, MQ, LQ or Contaminated) according to [MIMAG standards](https://www.nature.com/articles/nbt.3893) |
| cbin_status | Genome bin circularity status (Y or N) |
| gunc_css | [Clade separation score](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-021-02393-0), reported by GUNC |
| gunc_rrs | [Reference representation score](https://grp-bork.embl-community.io/gunc/output.html#output-columns), reported by GUNC |
| gunc_pass | Chimerism test status, reported by GUNC |
| var_n | Number of detected nucleotide variants, reported by Longshot |
| var_perc | Percentage of genome bin with nucleotide variants |
| gtdb_tax | Genome bin taxonomy, reported by GTDB-tk |
| gtdb_ref | Identifier for the closest genome reference match, reported by GTDB-tk |
| gtdb_ani | Average nucleotide identity for the closest match, reported by GTDB-tk |
| gtdb_af | Alignment fraction for the closest match, reported by GTDB-tk |
| gtdb_msa | Percentage of the multi-sequence alignment spanned by the genome bin, reported by GTDB-tk |
| gtdb_red | Genome bin relative evolutionary divergence, reported by GTDB-tk |
| gtdb_warning | Warning message, reported by GTDB-tk |
| rrna_prok_tax | Genome bin taxonomy, based on 16S rRNA classification to the prokaryotic rRNA reference database |
| rrna_prok_tophit | Percent identity of the top hit in the prokaryotic rRNA reference database, reported by Usearch |
| rrna_prok_alnlen | Alignment length (bp) of the top hit in the prokaryotic rRNA reference database, reported by Usearch |
| rrna_prok_note | Note for the prokaryotic rRNA classification (e.g. `Discordant multi-rRNA taxonomy.`, `Low rRNA identity.`, `Low rRNA alignment length.`) |
| wf_name | Workflow output name |
| wf_read_mode | Workflow long-read mode |
| wf_bin_mode | Workflow binning mode |
| wf_v | Workflow version |
| wf_date | Date of workflow completion |

<br/>

### Column names for <output_name>_bins_euk.tsv

| Category | Description |
| --- | --- |
| bin | Eukaryotic genome bin (MAG) identifier |
| completeness_eukcc | Genome bin completeness estimate (%), reported by EukCC |
| contamination_eukcc | Genome bin contamination estimate (%), reported by EukCC |
| lineage_eukcc | Lineage of the marker gene set used for the genome bin as dash-separated NCBI taxonomy IDs, reported by EukCC |
| lineage_qc | Status of the marker gene set quality check, reported by EukCC (PASS or FAIL) |
| lineage_name | Name of the major eukaryotic group of the genome bin (e.g. Stramenopiles), derived from the EukCC lineage |
| contigs | Number of contigs, reported by Quast |
| longest_contig | Longest contig length (bp), reported by Quast |
| genome_size | Genome bin size (bp), reported by Quast |
| gc | Genome bin guanine-cytosine content (%), reported by Quast |
| contig_n50 | Genome bin N50 (bp), reported by Quast |
| contig_n90 | Genome bin N90 (bp), reported by Quast |
| [aun](http://lh3.github.io/2020/04/08/a-new-metric-on-assembly-contiguity) | Nx area under the curve, reported by Quast |
| n_per_100kb | Rate of Ns in a genome bin per 100 kbp, reported by Quast |
| cov | Genome bin mean coverage for the main read dataset, reported by CoverM |
| r_abund | Genome bin relative abundance (%) for the main read dataset, reported by CoverM |
| cov_note | Note on genome bin coverage (e.g. `Substantial contig coverage variation.`, `Discordant contig and bin coverage estimates.`) |
| busco_complete | Percentage of complete BUSCO markers, reported by BUSCO |
| busco_single | Percentage of complete and single-copy BUSCO markers, reported by BUSCO |
| busco_multi | Percentage of complete and duplicated BUSCO markers, reported by BUSCO |
| busco_fragmented | Percentage of fragmented BUSCO markers, reported by BUSCO |
| busco_n | Total number of BUSCO markers searched, reported by BUSCO |
| var_n | Number of detected nucleotide variants, reported by Longshot |
| var_perc | Percentage of genome bin with nucleotide variants |
| barrnap_18s | Number of 18S rRNA genes, reported by Barrnap |
| barrnap_5.8s | Number of 5.8S rRNA genes, reported by Barrnap |
| barrnap_28s | Number of 28S rRNA genes, reported by Barrnap |
| custom_trna_uniq | Number of unique tRNA genes, reported by tRNAscan-SE |
| bin_status | Genome bin quality ranking (HQ, MQ, LQ or Contaminated), based on EukCC completeness and contamination estimates |
| rrna_euk_tax | Genome bin taxonomy, based on 18S rRNA classification to the eukaryotic rRNA reference database |
| rrna_euk_tophit | Percent identity of the top hit in the eukaryotic rRNA reference database, reported by Usearch |
| rrna_euk_alnlen | Alignment length (bp) of the top hit in the eukaryotic rRNA reference database, reported by Usearch |
| rrna_euk_note | Note for the eukaryotic rRNA classification (e.g. `Discordant multi-rRNA taxonomy.`, `Low rRNA identity.`, `Low rRNA alignment length.`) |
| wf_name | Workflow output name |
| wf_read_mode | Workflow long-read mode |
| wf_bin_mode | Workflow binning mode |
| wf_v | Workflow version |
| wf_date | Date of workflow completion |

<br/>

### Column names for <output_name>_usage.tsv

| Category | Description |
| --- | --- |
| stage | Workflow stage (sequentially sorted) |
| step | Workflow step (alphabetically sorted) |
| s | Running time in seconds |
| h:m:s | Running time in hours:minutes:seconds format |
| max_rss | Maximum Resident Set Size (MB) - peak amount of non-swapped physical memory used by the process |
| max_vms | Maximum Virtual Memory Size (MB) - total amount of virtual memory used by the process |
| max_uss | Maximum Unique Set Size (MB) - peak memory unique to the process |
| max_pss | Maximum Proportional Set Size (MB) - peak unique memory plus shared memory, divided equally among processes sharing it |
| io_in | The number of MB read (cumulative) |
| io_out | The number of MB written (cumulative) |
| mean_load | CPU usage (%) over time, divided by the total running time |
| cpu_time | Total CPU time (user + system), in seconds |
| wf_name | Workflow output name |
| wf_read_mode | Workflow long-read mode |
| wf_bin_mode | Workflow binning mode |
| wf_v | Workflow version |
| wf_date | Date of workflow completion |

<br/>

### Row names for column `stage` in <output_name>_usage.tsv
| stage | Description |
| --- | --- |
| assembly | Metagenomic assembly |
| polishing | Optional polishing of the assembled metagenome |
| curation | Assembly curation |
| filtering | Metagenome filtering based on contig length and domain-level classification |
| singletons | Recovery of single-contig genomes |
| coverage | Read mapping and contig coverage calculation |
| binning | Recovery of multi-contig prokaryotic and eukaryotic metagenomic bins |
| summary | Summary statistics for the recovered genomes |
| cleanup | Removal of temporary files |
| stats | Miscellaneous workflow statistics |
| extraqc | Extra QC of the recovered genomes |
| taxonomy | Taxonomic classification (bin, contig, rRNA) |
| annotation | Annotation of the recovered genomes |

<br/>

### Row names for column `step` in <output_name>_usage.tsv
| stage | step | Description |
| --- | --- | --- |
| assembly | myloasm | Metagenomic assembly with myloasm |
| assembly | metaflye | Metagenomic assembly with metaFlye |
| assembly | metamdbg | Metagenomic assembly with metaMDBG |
| assembly | custom | Import of custom assembly |
| polishing | prep | Preparation for polishing metagenome with Medaka |
| polishing | consensus | Generation of polishing consensus (per-batch) |
| polishing | stitch | Generation of the full consensus sequence |
| curation | map | Read multi-mapping to the assembly |
| curation | screening | Misassembly screening |
| curation | aggregate | Selection of contigs to curate |
| curation | selection | Generation of curated assembly |
| filtering | length | Metagenome filtering based on contig length |
| filtering | tiara | Detection of eukaryotic contigs with Tiara |
| filtering | whokaryote | Detection of eukaryotic contigs with Whokaryote |
| filtering | eukskip | Selection of all contigs for binning, when filtering of eukaryotic contigs is skipped |
| filtering | eukaryotes | Separation of eukaryotic contigs from the metagenome |
| singletons | circ | Extraction of circular contigs as separate genomes |
| singletons | lin | Extraction of linear contigs as separate genomes |
| singletons | qc | Quality control of single-contig genomes |
| coverage | prep | Preparation for read mapping to metagenome |
| coverage | map | Read mapping and contig coverage calculation (per-dataset) |
| coverage | aggregate | Aggregation of contig coverage profiles |
| binning | prep | Preparation for contig binning (per-round) |
| binning | metabat2 | Metagenomic binning with MetaBAT2 (per-round) |
| binning | semibin2 | Metagenomic binning with SemiBin2 (per-round) |
| binning | vamb | Metagenomic binning with VAMB (per-round) |
| binning | lorbin | Metagenomic binning with LorBin (per-round) |
| binning | quickbin | Metagenomic binning with QuickBin (per-round) |
| binning | binette | Ensemble bin selection with Binette (per-round) |
| binning | prep-comebin-innit | Preparation for contig binning with COMEBin (per-round) |
| binning | prep-comebin | Read mapping preparation for contig binning with COMEBin (per-dataset, per-round) |
| binning | comebin | Metagenomic binning with COMEBin (per-round) |
| binning | qc | Quality control of the recovered bins (per-round) |
| binning | prep-euk | Preparation for binning of eukaryotic contigs |
| binning | remag | Binning of eukaryotic contigs with REMAG |
| binning | eukcc_prep | Preparation for quality control of eukaryotic bins |
| binning | eukcc | Quality control of eukaryotic bins with EukCC |
| binning | eukclust | Clustering of the eukaryotic bins recovered by different binners |
| binning | eukselect | Selection of the final eukaryotic bins |
| binning | eukagr | Aggregation of the final eukaryotic bins |
| binning | aggregate | Aggregation of the recovered bins |
| binning | qc2 | Secondary quality control of the recovered bins |
| summary | cov | Genome coverage and relative abundance calculation with CoverM |
| summary | stats | Genome summary statistic calculation with Quast |
| cleanup | prebin | Removal of temporary files generated before binning |
| cleanup | postbin | Removal of temporary files generated after binning |
| cleanup | proc | Removal of temporary files generated during genome analysis |
| annotation | bakta | Prokaryotic bin annotation with Bakta (per-bin) |
| annotation | bakta-sum | Summary of Bakta annotation statistics |
| annotation | trnascan-prok | Counting of tRNA genes in prokaryotic bins with tRNAscan-SE (per-bin) |
| annotation | trnascan-euk | Counting of tRNA genes in eukaryotic bins with tRNAscan-SE (per-bin) |
| annotation | trnascan-prok-sum | Summary of tRNAscan-SE results for prokaryotic bins |
| annotation | trnascan-euk-sum | Summary of tRNAscan-SE results for eukaryotic bins |
| annotation | barrnap-prok | Counting of rRNA genes in prokaryotic bins with Barrnap |
| annotation | barrnap-euk | Counting of rRNA genes in eukaryotic bins with Barrnap |
| annotation | aggregate | Aggregation of bin annotation results |
| taxonomy | gtdb | Bin taxonomic classification with GTDB-tk |
| taxonomy | metabuli | Contig taxonomic classification with Metabuli |
| taxonomy | barrnap | rRNA gene prediction with Barrnap |
| taxonomy | usearch-prok | rRNA gene taxonomic classification with Usearch (prokaryotic rRNA reference database) |
| taxonomy | usearch-euk | rRNA gene taxonomic classification with Usearch (eukaryotic rRNA reference database) |
| taxonomy | aggregate-rrna | Aggregation of rRNA gene classification results |
| taxonomy | aggregate | Aggregation of taxonomic classification results |
| extraqc | gunc | Bin chimerism and contamination check with GUNC |
| extraqc | busco | Eukaryotic bin assessment with BUSCO (per-bin) |
| extraqc | busco-sum | Summary of BUSCO results |
| extraqc | variants-prep | Preparation for variant calling with Longshot |
| extraqc | variants | Nucleotide variant calling with Longshot (per-batch) |
| extraqc | variants-sum | Summary of variant calls |
| extraqc | aggregate | Aggregation of additional QC results |
| stats | seq | Calculation of read and contig sequence statistics with Nanoq |
| stats | map | Calculation of read mapping statistics with Cramino |
| stats | aggregate | Aggregation of miscellaneous statistics |

<br/>

### Suffixes for column `step` in <output_name>_usage.tsv
| Suffix | Example | Description |
| --- | --- | --- |
| -\<batch\> | consensus-01 | Batch number (per-batch steps) |
| -\<dataset\>-\<type\> | map-1-NP | Dataset number and read type (per-dataset steps): NP - Nanopore, PB - PacBio, IL - Illumina |
| -R\<round\> | metabat2-R1 | Binning round number (per-round steps) |
| -Reuk | remag-Reuk | Binning round for eukaryotic contigs |
| -\<bin\> | bakta-\<output_name\>.bin.1.1 | Genome bin identifier (per-bin steps) |

[//]: # (Written by Mantas Sereika)
