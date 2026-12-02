## Manual installation of databases used by mmlong2

Multiple databases are used by the mmlong2 workflow to characterize the recovered genomes.
The simplest way to set them up is to let mmlong2 download and configure them automatically (`mmlong2 --install_databases`, optionally with `--database_dir /path/to/dir`).
If you prefer to set up the databases yourself, code examples for downloading each of them are presented below.
<br/>

The downloaded databases can be provided to mmlong2 by either using the database settings of the wrapper script (e.g. `mmlong2 --database_gtdb /path/to/db_gtdb`) or by setting the `db_*` entries in the `mmlong2-proc.yaml` configuration file to use the databases by default.
<br/>

#### Greengenes2 for prokaryotic 16S rRNA taxonomy
Download size: ~0.8 GB | Setting: `--database_rrna_prok` or `db_rrna_prok`
```
wget -O greengenes2_2024.09.udb.gz https://zenodo.org/records/17174373/files/greengenes2_2024.09.udb.gz
gzip -d greengenes2_2024.09.udb.gz
```

#### EUKARYOME for eukaryotic 18S rRNA taxonomy
Download size: ~1.6 GB | Setting: `--database_rrna_euk` or `db_rrna_euk`
```
wget -O eukaryome2_ssu.udb.gz https://zenodo.org/records/22139170/files/eukaryome2_ssu.udb.gz
gzip -d eukaryome2_ssu.udb.gz
```

#### Metabuli database for contig taxonomy
Download size: ~80 GB | Setting: `--database_metabuli` or `db_metabuli`
```
wget -O refseq_standard.tar.gz https://opendata.mmseqs.org/metabuli/refseq_standard.tar.gz
tar -xzf refseq_standard.tar.gz
mv refseq_standard db_metabuli
```

#### GTDB (Genome Taxonomy Database) for microbial genome taxonomy
Download size: ~61 GB | Setting: `--database_gtdb` or `db_gtdb`
```
wget -O gtdbtk_r232_data.tar.gz https://data.ace.uq.edu.au/public/gtdb/data/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz
tar -xzf gtdbtk_r232_data.tar.gz
mv release232 db_gtdb
```

#### GUNC database for genome QC
Download size: ~27 GB | Setting: `--database_gunc` or `db_gunc`
```
wget -O gunc_db_progenomes3.dmnd.gz https://zenodo.org/records/19631883/files/gunc_db_progenomes3.dmnd.gz
gzip -d gunc_db_progenomes3.dmnd.gz
```

#### BUSCO lineage datasets for genome QC
Setting: `--database_busco` or `db_busco`
```
wget -r -np -nH --cut-dirs=2 -R "index.html*" -e robots=off -c --tries=5 -P db_busco https://busco-data.ezlab.org/v6/data/
find db_busco -name '*.tar.gz' -execdir tar -xzf {} \; -delete
```

#### Bakta database for microbial genome annotation (requires [AMRFinderPlus](https://github.com/ncbi/amr/wiki))
Download size: ~1.3 GB | Setting: `--database_bakta` or `db_bakta`
```
wget -O db-light.tar.xz https://zenodo.org/records/14916843/files/db-light.tar.xz
tar -xJf db-light.tar.xz
mv db-light db_bakta
amrfinder_update --force_update --database db_bakta/amrfinderplus-db
```

#### Using the manually installed databases
```
mmlong2 [other options] \
  --database_rrna_prok /path/to/greengenes2_2024.09.udb \
  --database_rrna_euk /path/to/eukaryome2_ssu.udb \
  --database_metabuli /path/to/db_metabuli \
  --database_gtdb /path/to/db_gtdb \
  --database_gunc /path/to/gunc_db_progenomes3.dmnd \
  --database_busco /path/to/db_busco \
  --database_bakta /path/to/db_bakta
```

[//]: # (Written by Mantas Sereika)
