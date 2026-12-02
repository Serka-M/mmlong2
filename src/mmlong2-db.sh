#!/bin/bash
# DESCRIPTION: Script for downloading databases used by mmlong2
# AUTHOR: Mantas Sereika, mase@bio.aau.dk, 2026
# LICENSE: GNU General Public License

# Check and configure
echo "Running database installation..."
if [[ ! "$db_dir" = /* ]]; then db_dir="$(pwd)/$db_dir"; fi
if [ ! -d "$db_dir" ]; then echo "ERROR: provided output directory for database installation not found at $db_dir" && exit 1; fi
if [ ! -d "${db_dir}/mmlong2_db_v${version}" ]; then mkdir ${db_dir}/mmlong2_db_v${version}; fi
dir=$(pwd)
cd ${db_dir}/mmlong2_db_v${version}

# Prokaryotic rRNA database (default: Greengenes2)
if [ ! -f $db_rrna_prok ]
then
	echo "Downloading and installing prokaryotic rRNA database..."
	name=$(basename "${dl_rrna_prok%.*}")
	wget -O ${name}.gz $dl_rrna_prok
	echo "Extracting..."
	pv ${name}.gz | pigz -dc - > ${name}
	yq -y -i ".db_rrna_prok = \"${db_dir}/mmlong2_db_v${version}/${name}\"" $config2
	rm ${name}.gz
	echo "Prokaryotic rRNA database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: file for prokaryotic rRNA database found. Installation will be skipped."
fi

# Eukaryotic rRNA database (default: Eukaryome2)
if [ ! -f $db_rrna_euk ]
then
	echo "Downloading and installing eukaryotic rRNA database..."
	name=$(basename "${dl_rrna_euk%.*}")
	wget -O ${name}.gz $dl_rrna_euk
	echo "Extracting..."
	pv ${name}.gz | pigz -dc - > ${name}
	yq -y -i ".db_rrna_euk = \"${db_dir}/mmlong2_db_v${version}/${name}\"" $config2
	rm ${name}.gz
	echo "Eukaryotic rRNA database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: file for eukaryotic rRNA database found. Installation will be skipped."
fi

# GUNC database (default: proGenomes3)
if [ ! -f $db_gunc ]
then
	echo "Downloading and installing GUNC database..."
    name=$(basename "$dl_gunc" | cut -f1 -d".")
	wget -O ${name}.dmnd.gz $dl_gunc
	echo "Extracting..."
	pv ${name}.dmnd.gz | pigz -dc - > ${name}.dmnd
	yq -y -i ".db_gunc = \"${db_dir}/mmlong2_db_v${version}/${name}.dmnd\"" $config2
	rm ${name}.dmnd.gz 
	echo "GUNC database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: file for GUNC database found. Installation will be skipped."
fi

# Metabuli database (default: RefSeq standard)
if [ ! -d $db_metabuli ]
then
	echo "Downloading and installing Metabuli database..."
    name=$(basename "$dl_metabuli" | cut -f1 -d".")
	wget -O ${name}.tar.gz $dl_metabuli
	echo "Extracting..."
	pv ${name}.tar.gz | pigz -dc - | tar xf - -C .
	mv ${name} db_metabuli_${name}
	yq -y -i ".db_metabuli = \"${db_dir}/mmlong2_db_v${version}/db_metabuli_${name}\"" $config2
	rm ${name}.tar.gz
	echo "Metabuli database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: directory for Metabuli database found. Installation will be skipped."
fi

# Bakta database (default: v6 light)
if [ ! -d $db_bakta ]
then
	echo "Downloading and installing Bakta database..."
	wget -O bakta.tar.xz $dl_bakta
	echo "Extracting..."
	pv bakta.tar.xz | tar -xJf - -C .
	mv db-light db_bakta
	amrfinder_update --force_update --database db_bakta/amrfinderplus-db
	yq -y -i ".db_bakta = \"${db_dir}/mmlong2_db_v${version}/db_bakta\"" $config2
	rm bakta.tar.xz
	echo "Bakta database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: directory for Bakta database found. Installation will be skipped."
fi

# GTDB (default: R232)
if [ ! -d $db_gtdb ]
then
	echo "Downloading and installing GTDB database..."
    name=$(basename "$dl_gtdb" | cut -f1 -d".")
	wget -O ${name}.tar.gz $dl_gtdb
	echo "Extracting..."
	pv ${name}.tar.gz | pigz -dc - | tar xf - -C .
	mv release* db_${name}
	yq -y -i ".db_gtdb = \"${db_dir}/mmlong2_db_v${version}/db_${name}\"" $config2
	rm ${name}.tar.gz
	echo "GTDB database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: directory for GTDB database found. Installation will be skipped."
fi

# BUSCO database (default: V6)
if [ ! -d $db_busco ]
then
	echo "Downloading and installing BUSCO database..."
	if [ ! -d "${db_dir}/mmlong2_db_v${version}/db_busco" ]; then mkdir ${db_dir}/mmlong2_db_v${version}/db_busco; fi
	wget -r -np -nH --cut-dirs=2 -R "index.html*" -e robots=off -c --tries=5 -P ${db_dir}/mmlong2_db_v${version}/db_busco $dl_busco
	echo "Extracting..."
	bdir="${db_dir}/mmlong2_db_v${version}/db_busco"
	n=$(find "$bdir" -name '*.tar.gz' | wc -l)
	find "$bdir" -name '*.tar.gz' -print0 \
		| xargs -0 -P5 -I@ sh -c 'pigz -dc -p1 "$1" | tar xf - -C "$(dirname "$1")" && rm "$1" && echo' _ @ \
		| pv -l -s "$n" -N "Files unpacked" > /dev/null
	yq -y -i ".db_busco = \"${db_dir}/mmlong2_db_v${version}/db_busco\"" $config2
	echo "BUSCO database installation completed at $(date +'%Y-%d-%m %H:%M:%S')"
else
	echo "WARNING: directory for BUSCO database found. Installation will be skipped."
fi

sed -i 's/\bfalse\b/FALSE/g' $config2
sed -i 's/\btrue\b/TRUE/g' $config2
cd $dir
echo "Database installation workflow completed at $(date +'%Y-%d-%m %H:%M:%S')"
exit 0
