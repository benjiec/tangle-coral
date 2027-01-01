# Tangle: Coral

This repository includes instructions and scripts for organizing coral genomic,
transcriptomic, and proteomic data. The repository uses the other "tools"
centric repositories in the tangle project group

  * `tangle`: data models, scripts for downloading public datasets
  * `heap`: HMM and structural based classifications
  * `pile`: Transcriptomic data pipeline
  * `needle`: HMM based protein detection


## Tool Setup

Clone and setup the virtual environments for each of the above repositories, in
addition to this one. Follow the README in each repository. Some repositories
require building Docker images for use locally or on Google Cloud.

For this repository, use

```
python3 -m venv venv-coral
source venv-coral/bin/activate
pip3 install -r requirements.txt
```

Organize the virtual environments like the following (assumption going forward
in this document).

```
<tangle working directory>
  └── tangle/ 
  └── heap/ 
  └── pile/ 
  └── coral/
  └── needle/ 
  └── venv-tangle/ 
  └── venv-heap/ 
  └── venv-coral/ 
  └── venv-needle/ 
``` 

Then create the following aliases for command line execution (substitute full
paths)

```
alias tangle-py='venv-tangle/bin/python3'
alias heap-py='venv-heap/bin/python3'
alias coral-py='venv-coral/bin/python3'
alias pile-py='docker-compose -f pile/docker-compose.yml run --rm pile python3'
alias needle-py='venv-needle/bin/python3'
```

Unless otherwise specified, examples in this file assume the working directory
is the current directory.


## Data Setup

See `tangle/README.md`. Setup $TANGLE_WORLD and $TANGLE_AREA environment
variables. For the coral area, the last shoudld be set to "coral".

Files from `coral/data/` should be copied/mirroed to
`$TANGLE_WORLD/areas/$TANGLE_AREA/`.


```
tangle-py tangle/scripts/area/genome-list.py | tangle-py tangle/scripts/world/ncbi-download.py -
tangle-py tangle/scripts/area/genome-list.py | tangle-py tangle/scripts/world/ncbi-genome-metadata.py -
tangle/scripts/world/kegg-download.py
tangle/scripts/world/pfam-download.sh
tangle/scripts/world/odb-download.sh
```

HMM profiles for KEGG and Pfam should be downloaded to directories specified by
matching environment variables, according to `heap/README.md`.

Download `uniprot_sprot.dat.gz` from UniProt FTP, then run

```
tangle-py tangle/scripts/world/parse-uniprot-dat.py uniprot_sprot.dat.gz
```

to generate uniprot TSVs, there are two.


## RNAseq Workflows

Experiment specific scripts, to associate quants and conditions, are in
`experiments/` directory.

See [experiments/README.md](experiments/README.md) for more instructions on
processing quants, classifying transcripts, and more.


## Genomics Workflows

These workflows generate Pfam and KO matches for proteins from a set of coral
hosts (see notes/genomes.txt).


### Pfam and KO matches

After setting up HMM_DB_DIR environment variable, see heap/README.md, run the
following for each accession in notes/genomes.txt.

```
heap-py heap/scripts/hmmscan-pfam.py \
  --query-database-name GCA_902702795.2 \
  --cpus 2 \
  `tangle-py tangle/scripts/defaults.py -m ncbi_genome_proteins GCA_902702795.2` \
  pfam_GCA_902702795.2.tsv

heap-py heap/scripts/hmmscan-ko.py \
  --query-database-name GCA_902702795.2 \
  --cpus 2 \
  `tangle-py tangle/scripts/defaults.py -m ncbi_genome_proteins GCA_902702795.2` \
  ko_GCA_902702795.2.tsv
```

Concatenate all the pfam TSVs together

```
cat pfam_*.tsv > sequence_pfam_full.tsv
{ head -1 sequence_pfam_full.tsv; grep -v query_database sequence_pfam_full.tsv; } > sequence_pfam.tsv; rm sequence_pfam_full.tsv
mv sequence_pfam.tsv `tangle-py tangle/scripts/defaults.py -m area_protein_pfam_tsv`
```

Filter KO assignments through the KO threshold file

```
cat ko_*.tsv > sequence_ko_full.tsv
{ head -1 sequence_ko_full.tsv; grep -v query_database sequence_ko_full.tsv; } > sequence_ko.tsv; rm sequence_ko_full.tsv
heap-py heap/scripts/ko-assign.py sequence_ko_assigned.tsv sequence_ko.tsv
mv sequence_ko_assigned.tsv `tangle-py tangle/scripts/defaults.py -m area_protein_ko_assigned_tsv`
```


### Generating a manifest

Use the following two commands to create an manifest of both the detected and
NCBI protein sequences.

```
cat notes/genomes.txt | \
  tangle-py tangle/scripts/defaults.py \
  -m ncbi_genome_proteins -f - | \
  xargs venv-tangle/bin/python3 tangle/scripts/manifest.py \
    --append \
    --sequence-source ncbi \
    --sequence-type protein \
    `tangle-py tangle/scripts/defaults.py -m area_sequence_manifest_tsv`
```


## Protein Curation

Protein curation work is in `notes/`. Each directory there contribute data that
`notes/sequences/notes` aggregates and `notes/sequences/sequences.twb` Tableau
workbook uses.

