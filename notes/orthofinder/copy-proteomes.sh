#!/bin/sh
set -eu

# Human (TaxID 9606) and Anthozoa assemblies from coral/notes/sequences/genomes.tsv.
dest="$HOME/git/tangle/orthofinder-docker/proteomes"
mkdir -p "$dest"

cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_029204205.1/protein.faa" "$dest/GCA_029204205.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_032359415.1/protein.faa" "$dest/GCA_032359415.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_033675265.1/protein.faa" "$dest/GCA_033675265.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_902702795.2/protein.faa" "$dest/GCA_902702795.2.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_942486025.1/protein.faa" "$dest/GCA_942486025.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_942486035.1/protein.faa" "$dest/GCA_942486035.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCA_942486045.1/protein.faa" "$dest/GCA_942486045.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_000001405.40/protein.faa" "$dest/GCF_000001405.40.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_000209225.1/protein.faa" "$dest/GCF_000209225.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_000222465.1/protein.faa" "$dest/GCF_000222465.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_001417965.1/protein.faa" "$dest/GCF_001417965.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_002042975.1/protein.faa" "$dest/GCF_002042975.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_002571385.2/protein.faa" "$dest/GCF_002571385.2.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_003704095.1/protein.faa" "$dest/GCF_003704095.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_004143615.1/protein.faa" "$dest/GCF_004143615.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_004324835.1/protein.faa" "$dest/GCF_004324835.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_009602425.1/protein.faa" "$dest/GCF_009602425.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_013753865.1/protein.faa" "$dest/GCF_013753865.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_021976095.1/protein.faa" "$dest/GCF_021976095.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_030620025.1/protein.faa" "$dest/GCF_030620025.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_036669905.1/protein.faa" "$dest/GCF_036669905.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_036669915.1/protein.faa" "$dest/GCF_036669915.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_036669925.1/protein.faa" "$dest/GCF_036669925.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_036669935.1/protein.faa" "$dest/GCF_036669935.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_932526225.1/protein.faa" "$dest/GCF_932526225.1.faa"
cp "/Volumes/Extreme_Pro/ncbi/ncbi_dataset/data/GCF_958299795.1/protein.faa" "$dest/GCF_958299795.1.faa"

# Assemblies without protein.faa in the local NCBI dataset.
# GCA_001896105.1  Orbicella faveolata
# GCA_006542545.1  Montipora capitata
# GCA_014633955.1  Acropora tenuis
# GCA_014633975.1  Acropora acuminata
# GCA_014634605.1  Acropora florida
# GCA_024195265.1  Dendrophyllia cribrosa
# GCA_047906015.2  Astrangia poculata
# GCA_964199315.1  Orbicella franksi
# GCA_964017195.1  Siderastrea radians
# GCA_977016755.1  Pseudodiploria clivosa
# GCA_964656845.1  Oculina arbuscula
