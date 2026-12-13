#!/usr/bin/env bash
# Download GEO series matrices, platform annotations and UNIFI supplementary metadata into raw/
set -euo pipefail
mkdir -p raw data results
cd raw
for a in GSE206285 GSE92415 GSE23597 GSE212849 GSE16879 GSE12251 GSE73661; do
  pre="${a:0:${#a}-3}nnn"
  curl -sS -o "${a}_series_matrix.txt.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/${pre}/${a}/matrix/${a}_series_matrix.txt.gz"
done
for p in GPL13158 GPL570 GPL6244; do
  curl -sS -o "${p}.annot.gz" "https://ftp.ncbi.nlm.nih.gov/geo/platforms/${p:0:${#p}-3}nnn/${p}/annot/${p}.annot.gz"
done
curl -sS -o GSE206285_additional_sample_metadata.tsv.gz "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE206nnn/GSE206285/suppl/GSE206285_additional_sample_metadata.tsv.gz"
