#!/bin/sh
# CShapes 2.0 (ETH Zurich ICR) を取得して tools/data/ に置く。
# 主データは R パッケージに同梱の TopoJSON (status / owner 列を含む)。
# シェープファイル版には status / owner が無いため、参考用として一緒に取る。
set -eu
cd "$(dirname "$0")"
mkdir -p data
cd data
curl -fsSL -o cshapes_2.0.tar.gz https://icr.ethz.ch/data/cshapes/cshapes_2.0.tar.gz
tar xzf cshapes_2.0.tar.gz cshapes/inst/extdata/cshapes_2_gw.topojson.xz
xz -dc cshapes/inst/extdata/cshapes_2_gw.topojson.xz > cshapes_2_gw.topojson
rm -rf cshapes
curl -fsSL -o CShapes-2.0_Codebook.pdf https://icr.ethz.ch/data/cshapes/CShapes-2.0_Codebook.pdf
ls -la
