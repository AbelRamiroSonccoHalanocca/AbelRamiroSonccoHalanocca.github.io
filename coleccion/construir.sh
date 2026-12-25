#!/usr/bin/env bash
# Uso: ./construir.sh 01-matricial
# Ejecuta pruebas y compilación en paralelo, revisa el registro y arma PDF + ZIP.
set -uo pipefail
raiz="$(cd "$(dirname "$0")" && pwd)"; curso="${1:-01-matricial}"
cd "$raiz/$curso"; mkdir -p "$raiz/entregas" _registro
python3 -m pytest -q -n auto pruebas > _registro/pruebas.txt 2>&1 & p=$!
quarto render --to pdf > _registro/render.txt 2>&1 & q=$!
wait $p; ep=$?; wait $q; eq=$?
tail -2 _registro/pruebas.txt
[ $eq -eq 0 ] || tail -40 _registro/render.txt
log=index.log
if [ -f $log ]; then
  echo "Desbordes horizontales > 1 pt:"
  grep -E '^Overfull \\hbox \(([1-9][0-9]*)\.' $log || echo "  ninguno"
  echo "Páginas que rebasan el margen inferior:"
  grep -E '^Overfull \\vbox \(([2-9]|[1-9][0-9]+)\..*output' $log || echo "  ninguna"
  echo "Referencias, citas o caracteres sin resolver:"
  [ $eq -ne 0 ] || grep -E 'undefined|Missing character|multiply defined' $log | sort -u || echo "  ninguno"
fi
[ $ep -eq 0 ] && [ $eq -eq 0 ] || { echo "FALLO: pruebas=$ep compilación=$eq"; exit 1; }
cp _salida/*.pdf "$raiz/entregas/$curso.pdf"
cd "$raiz/.." && rm -f "$raiz/entregas/$curso.zip"
zip -qr "$raiz/entregas/$curso.zip" coleccion -x 'coleccion/entregas/*' '*/.quarto/*' \
  '*/__pycache__/*' '*/.pytest_cache/*' '*/index_files/*' '*_files/*' '*/_salida/*' '*/_registro/*' \
  '*/_freeze/*' '*/index.[!q]*' '*/.jupyter_cache/*'
zip -qj "$raiz/entregas/$curso.zip" "$raiz/entregas/$curso.pdf"
pdfinfo "$raiz/entregas/$curso.pdf" | grep -E 'Pages|Page size'; ls -la "$raiz/entregas"
