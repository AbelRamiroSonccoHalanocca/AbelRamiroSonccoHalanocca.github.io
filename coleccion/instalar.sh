#!/usr/bin/env bash
# Instala el entorno de la colección en Ubuntu 24.04 (ejecutar como root).
set -euo pipefail
cd "$(dirname "$0")"
apt-get update -q
apt-get install -y -q --no-install-recommends curl bzip2 zip poppler-utils \
  texlive-luatex texlive-latex-extra texlive-pictures texlive-science \
  texlive-lang-spanish texlive-fonts-recommended texlive-fonts-extra \
  texlive-bibtex-extra texlive-plain-generic biber lmodern
python3 -m pip install -q -r requirements.txt
if ! command -v quarto >/dev/null; then   # Quarto 1.11.10 desde conda-forge
  t=$(mktemp -d)
  curl -fsSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-1.tar.bz2 \
    | tar xj -C "$t" bin/micromamba
  MAMBA_ROOT_PREFIX=/opt/mamba "$t/bin/micromamba" create -y -q -p /opt/quarto \
    -c conda-forge --override-channels quarto=1.11.10
  cat > /usr/local/bin/quarto <<'W'
#!/bin/bash
export CONDA_PREFIX=/opt/quarto
for f in /opt/quarto/etc/conda/activate.d/*.sh; do . "$f"; done
export QUARTO_PYTHON="${QUARTO_PYTHON:-$(command -v python3)}"
PATH="$PATH:/opt/quarto/bin" exec /opt/quarto/bin/quarto "$@"
W
  chmod +x /usr/local/bin/quarto
fi
quarto --version; lualatex --version | head -1
