import sys
from pathlib import Path

raiz = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(raiz/"codigo"), str(raiz.parent/"comun")]
