"""Colours and helpers of this topic's figures, on top of analysis/common/style.py.

  real network      magenta;  control-seed networks   neutral grey       (every figure)
  conserved / novel dark / light magenta tint; star arms white with an ink outline
  log2 fold change  the shared teal (higher in A) / ochre (higher in B)
"""
import os
import sys

sys.dont_write_bytecode = True      # no __pycache__ directories
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "common"))
import style as s

REAL, CONTROL, CONTROL_LIGHT = "#A3246B", "#8C8C8C", "#D4D4D4"
CONSERVED, NOVEL = "#7A1550", "#DB9CC0"
CONTRASTS = ("SvC", "OvO", "DvD", "VMvVV", "MVvMM")
CONTRAST_NAME = {"SvC": "Change vs Static", "OvO": "Origin", "DvD": "Destination",
                 "VMvVV": "VM vs VV", "MVvMM": "MV vs MM"}
RAW, OUT = s.topic_dirs(__file__)


def raw(name, **kw):
    return s.pd.read_csv(os.path.join(RAW, name), sep="\t", **kw)


def stage(folder, name, **kw):
    """A table from a numbered stage's results/ (read only)."""
    return s.pd.read_csv(os.path.join(s.REPO, folder, "results", name), sep="\t", **kw)


def count(n):
    return f"{int(round(n)):,}"


def spread(y, gap):
    """Deterministic beeswarm: offsets (in units of `gap`) that keep points of similar value apart."""
    y = s.np.asarray(y, float)
    off, placed = s.np.zeros(len(y)), []
    for i in s.np.argsort(y, kind="stable"):
        for o in (v * sgn for v in range(50) for sgn in (1, -1)):
            if all(abs(y[i] - yy) >= gap or oo != o for yy, oo in placed):
                off[i] = o
                placed.append((y[i], o))
                break
    return off
