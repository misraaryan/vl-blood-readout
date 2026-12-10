"""Runs code/vlcore.py unchanged except for its two input paths.
Set VL_DATA to the folder holding cohorts.pkl, new_cohorts.pkl and the GEO series-matrix files (default: data/).
Usage: from vlcore_wrapper import vl, ROOT   (vl is a dict of vlcore's globals)"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.environ.get("VL_DATA", os.path.join(ROOT, "data"))
_src = open(os.path.join(HERE, "vlcore.py"), encoding="utf-8").read()
_a = 'W = os.environ["CS_WORKDIR"]; D = W + "/.cache/geo-files"'
_b = 'W + "/.cache/cohorts.pkl"'
assert _src.count(_a) == 1 and _src.count(_b) == 1
_src = _src.replace(_a, f"W = None; D = {os.path.join(DATA, 'geo')!r}")
_src = _src.replace(_b, repr(os.path.join(DATA, "cohorts.pkl")))
vl = {"__name__": "vlcore"}
exec(compile(_src, "vlcore.py", "exec"), vl)
