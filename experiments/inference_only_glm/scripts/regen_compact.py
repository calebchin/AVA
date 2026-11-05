"""Rebuild features/<id>.txt from features/<id>.json (use if format_features.py changes)."""
import glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from format_features import format_compact
for j in sorted(glob.glob(os.path.join(os.path.dirname(HERE), "features", "*.json"))):
    open(j[:-5] + ".txt", "w").write(format_compact(json.load(open(j))))
print("regenerated")
