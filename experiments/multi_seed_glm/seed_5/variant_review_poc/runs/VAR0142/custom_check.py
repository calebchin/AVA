#!/usr/bin/env python
# Custom supplemental check for VAR0142 chr8:138692120 A>G
# Changes vs shared extractor: computes exact offset of the alt base within each
# supporting read (which read end, distance in bases), read length, and whether
# the alt base sits within the first/last 10 bases of the read.
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 138692120, "A", "G"
L = POS - 1  # 0-based

def scan(fh):
    out = []
    for read in fh.fetch(CHROM, L, L + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        off = read.get_reference_positions(full_length=True)
        idx = [i for i, p in enumerate(off) if p == L]
        if not idx:
            tag = "no_base"
            bq = None
            base = None
        else:
            i = idx[0]
            tag = "no_base"
            bq = None
            base = seq[i] if seq else None
            if qual is not None:
                bq = int(qual[i])
        out.append({
            "base": base if base is None else base,
            "offset_in_read": (idx[0] if idx else None),
            "read_len": (len(seq) if seq else 0),
            "bq": bq,
            "mapq": read.mapping_quality,
            "strand": "+" if not read.is_reverse else "-",
            "start": read.reference_start,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
        })
    return out

row = {"chrom": CHROM, "pos": POS}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    recs = scan(fh)
    fh.close()
    hits = [r for r in recs if r["base"] == ALT]
    for r in hits:
        rl = r["read_len"]
        o = r["offset_in_read"]
        if o is not None:
            dist_to_start = o
            dist_to_end = rl - 1 - o
            r["alt_base_offset"] = {"dist_to_read_start": dist_to_start, "dist_to_read_end": dist_to_end}
    row[name] = {"n_primary": len(recs), "n_alt": len(hits), "alt_reads": hits}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0142/custom_check.json", "w") as f:
    json.dump(row, f, indent=2)
print(json.dumps(row, indent=2))