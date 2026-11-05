"""Custom follow-up for VAR0319 chr7:150016450 A>C.

Based on shared extract_pileup_features.py (not modified there). Adds:
  - full per-read mismatch positions for the 5 tumor alt reads (is the C an
    isolated mismatch or one of a cluster of nearby mismatches?)
  - reference-context check: base composition of tumor pileup at +/-1 bp
  - normal alt read detail (MQ/strand/start)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, POS0 = "chr7", 150016450, 150016449  # 0-based
ALT, REF = "C", "A"

def analyse(handle, name):
    alts, refs = [], []
    comp_m1 = collections.Counter(); comp_p1 = collections.Counter()
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # find query offset of POS
        qpos = r.query_position  # last aligned base <= POS... need exact
        # use get_aligned_pairs with matches_only
        off = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS:
                off = qp
                break
        if off is None:
            continue
        base = seq[off].upper()
        entry = {"name": name, "start": r.reference_start, "strand": "+" if not r.is_reverse else "-",
                 "mapq": r.mapping_quality, "base": base,
                 "mismatch_offsets": []}
        # mismatch positions relative to query offset (aligned pairs where bases differ)
        if base == ALT:
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                rb = handle.reference_sequence  # not standard; skip
                entry["mismatch_offsets"] = "see_below"
            alts.append(entry)
        else:
            refs.append(entry)
    return alts, refs

def detail(handle, name):
    out = []
    for r in handle.fetch(CHROM, POS0 - 200, POS0 + 200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        pairs = r.get_aligned_pairs(matches_only=True)
        off = None
        for qp, rp in pairs:
            if rp == POS0:
                off = qp
                break
        if off is None:
            continue
        seq = r.query_sequence
        if seq is None or off >= len(seq):
            continue
        base = seq[off].upper()
        if base != ALT:
            # keep a couple of ref reads for contrast
            continue
        # reference sequence via aligned pairs: use r.get_forward_sequence vs reference? pysam gives reference through ref seq only if we had fasta.
        # Instead: map each query base to its ref pos; mismatches are unknown without ref.
        # Use MD tag if present: gives mismatch positions in ref coords.
        md = r.get_tag("MD") if r.has_tag("MD") else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        out.append({
            "name": name, "qname": r.query_name, "start": r.reference_start + 1,
            "strand": "-" if r.is_reverse else "+", "mapq": r.mapping_quality,
            "bq_at_alt": r.query_qualities[off],
            "read_len": r.query_length,
            "dist_to_left_end": off, "dist_to_right_end": r.query_length - off - 1,
            "MD": md, "NM": nm,
        })
    return out

with open_tumor() as t, open_normal() as n:
    tumor_alt = detail(t, "tumor")
    normal_alt = detail(n, "normal")

# base composition around the site among REF reads (context)
def context(handle):
    c = {}
    for delta, label in ((-1, "minus1"), (1, "plus1")):
        cnt = collections.Counter()
        for r in handle.fetch(CHROM, POS0 + delta, POS0 + delta + 1):
            if r.is_duplicate or r.is_secondary or r.is_supplementary:
                continue
            o = None
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == POS0 + delta:
                    o = qp
                    break
            if o is None:
                continue
            s = r.query_sequence
            if s is None or o >= len(s):
                continue
            cnt[s[o].upper()] += 1
        c[label] = dict(cnt)
    return c

with open_tumor() as t, open_normal() as n:
    ctx = {"tumor": context(t), "normal": context(n)}

result = {
    "alt_read_detail": tumor_alt + normal_alt,
    "context_composition": ctx,
}
print(json.dumps(result, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0319/custom_checks.json", "w") as f:
    json.dump(result, f, indent=2)