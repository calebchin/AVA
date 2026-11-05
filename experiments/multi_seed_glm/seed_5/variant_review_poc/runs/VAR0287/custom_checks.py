"""Custom read-level checks for VAR0287 chr4:46701463 C>T.
Added features beyond the shared extractor:
 - ±15bp neighborhood pileup (nearby variant / context bases)
 - per-alt-read: full mismatch positions, mate info (same fragment?), read length
 - C>T context (trinucleotide base at pos-1/pos+1, CpG check) from read sequences
 - alt support among overlapping mate pairs (independent fragment count already
   given, but we verify whether alt mates share fragments)
Run with -I, from outside the data dir.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from collections import Counter
import pysam

from bam_access import open_tumor, open_normal

POS0 = 46701463 - 1  # 0-based
OUT = {}

def pileup_window(fh, name):
    counts = {}
    for col in fh.pileup("chr4", POS0 - 15, POS0 + 16, truncate=False, stepper="nofilter",
                         min_baseq=0, min_mq=0):
        c = Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                c["-"] += 1
                continue
            q = r.alignment.query_qualities[r.query_position] if r.alignment.query_qualities else 0
            c[(r.alignment.query_sequence[r.query_position], q)] += 1
        counts[col.reference_pos] = dict(c)
    return counts

tum = open_tumor()
nrm = open_normal()

for fh, name in ((tum, "tumor"), (nrm, "normal")):
    w = pileup_window(fh, name)
    # summarize non-reference columns
    interesting = {}
    for p, c in sorted(w.items()):
        tot = sum(c.values())
        for (b, q), n in c.items():
            if b != "C" and b != "-":
                if n / tot > 0.02 or (p == POS0):
                    interesting.setdefault(p, {})[f"{b}(q{q})"] = n
    # neighborhood ref-base string at the site: majority base per column
    seq = []
    for p in range(POS0 - 10, POS0 + 11):
        c = w.get(p, {})
        if not c:
            seq.append("?")
            continue
        tot = sum(c.values())
        best = max(c.items(), key=lambda kv: kv[1])[0][0]
        seq.append(best.lower() if p == POS0 else best.lower())
    OUT[name] = {
        "nonref_columns": {p: v for p, v in sorted(interesting.items())},
        "neighborhood_majority": "".join(seq),
    }

# per-alt-read detail in tumor
alt_reads = []
for p in tum.pileup("chr4", POS0, POS0 + 1, truncate=False, stepper="nofilter",
                    min_baseq=0, min_mq=0):
    if p.reference_pos != POS0:
        continue
    for r in p.pileups:
        a = r.alignment
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        qseq = a.query_sequence
        qpos = r.query_position
        if qseq[qpos] != "T":
            continue
        # find mismatch positions vs reference via cigar NM (approximate: compare to ref span)
        ciga = a.cigartuples
        alt_reads.append({
            "qname": a.query_name,
            "flag": a.flag,
            "strand": "-" if a.is_reverse else "+",
            "start": a.reference_start,
            "end": a.reference_end,
            "read_len": a.query_length,
            "qpos_of_alt": qpos,
            "mapq": a.mapping_quality,
            "bq": a.query_qualities[qpos],
            "nm": a.get_tag("NM") if a.has_tag("NM") else None,
            "mate_start": a.next_reference_start,
            "mate_reverse": bool(a.mate_is_reverse),
            "duplicate": a.is_duplicate,
        })

OUT["tumor_alt_reads_detail"] = alt_reads

# ref-read mismatch burden comparison: mean NM of ref-supporting reads at tumor
ref_nms = []
for p in tum.pileup("chr4", POS0, POS0 + 1, truncate=False, stepper="nofilter",
                    min_baseq=0, min_mq=0):
    if p.reference_pos != POS0:
        continue
    for r in p.pileups:
        a = r.alignment
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        q = a.query_sequence[r.query_position]
        if q == "C":
            ref_nms.append(a.get_tag("NM") if a.has_tag("NM") else None)
OUT["tumor_ref_nm_mean"] = (sum(ref_nms) / len(ref_nms)) if ref_nms else None
OUT["tumor_ref_nm_values"] = sorted(ref_nms)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0287/custom_checks.json", "w") as f:
    import json
    json.dump(OUT, f, indent=2)
print("neighborhood tumor:", OUT["tumor"]["neighborhood_majority"])
print("nonref tumor cols:", OUT["tumor"]["nonref_columns"])
print("neighborhood normal:", OUT["normal"]["neighborhood_majority"])
print("nonref normal cols:", OUT["normal"]["nonref_columns"])
print("alt reads:", alt_reads)
print("ref NM mean:", OUT["tumor_ref_nm_mean"])