#!/usr/bin/env python
"""Targeted checks for VAR0008. Evidence only."""
import json, os, sys, statistics as st, collections
import pysam
S = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
if S not in sys.path:
    sys.path.insert(0, S)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

CHROM, POS1, REF, ALT = "chr5", 132982237, "A", "G"
POS0 = POS1 - 1

def md_mismatches(start, md):
    """[(refpos1based, refletter)] for MD tag mismatches."""
    out = []; pos = start; i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num = ""
            while i < len(md) and md[i].isdigit():
                num += md[i]; i += 1
            pos += int(num); continue
        if c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            pos += (j - i - 1); i = j; continue
        out.append((pos, c.upper())); pos += 1; i += 1
    return out

res = {}
for label in ("tumor", "normal"):
    bam = bam_access.open_tumor() if label == "tumor" else bam_access.open_normal()

    # 1) orientation check on the qpos==0 read (tumor only)
    orient = {}
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.reference_start + 1 == 132982237 and aln.query_name.startswith("K00139:315:HKKFGBBXX:3:1225:3821"):
            md = aln.get_tag("MD")
            # find via MD the ref pos of the mismatch and compare base directly
            mm = md_mismatches(aln.reference_start + 1, md)
            seq_store = aln.query_sequence
            orient = dict(qname=aln.query_name, is_rev=aln.is_reverse,
                          md=md, md_mismatch_list=mm, qlen=aln.query_length,
                          stored_first_10=seq_store[:10], stored_last_10=seq_store[-10:])
            # if is_reverse: stored base at index k pairs with ref at (ref_end -1 - k) via complement
            if aln.is_reverse:
                ref_end = aln.reference_end  # exclusive
                comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
                # which stored index pairs with ref pos 132982237?
                k = ref_end - 1 - POS0
                orient["stored_idx_pairing_237"] = k
                orient["stored_base_at_k"] = seq_store[k] if 0 <= k < len(seq_store) else None
                orient["complement_matches_MD"] = (comp.get(seq_store[k]) == "A") if k is not None else None
                # alt candidate index if qpos were measured ref-forward: POS0 - reference_start
                k2 = POS0 - aln.reference_start
                orient["fwd_idx_pairing_237"] = k2
                orient["stored_base_at_k2"] = seq_store[k2] if 0 <= k2 < len(seq_store) else None
            break
    res[f"{label}_orientation_read3"] = orient

    # 2) per-read stats for reads spanning the site
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            qpos = pr.query_position
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            meanq = round(float(sum(aln.query_qualities) / len(aln.query_qualities)), 1) if aln.query_qualities is not None else None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            rows.append(dict(qname=aln.query_name, is_rev=aln.is_rev if hasattr(aln, "is_rev") else aln.is_reverse,
                             base=aln.query_sequence[qpos].upper(), bq=bq, mean_bq=meanq,
                             mapq=int(aln.mapping_quality), qlen=aln.query_length,
                             start=int(aln.reference_start) + 1, end=int(aln.reference_end),
                             nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                             md=md, dup=aln.is_duplicate))
    rows = [r for r in rows if not r["dup"]]
    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    res[f"{label}_readlen"] = dict(
        rev_readlens=sorted(r["qlen"] for r in ref if r["is_rev"]),
        fwd_readlens=sorted(r["qlen"] for r in ref if not r["is_rev"]),
        alt_readlens=sorted(r["qlen"] for r in alt),
        n_rev=len([r for r in ref if r["is_rev"]]), n_fwd=len([r for r in ref if not r["is_rev"]]))
    res[f"{label}_quality"] = dict(
        alt_meanbq_per_read=[(r["qname"][-14:], r["bq"], r["mean_bq"]) for r in alt],
        ref_meanbq_median=round(float(st.median([r["mean_bq"] for r in ref])), 1),
        ref_meanbq_min=round(min(r["mean_bq"] for r in ref), 1),
        ref_meanbq_mean=round(float(st.mean([r["mean_bq"] for r in ref])), 1))
    res[f"{label}_alt_md"] = [dict(qname=r["qname"], start=r["start"], end=r["end"], qlen=r["qlen"],
                                   md=r["md"], nm=r["nm"], bq=r["bq"], mean_bq=r["mean_bq"]) for r in alt]

    # 3) mismatch inventory within +/-60bp: how clustered are G-at-A errors?
    lo, hi = POS0 - 60, POS0 + 60
    mm_by = collections.defaultdict(list)   # refpos -> list of (strand, stored_bq_of_mismatch? via qual at qpos)
    depthA = {}
    for aln in bam.fetch(CHROM, lo, hi):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or not aln.has_tag("MD"):
            continue
        for rp, rb in md_mismatches(aln.reference_start + 1, aln.get_tag("MD")):
            if lo + 1 <= rp <= hi and rb in "ACGT":
                # bq of the mismatched stored base: reverse reads need index mapping
                seqq = aln.query_sequence
                if aln.is_reverse:
                    k = aln.reference_end - 1 - (rp - 1)
                else:
                    k = (rp - 1) - aln.reference_start
                if 0 <= k < len(seqq) and aln.query_qualities is not None:
                    bqv = int(aln.query_qualities[k])
                    obs = seqq[k]
                else:
                    bqv = None; obs = None
                mm_by[rp].append(dict(sample=label, strand="-" if aln.is_reverse else "+",
                                      ref=rb, obs=obs, bq=bqv))
        # simple per-position depth for positions that have A in ref? unknown ref seq; use mode of pileup
    res[f"{label}_mismatch_inventory"] = {str(p): v for p, v in sorted(mm_by.items())}
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0008/targeted.json", "w") as fh:
    json.dump(res, fh, indent=1)

print(json.dumps({k: v for k, v in res.items() if "orientation" in k}, indent=1))
for label in ("tumor", "normal"):
    print(f"== {label}: read lengths =="); print(json.dumps(res[f"{label}_readlen"]))
    print(f"== {label}: quality =="); print(json.dumps(res[f"{label}_quality"]))
    print(f"== {label}: mismatch inventory +/-60bp (each entry: strand,ref->obs,bq) ==")
    for p, v in sorted(res[f"{label}_mismatch_inventory"].items(), key=lambda x: int(x[0])):
        s = " ".join(f"{m['strand']}{m['ref']}>{m['obs']},Q{m['bq']}" for m in v)
        print(f"   {p}: {s}")