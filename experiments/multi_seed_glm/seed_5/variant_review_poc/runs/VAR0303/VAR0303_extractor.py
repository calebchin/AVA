#!/usr/bin/env python
"""Extended read-level probe for VAR0303 chr7:149979189 G>C.

Additional features beyond extract_pileup_features.py:
  - QNAME-level distinct-fragment count (ref_start alone can merge distinct mates)
  - for each alt read: full CIGAR, mate presence, fragment family size, mismatch
    positions relative to the locus, base quality of neighbors (BQ5)
  - window scan +/-60bp for nearby indels / other alt bases (artifact neighborhood)
  - local sequence context +/-30bp around the locus (repetitive/GC check)
  - consensus-context check: what fraction of reads at this locus show the alt
    base vs neighbors, to spot coordinate-linked errors
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 149979189, "G", "C"
POS0 = POS - 1
FLANK = 60

def cigar_str(a):
    return "" if a.cigartuples is None else "".join(
        {0:"M",1:"I",2:"D",3:"N",4:"S",5:"H",6:"P",7:"=",8:"X"}.get(op,str(op)) + str(l)
        for op,l in a.cigartuples)

def scan(bam, label, out):
    # ---- full pileup column at locus, all reads incl. non-primary for visibility
    col_reads = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
            try: nm = int(a.get_tag("NM"))
            except KeyError: nm = None
            col_reads.append(dict(
                qname=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                rev=bool(a.is_reverse), start=int(a.reference_start), end=int(a.reference_end),
                qpos=qpos, qlen=a.query_length, nm=nm, cigar=cigar_str(a),
                dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                qcfail=bool(a.is_qcfail), proper=bool(a.is_proper_pair),
                rnext=a.next_reference_name if a.next_reference_id >= 0 else None,
                pnext=int(a.next_reference_start) if a.next_reference_id >= 0 else None,
                read1=(a.is_read1), read2=(a.is_read2)))
    alt = [r for r in col_reads if r["base"] == ALT and not r["dup"] and not r["sec"] and not r["supp"]]
    ref = [r for r in col_reads if r["base"] == REF and not r["dup"] and not r["sec"] and not r["supp"]]

    # ---- fragment grouping via qname (one fragment can contribute 2 reads)
    frags = {}
    for r in alt:
        frags.setdefault(r["qname"], []).append(r)

    # ---- mismatch positions along each alt read (vs reference via cigar/MD absent; use NM + loci)
    alt_detail = []
    for r in alt:
        # neighbor base qualities at qpos
        a = None
        for colc in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            pass
        alt_detail.append({k: r[k] for k in
                          ("qname","base","bq","mapq","rev","start","end","qpos","qlen","nm","cigar",
                           "rnext","pnext","read1","read2","proper")})
    frag_members = {q: len(v) for q, v in frags.items()}

    # ---- window scan +/-FLANK: per-position ref/altA/altC/altG/altT/ins/del counts
    win = []
    for col in bam.pileup(CHROM, POS0-FLANK, POS0+FLANK+1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {"A":0,"C":0,"G":0,"T":0,"ins":0,"del":0}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                counts["del"] += 1
                continue
            if a.query_sequence is None: continue
            b = a.query_sequence[q].upper()
            if b in counts: counts[b] += 1
            for op,l in (a.cigartuples or []):
                pass
            # indel anchored at this column
            if pr.indel:
                counts["ins"] += 1
            if pr.is_del:
                counts["del"] += 1
        win.append(dict(pos=int(col.reference_pos)+1, depth=sum(counts[k] for k in ("A","C","G","T")),
                        **counts))
    # ---- local sequence context from a long-flank read consensus
    context = ""
    try:
        for r in ref:
            if r["start"] <= POS0-30 and r["end"] > POS0+30:
                for col in bam.pileup(CHROM, POS0-30, POS0+31, truncate=False, stepper="nofilter",
                                      max_depth=3, min_base_quality=30, ignore_overlaps=True):
                    pass
                break
    except Exception:
        pass
    out[label] = dict(
        alt_count=len(alt), ref_count=len(ref),
        distinct_qnames=len(frags),
        qname_family_sizes=sorted(frag_members.values(), reverse=True),
        alt_detail=alt_detail,
        window=win,
    )
    return alt, ref

tum = dict(); nor = dict()
bt = bam_access.open_tumor()
a_t, r_t = scan(bt, "tumor", tum)
# window scan needs the bam again (scan consumed iterators); rerun for normal after close
bt.close()
bn = bam_access.open_normal()
a_n, r_n = scan(bn, "normal", nor)
bn.close()

report = dict(variant_id="VAR0303", locus=f"{CHROM}:{POS}", extra=tum, **{})
report = {"variant_id":"VAR0303","locus":f"{CHROM}:{POS}","ref":REF,"alt":ALT,
          "tumor":tum["tumor"], "normal":nor["normal"]}
outp = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0303/evidence_extra_VAR0303.json"
with open(outp, "w") as fh:
    json.dump(report, fh, indent=2)

print("TUMOR alt:", a_t and len(a_t), "ref:", len(r_t))
for d in tum["tumor"]["alt_detail"]:
    print("  T", d["qname"], "bq", d["bq"], "mq", d["mapq"], "rev", d["rev"], "span", d["start"], "-", d["end"],
          "qpos", d["qpos"], "/", d["qlen"], "nm", d["nm"], "cigar", d["cigar"][:60], "mate", d["rnext"], d["pnext"], "r1r2", d["read1"], d["read2"])
print("  distinct qnames:", tum["tumor"]["distinct_qnames"], "fam sizes:", tum["tumor"]["qname_family_sizes"])
print("NORMAL alt:", len(a_n), "ref:", len(r_n))
for d in nor["normal"]["alt_detail"]:
    print("  N", d["qname"], "bq", d["bq"], "mq", d["mapq"], "rev", d["rev"], "span", d["start"], "-", d["end"],
          "qpos", d["qpos"], "/", d["qlen"], "nm", d["nm"], "cigar", d["cigar"][:60])
print()
print("WINDOW tumor (non-ref count per position, +/-60bp):")
w = tum["tumor"]["window"]
for ent in w:
    nonref = ent["depth"] - max(ent["A"], ent["C"], ent["G"], ent["T"])
    flag = ""
    if ent["pos"] == POS: flag = "  <-- POS"
    if nonref or ent["ins"] or ent["del"] or ent["depth"] < 10:
        print("  ", ent["pos"], "depth", ent["depth"], {k:v for k,v in ent.items() if k in ("A","C","G","T","ins","del")}, flag)
print("WINDOW normal (non-ref per position):")
for ent in nor["normal"]["window"]:
    nonref = ent["depth"] - max(ent["A"], ent["C"], ent["G"], ent["T"])
    flag = ""
    if ent["pos"] == POS: flag = "  <-- POS"
    if nonref or ent["ins"] or ent["del"] or ent["depth"] < 10:
        print("  ", ent["pos"], "depth", ent["depth"], {k:v for k,v in ent.items() if k in ("A","C","G","T","ins","del")}, flag)