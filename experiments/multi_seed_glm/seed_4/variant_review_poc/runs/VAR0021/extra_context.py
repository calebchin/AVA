"""VAR0021 custom read-level context: mismatch neighborhoods + normal 'other' base.
Read-only; uses shared bam_access helper from scripts dir."""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr12", 3563112, "T", "A"
POS0 = POS1 - 1
WIN = 60  # context window each side

out = {"locus": f"{CHROM}:{POS1}"}

def fetch_window(bam, tag):
    recs = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        # aligned pairs -> ref pos to query base
        mism = []  # (refpos, qbase, bq)
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            if b != "N":
                bq = aln.query_qualities[qp] if aln.query_qualities is not None else None
                mism.append((rp, b, bq))
        base_here = bq_here = None
        qpos_here = None
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base_here = aln.query_sequence[qp].upper()
                qpos_here = qp
                bq_here = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
        recs.append({
            "qname": aln.query_name, "rev": aln.is_reverse,
            "mapq": aln.mapping_quality, "start": int(aln.reference_start),
            "end": int(aln.reference_end) if aln.reference_end else None,
                        "qpos_here": qpos_here, "qlen": aln.query_length,
            "base": base_here, "bq": bq_here,
            "nm": (int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
            "mism": mism,
        })
    return recs

tb = bam_access.open_tumor()
nb = bam_access.open_normal()
t = fetch_window(tb, "tumor")
n = fetch_window(nb, "normal")
tb.close(); nb.close()

out["tumor_n_reads_window"] = len(t)
out["normal_n_reads_window"] = len(n)

# 1. bases at the locus in the normal's 'other' read
out["normal_nonref_bases"] = [
    {"qname": r["qname"], "base": r["base"], "bq": r["bq"], "mapq": r["mapq"],
     "rev": r["rev"], "end_dist": min(r["qpos_here"], r["qlen"]-1-r["qpos_here"]) if r["qpos_here"] is not None else None}
    for r in n if r["base"] not in (REF, ALT) and r["base"] is not None]

# 2. For each alt-supporting tumor read: list every mismatch in window with refpos, base, bq
out["tumor_alt_reads_detail"] = []
for r in t:
    if r["base"] == ALT:
        m = [dict(refpos=p+1, ref_dist=p-POS0, base=b, bq=bb) for p, b, bb in r["mism"]
             if abs(p-POS0) <= WIN]
        out["tumor_alt_reads_detail"].append({
            "qname": r["qname"], "strand": "-" if r["rev"] else "+", "mapq": r["mapq"],
            "nm": r["nm"], "start": r["start"], "end": r["end"],
            "qpos_here": r["qpos_here"], "qlen": r["qlen"],
            "end_dist": min(r["qpos_here"], r["qlen"]-1-r["qpos_here"]),
            "window_mismatches": m})

# 3. Ref-read mismatch profile near locus: mismatches within +-10 of locus (systematic local error?)
for tag, arr in (("tumor", t), ("normal", n)):
    near = collections.Counter()
    for r in arr:
        if r["base"] != REF:
            continue
        for p, b, bb in r["mism"]:
            d = p - POS0
            if abs(d) <= 10:
                near[(d, b, bb)] += 1
    out[f"{tag}_refread_mismatch_near"] = [
        dict(dist=d, base=b, bq=bb, count=c) for (d, b, bb), c in sorted(near.items())]

# 4. per-position ref/alt/other counts +-5 around locus (neighbor variant context)
for tag, arr in (("tumor", t), ("normal", n)):
    perc = {}
    for d in range(-5, 6):
        rp = POS0 + d
        c = collections.Counter()
        for r in arr:
            for p, b, bb in r["mism"]:
                if p == rp:
                    c[b] += 1
                    if b != REF:
                        perc.setdefault(d, []).append(dict(base=b, bq=bb, qname=r["qname"]))
        perc.setdefault(d, [])
    out[f"{tag}_locus_nonref_by_offset"] = {str(d): perc[d] for d in range(-5, 6)}

# 5. sequence context: ref reads' consensus bases +-3 around locus (homopolymer check)
def consensus(arr, off):
    c = collections.Counter()
    rp = POS0 + off
    for r in arr:
        for p, b, bb in r["mism"]:
            if p == rp:
                c[(b, bb)] += 1
    return c.most_common(3)
out["context_notes"] = {f"offset_{d}": {"tumor": consensus(t, d), "normal": consensus(n, d)}
                        for d in range(-3, 4)}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0021/extra_context.json", "w") as f:
    json.dump(out, f, indent=2)

# compact summary
print("normal non-ref bases:", out["normal_nonref_bases"])
print("tumor alt reads detail:")
for r in out["tumor_alt_reads_detail"]:
    print(" ", r["qname"], r["strand"], "mapq", r["mapq"], "nm", r["nm"],
          "end_dist", r["end_dist"], "start", r["start"])
    for m in r["window_mismatches"]:
        print("    refpos", m["refpos"], "dist", m["ref_dist"], "base", m["base"], "bq", m["bq"])
print("tumor ref-read mismatches near locus:", out["tumor_refread_mismatch_near"])
print("normal ref-read mismatches near locus:", out["normal_refread_mismatch_near"])
print("tumor nonref by offset:", {k: [(x["base"], x["bq"]) for x in v] for k, v in out["tumor_locus_nonref_by_offset"].items()})
print("normal nonref by offset:", {k: [(x["base"], x["bq"]) for x in v] for k, v in out["normal_locus_nonref_by_offset"].items()})