"""Custom probe for VAR0274 chr15:61397584 G>T.

Based on the shared extract_pileup_features.py; adds:
  1. OxoG-orientation view of alt reads: read1/read2, is_reverse, mate_reverse,
     whether the alt base is on the damaged-strand (G->T on forward-mapped reads
     = classic 8-oxoG signature).
  2. Alt-carrying mate check: does the mate of each alt read also support the alt?
  3. Local pileup context +/-3 bp (ref BQ/MQ of alt reads, any nearby alt signal).
  4. Position of the variant within the read pair (which end).
  5. Per-base quality of the alternate bases observed in a 10bp window on alt reads
     (context mismatch pattern to detect random sequencing noise).
"""
import sys, os, json, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 61397584, "G", "T"  # 1-based
POS0 = POS - 1

out = {}

W = 18

def window_strings(r, qpos):
    seq = r.query_sequence
    qual = r.query_qualities
    lo = max(0, qpos - W)
    hi = min(len(seq), qpos + W + 1)
    s = seq[lo:hi]
    s2 = "".join(("." if c == "T" else c) for c in s)  # highlight? no, keep raw here
    qs = " ".join(str(int(q)) for q in qual[lo:hi])
    # mark position of the variant base within the window
    idx = qpos - lo
    marked = s[:idx] + "[" + s[idx] + "]" + s[idx + 1:]
    return {"marked": marked, "quals": qs}

def probe(bam, tag):
    rec = {}
    alts = []
    segs = {}
    pileup = bam.pileup(CHROM, POS0, POS + 1, truncate=True, stepper="nofilter",
                        min_base_quality=0, max_depth=1000000, ignore_overlaps=False)
    for col in pileup:
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            r = pr.alignment
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or r.query_sequence is None:
                continue
            b = r.query_sequence[qpos].upper()
            q = int(r.query_qualities[qpos])
            qlen = r.query_length or len(r.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            d = dict(name=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
                     read1=r.is_read1, read2=r.is_read2, mate_rev=r.mate_is_reverse,
                     base=b, bq=q, mapq=r.mapping_quality, end_dist=end_dist, xpos=qpos,
                     start=r.reference_start, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                     cig=str(r.cigartuples))
            if b == ALT:
                d["seg"] = r
                d["window"] = window_strings(r, qpos)
                alts.append(d)
    rec["n_alt"] = len(alts)
    rec["alts"] = alts
    # mate check: does mate of each alt read also carry alt at POS (independent molecules?)
    mate_ok = []
    for d in alts:
        try:
            mates = [bam.mate(d["seg"])]
        except Exception:
            mates = []
        info = []
        for m in mates:
            if m.is_secondary or m.is_supplementary:
                continue
            b2 = q2 = None
            if m.reference_start <= POS0 and m.reference_end and m.reference_end > POS0 and not m.is_unmapped:
                for rp, qp in m.get_aligned_pairs(matches_only=True):
                    if rp == POS0:
                        b2 = m.query_sequence[qp]; q2 = m.query_qualities[qp]
            info.append(dict(mate_strand="+" if not m.is_reverse else "-", mate_base=b2, mate_bq=q2))
        mate_ok.append(info)
    rec["mates"] = mate_ok
    return rec

out["tumor"] = probe(open_tumor(), "tumor")
out["normal"] = probe(open_normal(), "normal")

# local context: alt counts at POS-3..POS+3 in tumor
bam = open_tumor()
ctx = []
for p in range(POS0 - 3, POS0 + 4):
    counts = collections.Counter()
    for pu in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         min_base_quality=0, max_depth=1000000, ignore_overlaps=False):
        if pu.reference_pos != p:
            continue
        nreads = 1
        for pus in pu.pileups:
            a = pus.alignment
            if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qp = pus.query_position
            b2 = a.query_sequence[qp].upper() if qp is not None and a.query_sequence is not None else None
            q2 = int(a.query_qualities[qp]) if qp is not None and a.query_qualities is not None else None
            if b2 is None:
                continue
            counts["%s:%d" % (b2, q2)] += 1
    ctx.append({"pos1": p + 1, "counts": dict(counts)})
out["context_tumor"] = ctx

def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items() if k != "seg"}
    if isinstance(o, list):
        return [_clean(v) for v in o]
    return o

out = _clean(out)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_out.json"), "w") as f:
    json.dump(out, f, indent=1)

print("TUMOR n_alt=", out["tumor"]["n_alt"])
for d, mates in zip(out["tumor"]["alts"], out["tumor"]["mates"]):
    print(" ALT", d["strand"], "read1" if d["read1"] else "read2", "mate_rev=", d["mate_rev"],
          "bq=", d["bq"], "mq=", d["mapq"], "end_dist=", d["end_dist"], "xpos=", d["xpos"],
          "nm=", d["nm"], "cig=", d["cig"], "start=", d["start"], "name=", d["name"])
n = out["normal"]
print("NORMAL n_alt=", n["n_alt"])
print("CONTEXT tumor +/-3bp:", ctx)
print()
for d in out["tumor"]["alts"]:
    print("-" * 60)
    print(d["name"], "start=", d["start"], "cig=", d["cig"], "nm=", d["nm"])
    print("  ", d["window"]["marked"])
    print("   quals:", d["window"]["quals"])
print()
for info in out["tumor"]["mates"]:
    print(" mates:", [(m["mate_strand"], m["mate_base"], m["mate_bq"]) for m in info if m])