#!/usr/bin/env python
"""Custom close-up inspection for VAR0181 chr13:45114780 T>C.
Modified features vs shared extractor:
  1. per-mismatch positions on every read carrying ALT at the site (tumor+normal)
  2. mismatch (non-ref base) burden +/-30bp around the site, per sample
  3. nearby alt bases (candidate nearby SNVs) in the window, per sample
  4. alt-read details: qname, cigar, mate info, start/end
"""
import sys, os, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr13", 45114780, "T", "C"
POS0 = POS1 - 1
WIN = 30

out = {}

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    rec = {"alt_reads": [], "window_mismatch_profile": [], "nearby_nonref": {}}
    # reads overlapping the site
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        seq = aln.query_sequence
        if seq is None:
            continue
        pairs = aln.get_aligned_pairs(matches_only=True)
        qpos = None
        for q, r in pairs:
            if r == POS0:
                qpos = q
                break
        if qpos is None:
            continue
        base = seq[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        if base != ALT:
            continue
        # list all mismatches vs reference (recompute ref base from MD or pairs)
        md = None
        try:
            md = aln.get_tag("MD")
        except KeyError:
            pass
        mismatches = []
        if md is not None:
            refseq_len = aln.reference_end - aln.reference_start
            rpos = aln.reference_start
            num = ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c; i += 1; continue
                if c.isalpha():
                    n = int(num) if num else 0
                    num = ""
                    rpos += n
                    # locate query pos
                    for q, r in pairs:
                        if r == rpos:
                            mismatches.append({"rpos1": rpos + 1,
                                               "ref": c.upper(),
                                               "alt": seq[q].upper(),
                                               "qoff": q,
                                               "qlen": aln.query_length})
                    rpos += 1
                    i += 1; continue
                if c == "^":
                    i += 2  # skip inserted ref base after ^ (deletion); length unknown, stop simplistic
                    # crude: consume until next alpha/digit
                    while i < len(md) and not (md[i].isalpha() and md[i] != "^") and not md[i].isdigit():
                        i += 1
                    rpos += 0
                    continue
                i += 1
        mismatches.sort(key=lambda m: m["rpos1"])
        # distance of variant site from read ends
        qlen = aln.query_length or len(seq)
        end_dist = min(qpos, qlen - 1 - qpos)
        rec["alt_reads"].append({
            "qname": aln.query_name, "flag": aln.flag, "is_rev": aln.is_reverse,
            "mapq": int(aln.mapping_quality), "bq_at_site": bq,
            "cigar": aln.cigarstring, "start1": aln.reference_start + 1,
            "end1": aln.reference_end, "qlen": qlen, "end_dist": end_dist,
            "nm": (lambda t: int(t) if t is not None else None)(
                next((aln.get_tag(t) for t in ("NM",) if aln.has_tag(t)), None)),
            "softclip": sum(l for op, l in aln.cigartuples if op == 4) if aln.cigartuples else 0,
            "mismatches": mismatches,
            "proper_pair": aln.is_proper_pair,
            "mate_start": aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
        })
    # window mismatch profile: count non-ref (non-T) reads at each nearby position
    ref_win = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=True,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        ref_win[p + 1] = counts
    # summarize: positions with any non-dominant base above small count
    nonref = {}
    for p, counts in ref_win.items():
        if not counts:
            continue
        tot = sum(counts.values())
        dominant = max(counts.values())
        # ignore position of our variant (we know it)
        if p == POS1:
            nonref[p] = counts
            continue
        if tot - dominant > 1:
            nonref[p] = counts
    rec["nonref_gt1_elsewhere"] = nonref
    rec["pileup_at_site"] = ref_win.get(POS1)
    out[label] = rec
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0181/alt_read_detail.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))