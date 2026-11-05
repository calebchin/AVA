"""Second custom pass v2 for VAR0237: single window pileup (one network range).
  A. Alt read CIGARs + mate flags at the site.
  B. Per-position non-majority base counts across POS0-60..POS0+60 from ONE pileup pass.
  C. Reads overlapping the site that carry indels.
"""
import sys, json
from collections import defaultdict, Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr20", 29359345, "G", "T"
POS0 = POS - 1
W = 60

def cigar_str(a):
    return "".join(f"{l}{op}" for op, l in (a.cigartuples or []))

out = {}
for bam, label in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    pos_counts = defaultdict(lambda: defaultdict(int))
    site_reads = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if p == POS0 and not aln.is_duplicate:
                site_reads.setdefault(aln.query_name, aln)
            if aln.is_duplicate:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                pos_counts[p]["<NA>"] += 1
            else:
                pos_counts[p][aln.query_sequence[pr.query_position].upper()] += 1

    window = {}
    for p in sorted(pos_counts):
        rec = pos_counts[p]
        tot = sum(v for k, v in rec.items() if k != "<NA>")
        if not tot:
            continue
        top, topn = max(((k, v) for k, v in rec.items() if k != "<NA>"), key=lambda kv: kv[1])
        others = {k: v for k, v in rec.items() if k not in (top, "<NA>") and v > 0}
        window[p + 1] = dict(depth=tot, top=top, topn=topn, nonref=others, na=rec.get("<NA>", 0))

    alt_rows, indel_rows = [], []
    seen_names = Counter()
    site_reads_sorted = sorted(site_reads.values(), key=lambda a: -a.mapping_quality)
    dup_names = {}
    for aln in site_reads_sorted:
        seen_names[aln.query_name] += 1
    site_seen = set()
    for aln in site_reads_sorted:
        if aln.query_name in site_seen:
            continue
        site_seen.add(aln.query_name)
        cigar = cigar_str(aln)
        rows = dict(name=aln.query_name, cigar=cigar, mapq=aln.mapping_quality,
                    rev=aln.is_reverse, refstart=aln.reference_start, refend=aln.reference_end,
                    mate_start=aln.next_reference_start, mate_rev=aln.mate_is_reverse,
                    proper=aln.is_proper_pair, len=aln.query_length,
                    nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                    ins=sum(l for op, l in (aln.cigartuples or []) if op == 1),
                    dele=sum(l for op, l in (aln.cigartuples or []) if op == 2))
        indel_rows.append(rows) if any(op in (1, 2) for op, _ in (aln.cigartuples or [])) else None

    # alt subset: get base at site per primary read
    alts = []
    for aln in site_reads_sorted:
        if aln.is_duplicate or not aln.cigartuples:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b = aln.query_sequence[qp].upper()
                if b == ALT:
                    alts.append(dict(name=aln.query_name, cigar=cigar_str(aln), mapq=aln.mapping_quality,
                                     rev=aln.is_reverse, refstart=aln.reference_start,
                                     refend=aln.reference_end, mate_start=aln.next_reference_start,
                                     proper=aln.is_proper_pair, qlen=aln.query_length,
                                     nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                                     fwd_qs=min(qp, aln.query_length - 1 - qp)))
                break
    out[label] = dict(alts=alts, window=window, indel_rows=indel_rows,
                      dup_site_names={k: v for k, v in seen_names.items() if v > 2})
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0237/custom_checks2.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print("== TUMOR ALT READS ==")
print(json.dumps(out["tumor"]["alts"], indent=1, default=str))
print("dup site names:", out["tumor"]["dup_site_names"])
print("== TUMOR indel reads overlapping site ==")
print(json.dumps(out["tumor"]["indel_rows"], indent=1, default=str))
print("== TUMOR window positions with >2 nonref or alt-major ==")
for p, rec in out["tumor"]["window"].items():
    nonref_tot = sum(rec["nonref"].values())
    if rec["top"] != "G" or nonref_tot > 2:
        print(p, rec)
print("== TUMOR window: near-site (POS0-15..POS0+15) all ==")
for p in range(POS - 15, POS + 16):
    print(p, out["tumor"]["window"].get(p))