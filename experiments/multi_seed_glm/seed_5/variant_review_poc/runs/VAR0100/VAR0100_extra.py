"""Custom read-level inspection for VAR0100 chr16:4764292 A>G.

Adds to the shared extractor:
  - which read end the alt base falls near (left/right), read lengths
  - per-read sequence context +/-10bp around the variant position
  - per-cycle position of the alt base within the read
  - neighboring pileup composition in a +/-10bp window (any other noisy columns)
  - mate coordinates / flags for alt reads
  - ref-read end-distance distribution for comparison
"""
import sys, json, os
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr16", 4764292, "A", "G"
POS0 = POS - 1  # 0-based

out = {}


def reads_at(bam):
    return [r for r in bam.fetch(CHROM, POS0 - 5, POS0 + 6) if not r.is_unmapped]


def align_end_dist(r, pos0):
    """Distance from pos0 to nearest aligned end of this read, 0-based.
    Returns (dist_to_start, dist_to_end) in aligned-ref bp."""
    # find ref position offsets
    if not (r.reference_start <= pos0 < r.reference_end):
        return None
    return (pos0 - r.reference_start, r.reference_end - 1 - pos0)  # in ref bp


for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = reads_at(bam)
    info = []
    for r in reads:
        if r.reference_start <= POS0 < r.reference_end:
            # mapping handled below via cigartuples
            # map ref pos0 -> read offset (query index) walking the cigartuples
            qpos = None
            refp = r.reference_start
            qi = 0
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):  # M, =, X
                    if refp <= POS0 < refp + ln:
                        qpos = qi + (POS0 - refp)
                        break
                    refp += ln
                    qi += ln
                elif op in (1, 2, 3, 4):  # I, D, N, S advance
                    if op in (2, 3):
                        refp += ln
                    if op in (1, 4):
                        qi += ln
                elif op == 5:
                    qi += ln
                elif op == 6:
                    pass
                else:
                    break
            if qpos is None:
                continue
            seq = r.query_sequence
            qual = r.query_qualities
            base = seq[qpos] if qpos < len(seq) else "?"
            bq = int(qual[qpos]) if qual is not None and qpos < len(qual) else -1
            d_start, d_end = align_end_dist(r, POS0)
            n_align = r.reference_end - r.reference_start
            rec = dict(
                name=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
                mapq=r.mapping_quality, read_len=len(seq),
                d_start=d_start, d_end=d_end, read_cycle=qpos,  # query index
                base=base, bq=bq, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                softclip_l=None if not r.cigartuples or r.cigartuples[0][0] != 4 else r.cigartuples[0][1],
                softclip_r=None if not r.cigartuples or r.cigartuples[-1][0] != 4 else r.cigartuples[-1][1],
                mate_ref=r.next_reference_name if r.is_paired else None,
                mate_pos=r.next_reference_start + 1 if r.is_paired else None,
                start=r.reference_start + 1,
                proper=r.is_proper_pair, dup=r.is_duplicate, sec=r.is_secondary or r.is_supplementary,
                context10=("seq=%s bq=%s" % (
                    seq[max(0, qpos - 10):qpos + 11] or "",
                    ",".join(str(int(q)) for q in (qual[max(0, qpos - 10):qpos + 11] if qual else [])))),
            )
            info.append(rec)
    # pileup composition in +/-10 window
    window = []
    BAD = 0x4 | 0x100 | 0x200 | 0x400  # unmapped, secondary, qc-fail, duplicate
    for wpos in range(POS0 - 10, POS0 + 11):
        counts = {}
        d = 0
        for pileupcol in bam.pileup(CHROM, wpos, wpos + 1, truncate=True,
                                    stepper="nofilter", min_base_quality=0,
                                    flag_filter=BAD):
            for pr in pileupcol.pileups:
                if pr.is_del or pr.is_refskip:
                    d += 1
                    continue
                b = pr.alignment.query_sequence[pr.query_position]
                counts[b] = counts.get(b, 0) + 1
        if d:
            counts["del"] = d
        window.append({"pos": wpos + 1, "counts": counts})
    out[sample] = {"alt_reads": info, "window": window}
    # summary: base identity distribution at site
    site = out[sample]["window"][10]
    out[sample]["site_counts"] = site["counts"]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0100/extra_evidence.json", "w") as f:
    json.dump(out, f, indent=1)

# human-readable digest
for sample in ("tumor", "normal"):
    print("=== %s ===" % sample)
    for rec in out[sample]["alt_reads"]:
        print("  %s strand=%s mapq=%s len=%d d_start=%d d_end=%d cycle=%d/%d base=%s bq=%d nm=%s sc=%s start=%d mate=%s:%s prop=%s dup=%s" % (
            rec["name"], rec["strand"], rec["mapq"], rec["read_len"], rec["d_start"], rec["d_end"],
            rec["read_cycle"], rec["read_len"], rec["base"], rec["bq"], rec["nm"], rec["softclip_l"],
            rec["start"], rec["mate_ref"], rec["mate_pos"], rec["proper"], rec["dup"]))
        print("      ctx:", rec["context10"][:120])
    print("  site counts:", out[sample]["site_counts"])
    print("  window:")
    for w in out[sample]["window"]:
        print("    %d %s" % (w["pos"], w["counts"]))