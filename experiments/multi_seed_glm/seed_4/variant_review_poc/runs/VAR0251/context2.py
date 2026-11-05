#!/usr/bin/env python
"""Second-pass custom view for VAR0251: alt-read mismatch positions, wider context,
repeat periodicity, forward/re-forward (mate) agreement on alt fragments."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr9", 61533648 - 1
ALT_QNAMES = set([
    "K00139:315:HKKFGBBXX:5:2209:6866:35862",
    "K00139:315:HKKFGBBXX:7:1102:16752:4252",
    "K00139:315:HKKFGBBXX:1:2106:14936:29375",
    "K00139:315:HKKFGBBXX:5:1105:12672:43175",
    "K00139:315:HKKFGBBXX:5:1113:16714:41487".replace("6714", "6712"),  # keep original too below
    "K00139:315:HKKFGBBXX:5:1113:16752:41487",
])

tbam = bam_access.open_tumor()
nbam = bam_access.open_normal()

# wider reference context: walk ref reads spanning site, take longest
def ref_context(bam, half=80):
    best = None
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter"):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            rstart = aln.reference_start
            off = POS0 - rstart
            if 0 <= off < len(aln.query_sequence):
                lo, hi = max(0, off - half), min(len(aln.query_sequence), off + half + 1)
                seg = aln.query_sequence[lo:hi]
                if best is None or len(seg) > len(best[0]):
                    best = (seg, off - lo)
    return best

ctx = ref_context(tbam)
site = ctx[1]
seq = ctx[0]
# dinucleotide periodicity test: compare base at offset k vs k+2
match2 = sum(1 for i in range(site - 12, min(len(seq) - 2, site + 12)) if seq[i] == seq[i + 2])
tot2 = len(range(site - 12, min(len(seq) - 2, site + 12)))

# mismatch (and indel) positions along each alt read, plus its mate
alt_rows, mate_rows = [], []
for name, bam, sink in (("tumor", tbam, alt_rows), ("tumor_mate", tbam, mate_rows)):
    pass

def mismatches(aln, POS0):
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        pairs = []
    out = []
    for q, r, s in pairs:
        if r is None or q is None:
            out.append(dict(op="indel", ref=r, qlen_pos=q))
            continue
        qb = aln.query_sequence[q].upper()
        rb = s.upper()
        if qb != rb:
            bq = int(aln.query_qualities[q]) if aln.query_qualities else None
            out.append(dict(ref_pos=r, qpos=q, ref=rb, read=qb, bq=bq, dist_site=r - POS0))
    return out

seen = set()
for col in tbam.pileup(CHROM, POS0 - 200, POS0 + 250, stepper="nofilter",
                       max_depth=100000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.query_name in seen or aln.query_name not in ALT_QNAMES:
            continue
        if aln.is_secondary or aln.is_supplementary:
            continue
        seen.add(aln.query_name)
        row = dict(qname=aln.query_name, is_rev=aln.is_reverse, mapq=int(aln.mapping_quality),
                   rstart=aln.reference_start, rend=aln.reference_end,
                   mate_start=aln.next_reference_start, mate_rev=aln.mate_is_reverse,
                   mismatches=mismatches(aln, POS0))
        (alt_rows if aln.reference_start <= POS0 < aln.reference_end else mate_rows).append(row)

nbases = {}
for col in nbam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        if pr.query_position is None or pr.alignment.query_sequence is None:
            continue
        if pr.alignment.is_secondary or pr.alignment.is_supplementary:
            continue
        nbases.setdefault(pr.alignment.query_sequence[pr.query_position].upper(), []).append(
            (pr.alignment.query_name, int(pr.alignment.mapping_quality)))

out = dict(
    wider_context=dict(seq=seq, site_offset=ctx[1], dinuc_step2_match=f"{match2}/{tot2}"),
    alt_reads=alt_rows, mate_reads=mate_rows,
    normal_bases=nbases,
)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0251/context2.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2)[:8000])