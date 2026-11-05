import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 84967431, "G", "A"  # 1-based
p0 = POS - 1

out = {"variant_id": "VAR0158", "extra_features": {}}

def windows(handle):
    """Aligned ±10bp query windows around the locus for primary MQ60 reads."""
    wins = []
    for r in handle.fetch(CHROM, p0, p0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.mapping_quality < 60 or r.query_sequence is None:
            continue
        blocks = []
        rpos = r.reference_start; qpos = 0
        for op, l in (r.cigartuples or []):
            if op in (0, 7, 8):
                blocks.append((rpos, rpos + l, qpos)); rpos += l; qpos += l
            elif op == 1: qpos += l
            elif op in (2, 3): rpos += l
            elif op == 4: qpos += l
        for s, e, qs in blocks:
            if s <= p0 < e:
                off = p0 - s
                lo = max(qs, qs + off - 10)
                hi = min(qs + r.query_length, qs + off + 11) if False else min(qs + (e - s), qs + off + 11)
                # query span for this block in reference coords
                ref_lo = s + (lo - qs); ref_hi = s + (hi - qs)
                seq = r.query_sequence[lo:hi]
                wins.append({"ref_start": ref_lo, "seq": seq, "read_len": r.query_length,
                             "aln_ref_start": r.reference_start, "strand": "-" if r.is_reverse else "+"})
                break
    return wins

tumor = open_tumor(); normal = open_normal()
tw = windows(tumor); nw = windows(normal)

# consensus flanking sequence from tumor windows (base at each offset by majority)
offs = range(-10, 11)
cons = {}
for o in offs:
    c = collections.Counter()
    for w in tw:
        i = p0 + o - w["ref_start"]
        if 0 <= i < len(w["seq"]):
            c[w["seq"][i]] += 1
    if c:
        cons[o] = (c.most_common(1)[0][0], c.most_common(1)[0][1])
out["extra_features"]["context_consensus_p0"] = cons.get(0)
# trim to the contiguous stretch around p0 with support
ctx = "".join(cons.get(o, ("-",))[0] for o in offs)
out["extra_features"]["context_minus10_to_plus10"] = ctx

# alt-read read-cycle position (fraction along read) and absolute cycle for tumor alt reads
alt_rows = []
for r in tumor.fetch(CHROM, p0, p0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.mapping_quality < 60 or r.query_sequence is None:
        continue
    if not r.has_tag("NM") or r.get_tag("NM") > 2:
        continue
    rpos = r.reference_start; qpos = 0; base_at_p0 = None
    for op, l in (r.cigartuples or []):
        if op in (0, 7, 8):
            if rpos <= p0 < rpos + l:
                base_at_p0 = (qpos + (p0 - rpos), r.query_length)
            rpos += l; qpos += l
        elif op == 1: qpos += l
        elif op in (2, 3): rpos += l
        elif op == 4: qpos += l
    if base_at_p0 is None: continue
    qidx, qlen = base_at_p0
    b = r.query_sequence[qidx]
    bq = r.query_qualities[qidx] if r.query_qualities else None
    if b == ALT:
        alt_rows.append({"cycle_1based": qidx + 1, "read_len": qlen,
                         "cycle_frac": round((qidx + 1) / qlen, 3), "bq": bq,
                         "cycle_from_end": min(qidx, qlen - 1 - qidx),
                         "start": r.reference_start, "strand": "-" if r.is_reverse else "+"})
out["extra_features"]["tumor_alt_read_cycles"] = alt_rows

# co-occurring mismatches on the 9 tumor alt reads within +-50bp (misalignment/context check)
# use MD-like reconstruction via query against blocks is complex; instead count NM>1 (already) and
# check whether any alt read fails MQ60 or is a duplicate
nn = sum(1 for r in tumor.fetch(CHROM, p0, p0 + 1)
         if not (r.is_unmapped or r.is_secondary or r.is_supplementary) and r.mapping_quality >= 60)
out["extra_features"]["tumor_primary_MQ60_depth_own_count"] = nn

# normal: any alt base at all from own recount, and its max base quality
nalt = []
for r in normal.fetch(CHROM, p0, p0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.mapping_quality < 20 or r.query_sequence is None: continue
    rpos = r.reference_start; qpos = 0
    for op, l in (r.cigartuples or []):
        if op in (0, 7, 8):
            if rpos <= p0 < rpos + l:
                b = r.query_sequence[qpos + (p0 - rpos)]
                bq = r.query_qualities[qpos + (p0 - rpos)] if r.query_qualities else None
                if b not in (REF,):
                    nalt.append({"base": b, "bq": bq, "mq": r.mapping_quality})
            rpos += l; qpos += l
        elif op == 1: qpos += l
        elif op in (2, 3): rpos += l
        elif op == 4: qpos += l
out["extra_features"]["normal_nonref_reads_own_recount"] = nalt

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0158/extra_features_VAR0158.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out["extra_features"], indent=2)[:4000])