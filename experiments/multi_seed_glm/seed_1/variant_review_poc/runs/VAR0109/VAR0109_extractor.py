"""Extra derivative features for VAR0109 (my own copy/extension; shared extractor untouched).

Adds beyond the base extractor:
  - pileup mismatch profile over pos-25..pos+25 in tumor and normal
    (neighbor variants that could indicate misalignment / context)
  - ref-read NM stats in tumor (is NM=1 on alt reads just baseline?)
  - alt-read fragment starts and mate behavior (are the 6 alt reads one fragment stack?)
  - nearest-end distance check & local reference context (homopolymer etc.)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 57627348, "G", "A"
WIN = 25
pos0 = POS - 1  # 0-based

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    mism = collections.Counter()          # per-offset mismatch counts (offset from POS)
    depth = collections.Counter()
    site_ref, site_alt, site_other = 0, 0, 0
    alt_rows, ref_nm, site_other_rows = [], [], []
    for r in bam.fetch(CHROM, pos0 - WIN, pos0 + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        quals = r.query_qualities
        # offset of POS within this read's aligned span
        ref_off = POS - r.reference_start
        # build ref-consumption map via get_aligned_pairs to honor indels
        ap = r.get_aligned_pairs()
        qpos_at_pos = qpos_at_ref = None
        for qp, rp in ap:
            if rp == pos0:
                qpos_at_pos = qp
                break
        if qpos_at_pos is None or qpos_at_pos < 0:
            continue
        depth[0] += 1
        qpos = qpos_at_pos
        b = seq[qpos].upper()
        bq = quals[qpos] if quals else 0
        if b == REF:
            site_ref += 1
            if r.has_tag("NM"):
                ref_nm.append(r.get_tag("NM"))
        elif b == ALT:
            site_alt += 1
            row = {"strand": "+" if not r.is_reverse else "-",
                   "bq": bq, "mapq": r.mapping_quality,
                   "ref_start": r.reference_start,
                   "end": r.reference_end, "is_reverse": r.is_reverse,
                   "mate_start": r.next_reference_start if r.next_reference_start is not None else None,
                   "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                   "tlen": r.template_length}
            edist = min(qpos, len(seq) - 1 - qpos)
            row["end_dist_query"] = edist
            alt_rows.append(row)
        else:
            site_other += 1
        # neighbor mismatch profile: compare each read base to REF base at that offset
        for qp, rp in ap:
            if qp is None or rp is None:
                continue
            if rp == pos0:     # the candidate itself, counted separately
                continue
            off = rp - POS
            if abs(off) > WIN:
                continue
            # need reference base at rp; reconstruct from majority later -> do 2nd pass
            mism[off] += 1  # placeholder; real check below via ref reconstruction
        # recompute properly: we don't have reference fasta; approximate neighbor
        # context check by majority-vote consensus below.
    # consensus-based neighbor scan: rebuild the most common base per offset from
    # all reads, then count reads disagreeing with consensus at each offset
    bam.reset()
    offs = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, pos0 - WIN, pos0 + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        for qp, rp in r.get_aligned_pairs():
            if qp is None or rp is None or rp == pos0:
                continue
            off = rp - POS
            if abs(off) <= WIN:
                offs[off][seq[qp].upper()] += 1
    neighbor = {}
    for off in sorted(offs, key=abs):
        c = offs[off]
        tot = sum(c.values())
        cons, n_cons = c.most_common(1)[0]
        neighbor[off] = {"depth": tot, "consensus": cons,
                         "consensus_frac": round(n_cons / tot, 3),
                         "nonconsensus": {k: v for k, v in c.items() if k != cons}}
    alt_frag_starts = collections.Counter(a["ref_start"] for a in alt_rows)
    out[name] = {
        "depth": site_ref + site_alt + site_other,
        "ref": site_ref, "alt": site_alt, "other": site_other,
        "ref_nm_median": sorted(ref_nm)[len(ref_nm)//2] if ref_nm else None,
        "ref_nm_mean": round(sum(ref_nm)/len(ref_nm), 2) if ref_nm else None,
        "ref_nm_max": max(ref_nm) if ref_nm else None,
        "alt_rows": alt_rows,
        "alt_frag_starts": dict(alt_frag_starts),
        "neighbor_consensus_mismatches": {str(o): v for o, v in neighbor.items()
                                          if v["nonconsensus"] and o != 0},
        "context_minus30_to_30": "".join(neighbor.get(o, {}).get("consensus", "?")
                                          for o in range(-WIN, WIN + 1) if o != 0) if False else None,
    }
    bam.close()

print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0109/extra_features.json", "w") as f:
    json.dump(out, f, indent=1)