#!/usr/bin/env python
"""Custom deeper view for VAR0078 chr15:75482456 T>A.
Adds: window mismatch context (+/-20bp), per-alt-read mismatch maps and mate info,
base-at-position vs read cycle, and normal alt read detail.
Run with -I via the venv python. Writes extra_features.json in this dir.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 75482456, "T", "A"
POS0 = POS1 - 1
FLANK = 20
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")

def mismatches_of(aln):
    """Return list of (refpos1, refbase_from cigar-free approach) mismatches vs ref."""
    out = []
    ref = aln.get_reference_sequence()
    if not ref:
        return out
    for pr in aln.get_aligned_pairs(matches_only=True):
        qpos, rpos = pr
        if qpos is None or rpos is None:
            continue
        qb = aln.query_sequence[qpos].upper()
        rb = ref[rpos - aln.reference_start].upper()
        if qb != rb:
            bq = aln.query_qualities[qpos] if aln.query_qualities else None
            out.append(dict(refpos=rpos + 1, ref=rb, q=qb, bq=bq, cycle=qpos))
    return out

def profile(bam, tag):
    pile = {}
    alt_rows = []
    ref_reads = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        rp = col.reference_pos
        if not (POS0 - FLANK <= rp <= POS0 + FLANK):
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        pile[rp + 1] = dict(depth=sum(counts.values()), **counts)
    # alt reads detail at site
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                continue
            b = aln.query_sequence[q].upper()
            if b == ALT:
                mm = mismatches_of(aln)
                qlen = aln.query_length or len(aln.query_sequence)
                alt_rows.append(dict(
                    name=(aln.query_name or "")[:20],
                    strand=("-" if aln.is_reverse else "+"),
                    mapq=int(aln.mapping_quality),
                    bq=int(aln.query_qualities[q]) if aln.query_qualities else None,
                    cycle=q, qlen=qlen, end_dist=min(q, qlen - 1 - q),
                    nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                    is_read1=bool(aln.is_read1), is_read2=bool(aln.is_read2),
                    ref_start=int(aln.reference_start) + 1,
                    mate_start=(int(aln.next_reference_start) + 1) if aln.next_reference_start > 0 else None,
                    softclip=_sc(aln),
                    alt_base_is_read1=aln.is_read1,
                    mismatch_positions=[m["refpos"] for m in mm],
                    mismatches=mm,
                ))
    return dict(tag=tag, window=pile, alt_rows=alt_rows)

def _sc(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)

res = {}
bt = bam_access.open_tumor()
res["tumor"] = profile(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
res["normal"] = profile(bn, "normal"); bn.close()

# summarise alt-read mismatches (excluding the variant site itself)
for s in ("tumor", "normal"):
    for r in res[s]["alt_rows"]:
        others = [m for m in r["mismatches"] if m["refpos"] != POS1]
        r["n_other_mismatch"] = len(others)
        r["other_mismatches"] = [(m["refpos"], m["ref"], m["q"], m["bq"]) for m in others]
        del r["mismatches"]

# window mismatch summary: positions (other than candidate) carrying >5% non-ref
for s in ("tumor", "normal"):
    flags = []
    for p, d in sorted(res[s]["window"].items()):
        tot = d["depth"]
        for b in ("A", "C", "G", "T", "N"):
            c = d.get(b, 0)
            if c and b != "N":
                flags.append(dict(pos=p, base=b, n=c, depth=tot, frac=round(c / tot, 3)))
        d.pop("N", None); d.pop("depth", None)
    res[s]["nonref_rows"] = [f for f in flags if f["n"] < f["depth"]]

with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2)

# console summary
for s in ("tumor", "normal"):
    print(f"== {s.upper()} alt reads ({len(res[s]['alt_rows'])}) ==")
    for r in res[s]["alt_rows"]:
        print(f"  {r['name']} {r['strand']} MQ={r['mapq']} BQ={r['bq']} cycle={r['cycle']}/{r['qlen']} "
              f"endDist={r['end_dist']} NM={r['nm']} read{1 if r['is_read1'] else 2} "
              f"start={r['ref_start']} mateStart={r['mate_start']} otherMM={r['other_mismatches']}")
    near = [f for f in res[s]["nonref_rows"]
            if abs(f["pos"] - POS1) > 0 and f["frac"] >= 0.05]
    print(f"  window positions with >=5% non-ref (other than candidate site): "
          f"{[(f['pos'], f['base'], f['n'], f['depth']) for f in near][:15]}")
    win = {k: v for k, v in sorted(res[s]["window"].items())}
    print(f"  candidate-site window depth: T={win.get(POS1-1)}, site={win.get(POS1)}, "
          f"A={win.get(POS1+1)}, B={win.get(POS1+2)}")