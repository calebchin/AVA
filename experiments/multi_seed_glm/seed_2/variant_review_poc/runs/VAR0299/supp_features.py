"""Supplementary derived features for VAR0299 (chr7:44185002 T>A).

Written as a separate script in MY workdir; reads only the alignment files via
the shared bam_access helper (read-only). Adds fragment-level support,
local-error context vs nearby consensus, ref end_dist baseline, other-base
composition, and nearby-indel burden.
"""
import json
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr7", 44185002, "T", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0299/supp_features.json"


def q_stats(vals):
    vals = sorted(v for v in vals if v is not None)
    if not vals:
        return None
    n = len(vals)
    med = vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2
    return dict(n=n, med=round(float(med), 2), min=vals[0], max=vals[-1])


def analyze(bam, label):
    w = 20
    # single-pass pileup over window; build per-base counts first
    base_counts = {}
    read_basewin = {}   # name -> dict(refpos0 -> (base, bq))
    read_meta = {}
    for col in bam.pileup(CHROM, POS0 - w, POS0 + w + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            base_counts.setdefault(rp, {}).setdefault(b, [0, 0])
            base_counts[rp][b][0] += 1
            if bq is not None:
                base_counts[rp][b][1] += bq
            read_basewin.setdefault(aln.query_name, {})[rp] = (b, bq)
            read_meta[aln.query_name] = aln

    cons = {rp: max(d.items(), key=lambda kv: kv[1][0])[0]
            for rp, d in base_counts.items() if sum(v[0] for v in d.values()) >= 4}

    focal = base_counts.get(POS0, {})
    alt_rows, ref_end_dists, other_comp, dup_alt = [], [], {}, 0
    for name, d in read_basewin.items():
        if POS0 not in d:
            continue
        base, bq = d[POS0]
        aln = read_meta[name]
        if aln.is_duplicate:
            if base == ALT:
                dup_alt += 1
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        qp = min(qlen - 1, POS0 - aln.reference_start)
        if qp < 0:
            continue
        end_dist = min(qp, qlen - 1 - qp)
        if base == ALT:
            local_mm = 0
            covered = 0
            for rp, (b2, _) in d.items():
                if rp == POS0 or abs(rp - POS0) > 16:
                    continue
                if rp in cons:
                    covered += 1
                    if b2 != cons[rp]:
                        local_mm += 1
            # nearby indel in CIGAR within +-10bp of focal
            near_indel = False
            refpos = aln.reference_start
            for op, ln in (aln.cigartuples or []):
                if op == 0:
                    refpos += ln
                elif op == 2:
                    if abs(refpos - POS0) <= 10:
                        near_indel = True
                    refpos += ln
                elif op == 1:
                    if abs(refpos - POS0) <= 10:
                        near_indel = True
                elif op == 3:
                    if abs(refpos - POS0) <= 10:
                        near_indel = True
                    refpos += ln
            alt_rows.append(dict(name=name, strand="-" if aln.is_reverse else "+",
                                 bq=bq, mq=int(aln.mapping_quality), end_dist=end_dist,
                                 local_mm=local_mm, covered=covered,
                                 mm_norm=round(local_mm / max(covered, 1), 3),
                                 near_indel=near_indel,
                                 start=aln.reference_start, qlen=qlen))
        elif base == REF:
            ref_end_dists.append(end_dist)
        else:
            other_comp[base] = other_comp.get(base, 0) + 1

    frag_names = set(r["name"] for r in alt_rows)
    n_alt = len(alt_rows)

    out = dict(sample=label, alt_reads=n_alt, alt_fragments=len(frag_names),
               max_reads_per_fragment=max(
                   (sum(1 for r in alt_rows if r["name"] == f) for f in frag_names), default=0),
               alt_local_mm=q_stats([r["local_mm"] for r in alt_rows]),
               alt_local_mm_norm=q_stats([r["mm_norm"] for r in alt_rows]),
               alt_reads_near_indel=sum(r["near_indel"] for r in alt_rows),
               dup_alt_reads=dup_alt,
               ref_end_dist=q_stats(ref_end_dists),
               ref_frac_end_lt30=round(sum(1 for d in ref_end_dists if d <= 30)
                                       / len(ref_end_dists), 3) if ref_end_dists else None,
               other_base_counts=other_comp,
               focal_base_counts={b: v[0] for b, v in focal.items()},
               alt_per_read=alt_rows)
    return out


res = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}
bt = bam_access.open_tumor()
res["tumor"] = analyze(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
res["normal"] = analyze(bn, "normal")
bn.close()

with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2, default=str)
for s in ("tumor", "normal"):
    d = res[s]
    per = d.pop("alt_per_read")
    print(s, json.dumps(d, default=str))
    print(f"  {s}_alt_per_read:", json.dumps(per, default=str))