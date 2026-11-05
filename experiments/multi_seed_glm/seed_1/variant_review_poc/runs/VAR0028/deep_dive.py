#!/usr/bin/env python
# Custom read-level deep-dive for VAR0028 (chr7:129657419 A>C). Blind; uses only
# the two alignment files via bam_access. Run with -I.
import json, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 129657419, "A", "C"
POS0 = POS1 - 1
WIN = 60  # window for context

out = {}

def window_profile(bam, label):
    """Per-column consensus / alt counts across +/-WIN, and per-read mismatch counts."""
    cols = []
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        pass  # warm-up not needed; use pileup
    cols = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        counts = {}
        skips = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None:
                skips += 1
                continue
            if aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        tot = sum(counts.values())
        refb = max(counts, key=lambda k: counts[k]) if counts else None
        cols.append(dict(pos=col.reference_pos + 1, ref_consensus=refb, counts=counts,
                         depth=tot, skip=skips))
    bypos = {c["pos"]: c for c in cols}
    out.setdefault(label, {})["window_cols"] = cols
    # non-reference (non-consensus) counts across the window, excluding indel ambiguity
    mism = [(c["pos"], {b: n for b, n in c["counts"].items() if b != c["ref_consensus"]})
            for c in cols
            if c["depth"] >= 10 and any(b != c["ref_consensus"] for b in c["counts"])
            and c["pos"] != POS1]
    out.setdefault(label, {})["window_mismatch_positions"] = mism
    return bypos

bypos_t = window_profile(bam_access.open_tumor(), "tumor")
bypos_n = window_profile(bam_access.open_normal(), "normal")

def qpos_of(r, p0):
    """Query index aligned to reference position p0 (0-based), via get_reference_positions."""
    if r.get_reference_positions(full_length=True) is None:
        return None
    lst = r.get_reference_positions(full_length=True)
    try:
        return lst.index(p0)
    except ValueError:
        return None

def per_alt_read_detail(bam):
    alts = []
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        if r.is_unmapped or r.query_sequence is None:
            continue
        # locate the variant base on this read
        qpos = qpos_of(r, POS0)
        if qpos is None or qpos < 0:
            continue
        if r.query_sequence[qpos].upper() != ALT:
            continue
        # per-read: count positions in the +-WIN window where base != column consensus (tumor)
        refpos = r.get_reference_positions(full_length=True) or []
        n_mismatch_window = 0
        mismatch_positions = []
        for i in range(max(0, qpos - WIN), min(len(r.query_sequence), qpos + WIN + 1)):
            p = refpos[i] if (0 <= i < len(refpos)) else None
            if p is None or p < 0 or p + 1 not in bypos_t:
                continue
            c = bypos_t[p + 1]
            if c["depth"] >= 10:
                b = r.query_sequence[i].upper()
                if b != c["ref_consensus"]:
                    if p + 1 == POS1:
                        continue
                    n_mismatch_window += 1
                    mismatch_positions.append((p + 1, b, c["ref_consensus"]))
        # read length, cigar ops
        ops = {}
        for op, l in (r.cigartuples or []):
            ops[op] = ops.get(op, 0) + l
        alts.append(dict(
            name=r.query_name, is_rev=r.is_reverse, mapq=int(r.mapping_quality),
            read_len=r.query_length, start1=r.reference_start + 1, end1=r.reference_end,
            mate_is_rev=r.mate_is_reverse if r.is_paired else None,
            next_ref_start1=r.next_reference_start + 1 if (r.is_paired and r.mate_is_mapped) else None,
            tlen=r.template_length if r.is_paired else None,
            proper_pair=bool(r.is_proper_pair) if r.is_paired else None,
            variant_qpos=qpos,
            variant_dist_to_start5=qpos, variant_dist_to_end3=r.query_length - 1 - qpos,
            nm_mismatches_in_window=n_mismatch_window,
            mismatch_details=mismatch_positions,
            cigar_ops=ops))
    return alts

out["tumor_alt_reads_deep"] = per_alt_read_detail(bam_access.open_tumor())

# do the 5 alt reads form overlapping mates of the SAME fragments? (a stack of one fragment)
names = [a["name"] for a in out["tumor_alt_reads_deep"]]
out["alt_read_names"] = names
out["alt_read_unique_names"] = len(set(names))

# mate support: does the MATE of each alt read overlap the variant, and what base does it carry?
mate_evidence = []
for a in out["tumor_alt_reads_deep"]:
    mate = bypos_t.get(POS1)  # not enough: need to find the mate read itself
    mate_evidence.append(None)
out["note_mate"] = "mate checked below via get_mate"

bam_t = bam_access.open_tumor()
mate_info = []
for a in out["tumor_alt_reads_deep"]:
    try:
        m = bam_t.mate(next(r for r in bam_t.fetch(CHROM, POS0, POS0 + 1)
                            if r.query_name == a["name"] and not r.is_secondary and not r.is_supplementary
                            and (not r.is_reverse) == (not a["is_rev"])))
    except Exception as e:
        mate_info.append(dict(name=a["name"], error=str(e)))
        continue
    ent = dict(name=a["name"])
    if m is None or m.is_unmapped or m.query_sequence is None:
        ent["mate_available"] = False
    else:
        qp = qpos_of(m, POS0)
        ent["mate_available"] = True
        ent["mate_overlaps_locus"] = qp is not None and qp >= 0
        ent["mate_base_at_locus"] = m.query_sequence[qp].upper() if (qp is not None and qp >= 0) else None
        ent["mate_rev"] = bool(m.is_reverse)
        ent["mate_start1"] = m.reference_start + 1
        ent["mate_bq"] = int(m.query_qualities[qp]) if (qp is not None and qp >= 0 and m.query_qualities) else None
    mate_info.append(ent)
out["alt_read_mates"] = mate_info

# Binomial: P(0 alt reads in normal | p = tumor vaf), plus exact test of tumor vs normal alt rate
from math import comb
n_t, a_t, n_n, a_n = 87, 5, 56, 0
p_hat = a_t / n_t
out["binom_normal_zero_given_tumor_vaf"] = (1 - p_hat) ** n_n
out["normal_zero_versus_tumor_vaf_p"] = round((1 - p_hat) ** n_n, 4)
# pooled two-sided exact-ish via binomial
p_pool = (a_t + a_n) / (n_t + n_n)
term = (comb(n_t, a_t) * p_pool ** a_t * (1 - p_pool) ** (n_t - a_t)) * (
    comb(n_t + n_n, a_t + a_n) * p_pool ** (a_t + a_n) * (1 - p_pool) ** (n_t + n_n - a_t - a_n))
out["approx_tumor_vs_normal_p"] = round(term, 5)

# expected fraction of read positions within 30bp of an end (for ~150bp reads) for reference
out["expected_frac_within30_of_end_random"] = round(min(1.0, 4 * 30 / 150), 3)

# normal window: confirm no residual alt signal anywhere nearby
out["normal_any_alt_in_window"] = out["normal"]["window_mismatch_positions"][:40]

with open(sys.argv[1], "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print("deep dive written to", sys.argv[1])
for a in out["tumor_alt_reads_deep"]:
    print(a["name"], "rev" if a["is_rev"] else "fwd", "len", a["read_len"],
          "start", a["start1"], "matestart", a["next_ref_start1"], "tlen", a["tlen"],
          "d5", a["variant_dist_to_start5"], "d3", a["variant_dist_to_end3"],
          "win_mismatches", a["nm_mismatches_in_window"], a["mismatch_details"])
print("mates:", out["alt_read_mates"])
print("unique names:", out["alt_read_unique_names"])
print("P(normal 0 alt | tumor vaf):", out["normal_zero_versus_tumor_vaf_p"])
print("window mismatch positions (tumor):")
for m in out["tumor"]["window_mismatch_positions"]:
    print("  ", m)