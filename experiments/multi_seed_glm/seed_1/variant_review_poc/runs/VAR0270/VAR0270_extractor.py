"""Custom derived-feature pass for VAR0270 (chr5:31468784 A>G).

Reads the extractor's evidence.json and computes additional features directly
from the alignments via bam_access:
  - fragment (QNAME) level alt support: independent template pairs vs duplicate stack
  - mate/insert-size consistency of alt fragments
  - expected-uniform read-position comparison for alt reads (chi-square-ish glance)
  - binomial P(normal sees 0 alt reads | tumor VAF)
  - neighboring-base context mismatch pattern on alt reads (bases surrounding locus)
Writes derived_features back into evidence.json under "derived_features".
"""
import json, math, sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr5", 31468784, "A", "G"
ZERO = POS - 1  # 0-based
EV = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0270/evidence.json"

with open(EV) as f:
    ev = json.load(f)


def pileup_positions(handle, center0, flank=3):
    """Map 0-based ref position -> list of (qname, is_reverse, base, bq, mapq, nm, start, cigar_is_simple)."""
    out = collections.defaultdict(list)
    lo, hi = center0 - flank, center0 + flank
    for read in handle.fetch(CHROM, lo, hi + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if lo <= rp <= hi:
                out[rp].append(dict(
                    qname=read.query_name, rev=read.is_reverse,
                    base=read.query_sequence[qp].upper(),
                    bq=read.query_qualities[qp],
                    mapq=read.mapping_quality, nm=read.get_tag("NM") if read.has_tag("NM") else None,
                    start=read.reference_start, end=read.reference_end,
                    dup=read.is_duplicate, insert=read.template_length,
                ))
    return out


def tumor_alt_fragment_detail():
    h = open_tumor()
    pu = pileup_positions(h, ZERO)
    alts = pu.get(ZERO, [])
    frag = {}
    for r in alts:
        if r["base"] != ALT:
            continue
        f = frag.setdefault(r["qname"], [])
        f.append(r)
    n_reads = len([r for r in alts if r["base"] == ALT])
    n_frags = len(frag)
    n_frag_pairs = sum(1 for v in frag.values() if len(v) >= 2)
    dup_reads = sum(1 for v in frag.values() for r in v if r["dup"])
    inserts = sorted(abs(r["insert"]) for v in frag.values() for r in v)
    # both-mates-of-a-fragment agreement on ALT and REF mates
    frag_mates_2 = sums = 0
    both_alt = 0
    for v in frag.values():
        if len(v) == 2:
            frag_mates_2 += 1
            if all(x["base"] == ALT for x in v):
                both_alt += 1
    # position across read (fraction of read length) for each alt read
    fracs = []
    for v in frag.values():
        for r in v:
            L = r["end"] - r["start"]
            fp = min((POS - 1 - r["start"]), (r["end"] - POS))  # min distance to either end
            fracs.append(min(fp, L) / max(L, 1))
    h.close()
    return dict(
        alt_reads=n_reads, distinct_frags=n_frags, frags_with_both_mates=n_frag_pairs,
        both_mates_alt=both_alt, dup_alt_reads=dup_reads,
        insert_med=(sorted(inserts)[len(inserts)//2] if inserts else None),
        insert_min=(inserts[0] if inserts else None), insert_max=(inserts[-1] if inserts else None),
        median_min_enddist_frac=sorted(fracs)[len(fracs)//2] if fracs else None,
    )


def tumor_context_mismatches():
    """For alt reads, count non-reference mismatches at the 3 flanking positions each side."""
    h = open_tumor()
    pu = pileup_positions(h, ZERO, flank=3)
    h.close()
    reads = {}
    for rp in range(ZERO - 3, ZERO + 4):
        for r in pu.get(rp, []):
            reads.setdefault(r["qname"], {})[rp] = r
    alt_reads = {q: d for q, d in reads.items() if d.get(ZERO, {}).get("base") == ALT}
    extra_mm = 0
    per_pos = collections.Counter()
    for q, d in alt_reads.items():
        for rp, r in d.items():
            if rp == ZERO:
                continue
            if r["base"] != REF:
                extra_mm += 1
                per_pos[rp - ZERO] += 1
    return dict(n_alt_reads=len(alt_reads), extra_flank_mismatches=extra_mm,
                extra_flank_mm_by_offset=dict(per_pos))


with __import__("contextlib").closing(open_normal()) as nh:
    npu = pileup_positions(nh, ZERO)
nnorm = [r for r in npu.get(ZERO, []) if r["base"] == ALT]
ndepth = len(npu.get(ZERO, []))
tumor_vaf = ev["tumor"]["vaf_from_reads"]
p0 = (1 - tumor_vaf) ** ndepth if ndepth else None

derived = {
    "normal_alt_reads_observed": len(nnorm),
    "normal_depth_recomputed": ndepth,
    "p_normal_0_alt_given_tumorVAF": p0,
    "tumor_fragments": tumor_alt_fragment_detail(),
    "tumor_flank_context": tumor_context_mismatches(),
    "notes": "custom pass: qname-level fragment support, mate agreement, flank mismatch scan, normal-absence binomial",
}
with __import__("contextlib").closing(open_tumor()) as th:
    pass

ev["derived_features"] = derived
with open(EV, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(derived, indent=2))