"""Custom read-level context check for VAR0133 (chr4:57138110 G>T).

Questions the shared extractor does not answer:
1. Is NM=1 on alt reads just the variant itself, or an off-locus mismatch (misalignment)?
2. Do ref reads also carry mismatches (regional context)?
3. What is the local sequence context / any neighboring variant alleles?
Approach: fetch reads over a +/-60bp window, compare each aligned read to the
pileup consensus (no reference FASTA needed, stays read-level only).
"""
import sys, collections, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 57138110, "G", "T"
POS0 = POS1 - 1
WIN = 60

def run(bam, label):
    start, end = POS0 - WIN, POS0 + WIN + 1
    cols = collections.defaultdict(lambda: collections.Counter())
    reads = []
    for r in bam.fetch(CHROM, start, end):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None or seq[qp] == "N":
                continue
            cols[rp][seq[qp]] += quals[qp]
            cols[rp]["reads"] += 1
        reads.append(r)
    consensus = {}
    for p in sorted(cols):
        c = cols[p]
        reads_n = c.pop("reads")
        if reads_n >= 5:
            best, bq = 0, 0
            for b, bqsum in c.items():
                if bqsum > bq:
                    best, bq = b, bqsum
            consensus[p] = best
    # per-read mismatch to consensus positions
    alt_mm, ref_mm = [], []
    alt_mm_positions = []
    for r in reads:
        if POS0 < r.reference_start or r.reference_end is None or r.reference_end <= POS0:
            continue
        seq = r.query_sequence
        mm = []
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            refb = consensus.get(rp)
            if refb is None:
                continue
            rb = seq[qp]
            if rb.upper() != refb:
                mm.append(rp)
        var_base = _base_at(r, POS0)
        # offset from variant
        dists = [abs(p - POS0) for p in mm]
        is_alt = var_base == ALT.upper()
        entry = {
            "is_alt": is_alt,
            "n_mm_to_consensus": len(mm),
            "mismatches": sorted(p - POS0 for p in mm),
        }
        (alt_mm if is_alt else ref_mm).append(entry)
        if is_alt:
            alt_mm_positions.append(entry)
    print(f"== {label} ==")
    print(f"reads passing depth filter over window: {len(reads)}")
    for name, group in (("ALT reads", alt_mm), ("non-alt reads", ref_mm)):
        if not group:
            print(f"{name}: none")
            continue
        counts = collections.Counter(e["n_mm_to_consensus"] for e in group)
        exact_variant_only = sum(1 for e in group if e["n_mm_to_consensus"] <= 1 and
                                 (0 in e["mismatches"]))
        print(f"{name}: n={len(group)} mm_count_dist={dict(sorted(counts.items()))} "
              f"mm<=1_at_variant_only={exact_variant_only}")
        other_mm_positions = collections.Counter(
            tuple(e["mismatches"]) for e in group if e["n_mm_to_consensus"] > 1)
        for pat, n in other_mm_positions.most_common(5):
            print(f"   multi-mm pattern offsets(pattern):count -> {pat}:{n}")
        print(f"   alt-read mm patterns: {collections.Counter(tuple(e['mismatches']) for e in group)}")
    # local context bases +/-5
    ctx = "".join(consensus.get(p, "N") for p in range(POS0 - 5, POS0 + 6))
    print("local consensus (varpos=middle):", ctx)
    # alt-allele counts across window (neighbor variants)
    for p in sorted(consensus):
        if abs(p - POS0) <= 30:
            c = cols[p].copy()
            c.pop("reads", None)
            tot = sum(c.values())
            nonconsensus = {b: n for b, n in c.items() if b != consensus[p] and n >= 2 and tot >= 20}
            if nonconsensus and p != POS0:
                print(f"   neighbor variant-ish {p - POS0:+d}bp: {nonconsensus}/{tot}")
    return alt_mm_positions

def _base_at(r, pos0):
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            return r.query_sequence[qp].upper()
    return None

for bam, lab in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    run(bam, lab)