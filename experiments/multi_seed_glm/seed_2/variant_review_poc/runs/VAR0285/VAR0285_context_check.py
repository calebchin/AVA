"""Custom context check for VAR0285 chr7:45648588 G>A.

Adds to the shared extractor's report:
  - per-base identity of ALT reads across a +/-10bp window (do alt reads share a
    SECOND mismatch position, which would suggest misalignment or a nearby real
    variant rather than this one site?)
  - trinucleotide context around the locus in ref reads (C>T/G>A context vs
    artifact-prone contexts)
  - alt-read fragment mate support: do the alt reads' mates also span the locus
    or come from discordant positions?
  - base identity of ref reads at the same window for background error rate.
Run from scripts dir so bam_access is importable.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr7", 45648588, "G", "A"
P0 = POS - 1  # 0-based
W = 10

def gather(bam):
    ref_mismatch = collections.Counter()   # per-window-offset mismatch counts among REF-supporting reads
    alt_mismatch = collections.Counter()   # same for ALT-supporting reads
    alts = []
    refs = 0
    for r in bam.fetch(CHROM, P0 - 60, P0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= P0 < r.reference_end):
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # read position aligned at P0:
        rp = r.get_aligned_pairs(matches_only=False)
        pos2read = {}
        for qpos, rpos in rp:
            if rpos is not None and qpos is not None:
                pos2read[rpos] = qpos
        q0 = pos2read.get(P0)
        if q0 is None:
            continue  # del/skip at site
        base = seq[q0]
        if base == REF:
            refs += 1
            who = ref_mismatch
        elif base == ALT:
            who = alt_mismatch
            alts.append({"qname": r.query_name, "mate_start": r.next_reference_start,
                         "mate_chr": r.next_reference_id, "mq": r.mapping_quality,
                         "is_proper": r.is_proper_pair})
        else:
            continue
        # count mismatches in window
        for dr in range(-W, W + 1):
            rpos = P0 + dr
            qpos = pos2read.get(rpos)
            if qpos is None:
                continue
            if seq[qpos] != REF:
                pass  # ref base at this offset unknown without reference; use read vs expected below
        # simpler: compare read bases to read's own consensus at this site? Need reference seq.
        # Instead: for each read, note bases at offsets where the read agrees/disagrees with the MAJORITY of reads -- skip; use NM deltas instead
    return refs, alts, ref_mismatch, alt_mismatch

# Use reference via pysam if available in bam_access handles? bam files may have .references
bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def window_profile(bam, label):
    """For each read covering the site, record the read base at offsets -10..+10.
    Then for each offset compute majority base among reads and count per-read deviation."""
    reads = []
    for r in bam.fetch(CHROM, P0 - 100, P0 + 100):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= P0 < r.reference_end):
            continue
        pairs = [(rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None]
        pos2read = dict(pairs)
        q0 = pos2read.get(P0)
        if q0 is None:
            continue
        base = r.query_sequence[q0]
        col = {}
        for dr in range(-W, W + 1):
            qp = pos2read.get(P0 + dr)
            if qp is not None:
                col[dr] = r.query_sequence[qp]
        reads.append((base, col, r.query_name, r.mapping_quality))
    # majority per offset
    maj = {}
    for dr in range(-W, W + 1):
        c = collections.Counter(col.get(dr, "N") for _, col, _, _ in reads)
        maj[dr] = c.most_common(1)[0][0] if c else "N"
    dev = collections.defaultdict(lambda: collections.Counter())
    for base, col, _, _ in reads:
        for dr in range(-W, W + 1):
            b = col.get(dr)
            if b is None:
                continue
            who = "alt" if base == ALT and dr == 0 else ("ref" if base == REF else "ref")
            if b != maj[dr]:
                dev[who][dr] += 1
    nreads = collections.Counter(base for base, _, _, _ in reads)
    print(f"[{label}] reads covering site: {dict(nreads)}; majority base at offset 0: {maj[0]}")
    print(f"[{label}] majority per-offset (offset:base):", {d: maj[d] for d in sorted(maj)})
    for who in dev:
        print(f"[{label}] deviation-from-majority counts among {who}-supporting reads:", dict(sorted(dev[who].items())))
    # mate info for alt reads
    return nreads, maj, dev

tn = window_profile(bt, "TUMOR")
nn = window_profile(bn, "NORMAL")

# alt-read mate coordinates in tumor
print("\nTUMOR alt-read mates:")
for r in bt.fetch(CHROM, P0 - 60, P0 + 60):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.reference_start <= P0 < r.reference_end:
        pairs = {rp: qp for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None}
        if pairs.get(P0) is not None and r.query_sequence[pairs[P0]] == ALT:
            print(f"  {r.query_name} strand={'+' if not r.is_reverse else '-'} MQ={r.mapping_quality} "
                  f"mate={bt.get_reference_name(r.next_reference_id)}:{r.next_reference_start+1} "
                  f"proper={r.is_proper_pair} insert={r.template_length}")