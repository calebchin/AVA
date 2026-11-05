"""ADDENDUM features for VAR0282 (changes vs shared extractor: ref-read NM profile,
neighbor context pileup, indel/skip burden on alt reads, ref-read end-distance profile)."""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 54919550, "C", "T"

def profile(bam, label):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        ref_nm, nms, alts = [], {}, 0
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None:
                alts += 1  # del/skip at locus
                continue
            base = aln.query_sequence[qpos].upper()
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            if base == REF:
                ref_nm.append(nm)
            elif base == ALT:
                nms[nm] = nms.get(nm, 0) + 1
        c = collections.Counter(ref_nm)
        print(f"{label}: ref-read NM hist={dict(sorted(c.items()))}  "
              f"alt-read NM hist={nms}  altreads-with-delskip={alts}")

def context(bam, label, window=4):
    """Per-base counts over window centered on the locus (mismatch context / hotspot check)."""
    print(f"{label} window pileup (pos, base-freqs, ref-NM hist at each pos):")
    for p0 in range(POS0 - window, POS0 + window + 1):
        counts = collections.Counter(); nm_hist = collections.Counter()
        colp = None
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos == p0:
                colp = col
        if colp is None:
            print(f"  {p0+1}: no column"); continue
        for pr in colp.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if qpos is None:
                counts["*del/skip*"] += 1; continue
            counts[aln.query_sequence[qpos].upper()] += 1
        print(f"  {p0+1}: N={sum(counts.values())} {dict(counts)}")

out = []
for name, opener in (("TUMOR ", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    profile(bam, name)
    context(bam, name)
    bam.close()
