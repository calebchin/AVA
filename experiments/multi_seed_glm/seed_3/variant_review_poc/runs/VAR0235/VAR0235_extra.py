import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 11468315

def pileup_stats(handle, label):
    """Fetch reads overlapping POS; align reads to ref via get_aligned_pairs; collect
    per-base observation at POS plus mismatch profiles and the +/- 5bp neighborhood."""
    obs = []  # (base, bq, mapq, strand, nm)
    ref_nm = []
    alt_rows = []
    for read in handle.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        pairs = read.get_aligned_pairs()
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        qual = read.query_qualities
        seq = read.query_sequence
        base_at = None
        bq_at = None
        mism_near = []  # positions within window of this read's mismatches vs ref
        # find the offset aligned to POS
        for qpos, rpos in pairs:
            if rpos == POS - 1:
                if qpos is not None:
                    base_at = seq[qpos]
                    bq_at = qual[qpos]
                break
        # count mismatches (reads differing from ref at aligned positions) to characterize error profile
        mism_total = 0
        for qpos, rpos in pairs:
            if qpos is not None and rpos is not None:
                pass  # can't compare to ref sequence without reference; use NM tag instead
        md_ok = read.has_tag("MD")
        if md_ok:
            # derive mismatch positions from MD
            md = read.get_tag("MD")
            # rough count from NM is fine
        if base_at is not None and nm is not None:
            obs.append((base_at, bq_at, read.mapping_quality, "-" if read.is_reverse else "+", nm))
    bases = collections.Counter(o[0] for o in obs)
    print(f"== {label} ==")
    print("base counts at pos:", dict(bases))
    print("total primary obs:", len(obs))
    # NM distribution for ref-read vs alt-read
    ref_nm = [o[4] for o in obs if o[0] != "T"]
    alt_nm = [o[4] for o in obs if o[0] == "T"]
    def dist(ns):
        c = collections.Counter(ns)
        return {k: c[k] for k in sorted(c)}
    print("NM dist ref-reads:", dist(ref_nm))
    print("NM dist alt-reads:", dist(alt_nm))
    # BQ and positions
    alt = [(o[1], o[2], o[3], o[4]) for o in obs if o[0] == "T"]
    for i, (bq, mq, strand, nm) in enumerate(alt):
        print(f"alt read {i}: bq={bq} mq={mq} strand={strand} nm={nm}")
    # ref read error spectrum: how often do ref reads show any non-ref base among themselves elsewhere -> error rate estimate not available without ref seq; skip

with open_tumor() as t:
    pileup_stats(t, "TUMOR")
with open_normal() as n:
    pileup_stats(n, "NORMAL")