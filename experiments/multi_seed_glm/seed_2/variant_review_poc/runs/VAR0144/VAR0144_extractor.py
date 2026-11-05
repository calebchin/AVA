"""VAR0144 extra features: mate/fragment-level support, local context, ref-read NM baseline."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr8", 112776482, "G", "C"  # POS 1-based
POS0 = POS - 1

def sample_stats(sa, label):
    mates_seen = set()
    frag_ids = set()
    alt_reads = []
    nm_hist = collections.Counter()
    context_counts = collections.Counter()
    for read in sa.fetch(CHROM, POS0 - 200, POS0 + 200):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        qpos = read.reference_start
        seq = read.query_sequence
        qual = read.query_qualities
        base = None
        # walk aligned pairs to find base at POS
        for hp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base = seq[hp]
        nm_hist[read.get_tag("NM") if read.has_tag("NM") else -1] += 1
        if base == ALT:
            frag_ids.add(read.query_name)
            alt_reads.append({
                "qname": read.query_name,
                "strand": "-" if read.is_reverse else "+",
                "mq": read.mapping_quality,
                "bq0": None if qual is None else qual[read.get_aligned_pairs(matches_only=True)[0][0]],
            })
            # find mate info
            if read.is_proper_pair:
                mates_seen.add(read.query_name)
        if base == REF and 60 <= POS0 - read.reference_start < 100:
            try:
                context_counts[seq[read.get_reference_positions(full_length=False).index(POS0) - 1 if False else 0]] += 0
            except Exception:
                pass
    print(f"[{label}] alt reads (primary): {len(alt_reads)}, distinct qnames/fragments: {len(frag_ids)}")

def fragment_support(sa, label):
    """Count fragments (by qname) where >=1 mate supports alt vs total alt fragments, and mate reads at locus."""
    per_frag = collections.defaultdict(lambda: [0, 0])  # fwd/rev support count at locus
    for read in sa.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        for hp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                if read.query_sequence[hp] == ALT:
                    per_frag[read.query_name][0 if not read.is_reverse else 1] += 1
    n_frag = len(per_frag)
    both = sum(1 for v in per_frag.values() if v[0] > 0 and v[1] > 0)
    one_side = sum(1 for v in per_frag.values() if (v[0] > 0) != (v[1] > 0))
    print(f"[{label}] alt fragments: {n_frag}, fragments with alt on BOTH mates (R1+R2): {both}, single-mate only: {one_side}")
    print(f"[{label}] alt frags read1/read2 pattern: {collections.Counter((v[0], v[1]) for v in per_frag.values())}")

def ref_nm_baseline(sa, label):
    nms = []
    for read in sa.fetch(CHROM, POS0 - 150, POS0 + 150):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        if read.has_tag("NM"):
            nms.append(read.get_tag("NM"))
    if nms:
        nms.sort()
        import statistics
        print(f"[{label}] NM over all primary reads in window (n={len(nms)}): median={statistics.median(nms)} mean={statistics.mean(nms):.2f} max={max(nms)} dist={collections.Counter(nms)}")

for opener, label in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    try:
        sa = opener()
        fragment_support(sa, label)
        ref_nm_baseline(sa, label)
        sa.close()
    except Exception as e:
        print(f"[{label}] ERROR: {e}")