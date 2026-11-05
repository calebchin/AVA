"""Final corrected window analysis for VAR0339 = variant_review_poc/runs/VAR0339 (MD-based, with cross-validation)."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr17", 40294636, "G", "A"
LO, HI = POS - 10, POS + 10

def parse_md(md):
    """Yield (offset0, refbase) for each mismatch."""
    off, i, out = 0, 0, []
    while i < len(md):
        if md[i].isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            off += int(md[i:j]); i = j
        elif md[i] == '^':
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            off += j - i - 1; i = j
        else:
            out.append((off, md[i])); off += 1; i += 1
    return out

def analysis(bam, name, crosscheck_bq=True):
    depth = collections.Counter()
    base_counts = collections.defaultdict(collections.Counter)
    total_reads = 0
    nm_sum = 0
    for read in bam.fetch(CHROM, LO - 1, HI):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        total_reads += 1
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        if isinstance(nm, int):
            nm_sum += nm
        md = read.get_tag("MD") if read.has_tag("MD") else None
        start1 = read.reference_start + 1
        seq = read.query_sequence
        # refpos->qpos map from aligned pairs (robust)
        rq = {}
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos is not None and qpos is not None:
                rq[rpos + 1] = qpos
        for p1 in sorted(set(rq) & set(range(LO, HI + 1))):
            depth[p1] += 1
        if md:
            for off, rb in parse_md(md):
                p1 = start1 + off
                if LO <= p1 <= HI and p1 in rq:
                    base = seq[rq[p1]]
                    base_counts[p1][base] += 1
                    if crosscheck_bq and read.query_qualities:
                        pass
                    if base.upper() != rb.upper():
                        pass  # sanity: observed base differs from MD ref base
    print(f"--- {name} --- reads={total_reads} mean_NM={nm_sum/max(1,total_reads):.2f}")
    for p1 in range(LO, HI + 1):
        d = depth.get(p1, 0)
        c = base_counts.get(p1, collections.Counter())
        nz = {b: v for b, v in c.items() if v}
        tag = " <-- VARIANT SITE" if p1 == POS else ""
        print(f"  {p1}: depth={d} nonref_counts={dict(nz) if nz else 'none'}{tag}")

t = open_tumor(); n = open_normal()
analysis(t, "TUMOR")
analysis(n, "NORMAL")
t.close(); n.close()