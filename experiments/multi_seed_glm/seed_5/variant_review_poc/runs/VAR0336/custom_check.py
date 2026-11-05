"""Custom read-level check for VAR0336: compare REF vs ALT read characteristics.
Only reads the alignment files via bam_access; writes nothing outside VAR0336."""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 61025278, "G", "A"
STARTS_CLUSTER = 61025187  # suspicious start seen in many alt reads

def reads_at(bam, sample):
    """Collect all primary reads overlapping the site."""
    out = []
    for r in bam.fetch(CHROM, POS - 200, POS + 200):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        if r.reference_end is None or r.reference_start is None:
            continue
        if not (r.reference_start <= POS - 1 < r.reference_end):
            continue
        # get base at position
        base = None
        bq = None
        try:
            off = r.get_reference_positions(full_length=False).index(POS - 1)
            seq = r.query_sequence
            qual = r.query_qualities
            base = seq[off]
            bq = int(qual[off]) if qual is not None else None
        except ValueError:
            continue
        sc = r.query_alignment_end - r.query_alignment_end if False else None
        # softclip = leading/trailing soft-clipped bases
        sc = sum((c[1] for c in r.cigartuples if c[0] == 4), 0)
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        out.append(dict(sample=sample, qname=r.query_name, flag=r.flag, base=base, bq=bq,
                        mapq=r.mapping_quality, start=r.reference_start + 1,
                        strand="-" if r.is_reverse else "+", softclip=sc, nm=nm,
                        end_dist=min(POS - 1 - r.reference_start, r.reference_end - 1 - (POS - 1)),
                        proper=r.is_proper_pair))
    return out

summary = {}
for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    rs = reads_at(bam, name)
    ref = [r for r in rs if r["base"] == REF]
    alt = [r for r in rs if r["base"] == ALT]
    def stats(g):
        if not g:
            return None
        return dict(
            n=len(g),
            mapq_med=statistics.median(r["mapq"] for r in g),
            mapq_lt20=sum(1 for r in g if r["mapq"] < 20),
            softclipped=sum(1 for r in g if r["softclip"] > 0),
            softclip_gt20=sum(1 for r in g if r["softclip"] > 20),
            proper=sum(1 for r in g if r["proper"]),
            cluster67187=sum(1 for r in g if r["start"] == STARTS_CLUSTER),
            nm_med=statistics.median(r["nm"] for r in g if r["nm"] is not None) if g else None,
            distinct_starts=len({r["start"] for r in g}),
        )
    summary[name] = dict(ref=stats(ref), alt=stats(alt), total=len(rs))

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0336/custom_check.json", "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))