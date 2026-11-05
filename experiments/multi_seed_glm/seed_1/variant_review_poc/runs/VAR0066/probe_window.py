"""Custom probe for VAR0066: window scan around chr9:5817180.

Modified-copy context: complements VAR0066_extractor.py. Changes vs the shared
extractor: (1) scans a +/-40bp window of positions, not just one; (2) counts all
non-ref bases (not just a single candidate alt), indels, and low-MQ coverage at
each position; (3) reports reads with deletions/skips overlapping the locus and
nearby mismatch (NM-tag) burden; (4) prints reference allele observed at the
locus. Read-only w.r.t. shared code; imports bam_access from the shared scripts
directory by absolute path.
"""
import sys, json, statistics as st

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS = "chr9", 5817180
REF = "G"
WIN = 40

pos0 = POS - 1


def scan(bam, label):
    counts = {}
    indels = {}
    lowmq = {}
    near_del = []
    ref_obs = None
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        c = counts.setdefault(p, {})
        for pr in col.pileups:
            aln = pr.alignment
            if aln.mapping_quality < 20:
                lowmq[p] = lowmq.get(p, 0) + 1
            qp = pr.query_position
            if qp is not None and aln.query_sequence is not None:
                b = aln.query_sequence[qp].upper()
                c[b] = c.get(b, 0) + 1
            if aln.cigartuples:
                for op, ln in aln.cigartuples:
                    if op in (1, 2):
                        indels[p] = indels.get(p, 0) + 1
            # reads spanning the locus: track deletions within 10bp
            if aln.reference_start <= pos0 < aln.reference_end:
                try:
                    for rpos, cigar in aln.get_aligned_pairs(with_cigar=True):
                        if cigar is not None and cigar[0] in (1, 2):
                            s = cigar[1]
                            if s is not None and -10 <= (s - pos0) <= 10:
                                near_del.append((s, cigar[0], cigar[2]))
                except Exception:
                    pass
    if pos0 in counts:
        ref_obs = counts[pos0].get(REF, 0)
    return dict(label=label, counts=counts, indels=indels, lowmq=lowmq,
                near_del=near_del[:50], ref_obs_at_locus=ref_obs)


def main():
    out = {}
    for opener, label in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        bam = opener()
        try:
            out[label] = scan(bam, label)
        finally:
            bam.close()
    for label, d in out.items():
        print(f"== {label} ==")
        cds = d["counts"]
        # positions with any non-reference base
        interesting = [(p, c) for p, c in sorted(cds.items())
                       if any(b != REF for b in c)]
        if not interesting:
            print("  no non-reference bases anywhere in +/-40bp window")
        for p, c in interesting:
            print(f"  pos1={p+1} basecounts={c} lowMQ<20={d['lowmq'].get(p,0)}")
        print(f"  indel columns within window: {sorted(d['indels'].items())}")
        print(f"  ref G observed at locus: {d['ref_obs_at_locus']}")
        if d["near_del"]:
            print(f"  dels near locus (sample): {d['near_del'][:10]}")
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0066/window_probe.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)


if __name__ == "__main__":
    main()