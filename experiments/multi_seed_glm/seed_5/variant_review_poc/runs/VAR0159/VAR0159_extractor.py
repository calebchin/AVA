"""VAR0159 deeper read-level inspection (custom extension of shared extractor)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr3", 188956628, "G", "T"
POS0 = POS1 - 1
FLANK = 60
region_s, region_e = POS0 - FLANK, POS0 + FLANK


def collect(bam):
    return [r for r in bam.fetch(CHROM, region_s, region_e)
            if not r.is_unmapped and not r.is_secondary
            and not r.is_supplementary and not r.is_duplicate]


def base_at(read, refpos):
    rp = read.reference_start
    qi = 0
    for op, ln in (read.cigartuples or []):
        if op in (4, 5):
            qi += ln
        elif op in (2, 3):
            rp += ln
        elif op == 1:
            qi += ln
        elif op in (0, 7, 8):
            if rp <= refpos < rp + ln:
                idx = qi + (refpos - rp)
                if idx < len(read.query_sequence):
                    return read.query_sequence[idx], read.query_qualities[idx]
            rp += ln
            qi += ln
    return None


bam_t = open_tumor()
reads = collect(bam_t)
alt_reads = [r for r in reads if base_at(r, POS0) and base_at(r, POS0)[0].upper() == ALT]
ref_reads = [r for r in reads if base_at(r, POS0) and base_at(r, POS0)[0].upper() == REF]

print("tumor: window reads=%d alt=%d ref=%d" % (len(reads), len(alt_reads), len(ref_reads)))
print("alt reads:")
for r in alt_reads:
    b = base_at(r, POS0)
    print("   %-24s start=%d strand=%s matestart=%s mapq=%d bq@alt=%s nm=%s len=%d enddist=%d" % (
        r.query_name, r.reference_start + 1, "-" if r.is_reverse else "+",
        r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
        r.mapping_quality, b[1],
        r.get_tag("NM") if r.has_tag("NM") else None,
        r.query_length, min(POS0 - r.reference_start, r.reference_end - 1 - POS0)))

consensus = {}
for refpos in range(region_s, region_e):
    votes = collections.Counter()
    for r in ref_reads:
        b = base_at(r, refpos)
        if b:
            votes[b[0]] += 1
    if votes:
        consensus[refpos] = votes.most_common(1)[0][0]
print("consensus at variant pos:", consensus.get(POS0))


def mismatches_vs_consensus(r):
    out = []
    for refpos in range(r.reference_start, min(r.reference_end, region_e)):
        if refpos not in consensus:
            continue
        b = base_at(r, refpos)
        if b and b[0] != consensus[refpos]:
            out.append((refpos + 1, consensus[refpos], b[0], b[1]))
    return out


print("\nalt-read mismatch profile vs consensus (window +/-60bp):")
for r in alt_reads:
    mm = mismatches_vs_consensus(r)
    print("   %-24s n_mm=%d %s" % (r.query_name, len(mm), mm))

mm_counts = [len(mismatches_vs_consensus(r)) for r in ref_reads]
print("\nref-read mismatch-count distribution: n=%d mean=%.2f" % (len(ref_reads), sum(mm_counts) / max(1, len(mm_counts))))
print("  dist:", sorted(collections.Counter(mm_counts).items()))

loc = collections.Counter()
for r in ref_reads:
    for (p, c, b, q) in mismatches_vs_consensus(r):
        loc[(p, c, b)] += 1
print("most common non-consensus observations among ref reads:")
for (p, c, b), n in loc.most_common(15):
    print("   pos=%d %s->%s count=%d" % (p, c, b, n))

# ref-read strand split
print("ref strand fwd/rev:", sum(1 for r in ref_reads if not r.is_reverse),
      sum(1 for r in ref_reads if r.is_reverse))
# do ref forward reads' start positions overlap alt read start neighborhood?
print("alt read fragment starts:", sorted({r.reference_start + 1 for r in alt_reads}))
print("ref reads near alt reads (same start +/-2bp):",
      [(r.query_name, r.reference_start + 1, "-" if r.is_reverse else "+")
       for r in ref_reads if abs(r.reference_start - (min({a.reference_start for a in alt_reads}))) <= 2])

bam_n = open_normal()
nreads = collect(bam_n)
na = [r for r in nreads if base_at(r, POS0) and base_at(r, POS0)[0].upper() == ALT]
print("normal: window reads=%d alt-count=%d" % (len(nreads), len(na)))