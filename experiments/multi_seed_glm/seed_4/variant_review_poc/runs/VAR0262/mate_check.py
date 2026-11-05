"""VAR0262 third pass: mates of alt reads, CIGARs, fragment-start density vs expectation."""
import collections
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 32742922


def main():
    f = open_tumor()
    pos0 = POS - 1
    alt = []
    starts = collections.Counter()
    lens = collections.Counter()
    for r in f.fetch(CHROM, pos0 - 300, pos0 + 300):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        starts[r.reference_start] += 1
        lens[r.infer_query_length()] += 1
        full = r.get_reference_positions(full_length=True)
        base = None
        for i, p in enumerate(full):
            if p == pos0:
                base = r.query_sequence[i]
        if base == "T" and not r.is_duplicate:
            alt.append(r)

    print("fragment-start density in +/-300bp (positions with >=1 start):",
          len(starts), "max starts at one pos:", max(starts.values()),
          "mean per covered pos:", sum(starts.values()) / max(len(starts), 1))
    print("read-length distribution:", dict(sorted(lens.items(), key=lambda x: (x[0] or 0))))

    for r in sorted(alt, key=lambda x: x.reference_start):
        try:
            mate = f.mate(r)
        except Exception:
            mate = None
        if mate is not None:
            minfo = (mate.qname, mate.reference_name, mate.reference_start + 1, mate.mapping_quality,
                     "rev" if mate.is_reverse else "fwd", mate.get_tag("NM") if mate.has_tag("NM") else None)
        else:
            minfo = "not-in-region/unavailable"
        print(f"ALT read {r.qname} start {r.reference_start+1} cigar {r.cigarstring} "
              f"len {r.infer_query_length()} mate: {minfo}")

    # normal: any reads at the 6 alt starts? base at site
    n = open_normal()
    print("\nNORMAL reads starting at alt-read start positions (base at site):")
    for s in (32742811, 32742899, 32742906, 32742910, 32742913, 32742915):
        c = collections.Counter()
        for r in n.fetch(CHROM, s - 1, s):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_start != s - 1:
                continue
            for i, p in enumerate(r.get_reference_positions(full_length=True)):
                if p == pos0:
                    c[r.query_sequence[i]] += 1
        print(f"  start {s+1}: {dict(c)}")
    f.close(); n.close()


main()