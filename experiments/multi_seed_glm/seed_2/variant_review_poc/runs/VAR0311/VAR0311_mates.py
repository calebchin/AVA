"""VAR0311: mate-level check. For each alt read, locate its mate and see whether it
covers the locus; if so, record its base+BQ at the locus (internal corroboration vs
discordance). Also report each alt read's own base BQ at the locus and the mate-pair
relationship (proper pair, insert size)."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 57956026, "A", "G"
ALT_NAMES = {
    "tumor": ["K00139:315:HKKFGBBXX:1:2225:25228:41821",
              "K00139:315:HKKFGBBXX:3:2222:21564:17332",
              "K00139:315:HKKFGBBXX:7:1201:27369:22008",
              "K00139:315:HKKFGBBXX:1:1201:11211:21927"],
    "normal": ["K00139:316:HKKGKBBXX:3:2217:30353:36248"],
}

def locus_base(a):
    qp = None
    try:
        for qpos_, rpos_ in a.get_aligned_pairs(matches_only=False):
            if rpos_ == POS0:
                qp = qpos_
                break
    except Exception:
        qp = None
    if qp is None:
        return None
    return dict(base=a.query_sequence[qp].upper() if a.query_sequence and qp < len(a.query_sequence) else None,
                bq=int(a.query_qualities[qp]) if a.query_qualities is not None and qp < len(a.query_qualities) else None)

for sample, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = openf()
    print(f"### {sample}")
    # index all alignments overlapping a generous region for these names
    found = collections.defaultdict(list)
    for aln in bam.fetch(CHROM, POS0 - 500, POS0 + 500):
        if aln.query_name in ALT_NAMES[sample] and not aln.is_secondary and not aln.is_supplementary:
            found[aln.query_name].append(aln)
    bam.close()
    for qn in ALT_NAMES[sample]:
        als = found.get(qn, [])
        print(f"-- {qn}")
        for a in als:
            b = locus_base(a)
            print(f"   flag_rev={a.is_reverse} mate_rev={a.mate_is_reverse} start={a.reference_start} "
                  f"mate_pos={a.next_reference_start} len={a.query_length or (len(a.query_sequence) if a.query_sequence else '?')} "
                  f"mapq={a.mapping_quality} tlen={a.template_length} prop={a.is_proper_pair} "
                  f"cig={a.cigarstring} locus={b}")
        if len(als) > 2:
            print("   (>2 primary alignments with same name: possible overlap-pair ambiguity)")