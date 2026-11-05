import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

L1 = 105771431  # candidate 0-based
L2 = 105771478

ALT_INFO = [
    # (sample, qname, read1/2 of the alt read)
    ("TUMOR", "K00139:315:HKKFGBBXX:1:2213:16793:33541"),
    ("TUMOR", "K00139:315:HKKFGBBXX:5:1202:17311:21393"),
    ("TUMOR", "K00139:315:HKKFGBBXX:1:1101:16042:42472"),
    ("TUMOR", "K00139:315:HKKFGBBXX:3:1117:5527:14273"),
    ("TUMOR", "K00139:315:HKKFGBBXX:3:1107:6816:43755"),
    ("TUMOR", "K00139:315:HKKFGBBXX:3:2228:18640:9737"),
    ("NORMAL", "K00139:316:HKKGKBBXX:7:2101:25796:43333"),
]


def bases_at(read, pos):
    if read.query_sequence is None or read.reference_end is None:
        return None
    if not (read.reference_start <= pos < read.reference_end):
        return None
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos:
            return read.query_sequence[qp].upper()
    return None


for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    # collect alt reads at the locus
    alts = []
    for col in bam.pileup("chr14", L1, L1 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != L1:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.query_sequence is None:
                continue
            q = pr.query_position
            if q is None:
                continue
            if a.query_sequence[q].upper() == "C":
                alts.append(a)
    print(f"== {tag}: {len(alts)} alt reads")
    for a in alts:
        pnext = a.next_reference_start
        side = "R1" if a.is_read1 else "R2"
        mate_side = "R2" if a.is_read1 else "R1"
        mate = None
        if pnext is not None:
            lo = max(0, pnext - 500)
            for r in bam.fetch("chr14", lo, pnext + 500):
                if r.query_name == a.query_name and (("R2" if r.is_read1 else "R1") == mate_side):
                    mate = r
                    break
        print(f"  ALT {a.query_name} ({side}) start={a.reference_start} "
              f"mq={a.mapping_quality} rev={a.is_reverse} "
              f"mate_flag={a.mate_is_reverse} mate_proper={a.is_proper_pair} pnext={pnext}")
        if mate is not None:
            print(f"     MATE({mate_side}): start={mate.reference_start} end={mate.reference_end} "
                  f"mq={mate.mapping_quality} rev={mate.is_reverse} "
                  f"nm={mate.get_tag('NM') if mate.has_tag('NM') else None} "
                  f"md={mate.get_tag('MD') if mate.has_tag('MD') else None} "
                  f"base@432={bases_at(mate, L1)} base@479={bases_at(mate, L2)}")
        else:
            print("     MATE not found near pnext (unmapped or out of window)")
    bam.close()