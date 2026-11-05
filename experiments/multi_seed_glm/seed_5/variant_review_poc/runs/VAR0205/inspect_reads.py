"""Inspect raw CIGAR/sequence of specific alt reads (tumor group with end_dist=2 and the
low-MQ group), plus the normal alt reads. Also dump +/-5bp context bases per read."""
import os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 226012
CHROM = "chr7"


def qpos_at(a, pos0):
    rp = a.reference_start; qp = 0; qpos = None
    for op, l in a.cigartuples:
        if op in (0, 7, 8):
            if rp <= pos0 < rp + l:
                qpos = qp + (pos0 - rp); break
            rp += l; qp += l
        elif op == 2:
            if rp <= pos0 < rp + l:
                break
            rp += l
        elif op == 4:
            qp += l
        elif op == 1:
            qp += l
    return qpos


def dump(bam, label, qnames):
    print(f"=== {label} ===")
    for a in bam.fetch(CHROM, POS0 - 20, POS0 + 21):
        if a.query_name not in qnames:
            continue
        qp = qpos_at(a, POS0)
        seq = a.query_sequence
        bq = a.query_qualities
        base = seq[qp] if qp is not None else None
        qlen = len(seq)
        end_dist = min(qp, qlen - 1 - qp) if qp is not None else None
        ctx = "".join(seq[max(0, qp - 5):qp + 6]) if qp is not None else None
        print(f"{a.query_name} rev={a.is_reverse} mapq={a.mapping_quality} start={a.reference_start} "
              f"cigar={a.cigarstring} qlen={qlen} qpos={qp} end_dist={end_dist} base={base} "
              f"nm={a.get_tag('NM') if a.has_tag('NM') else None}")
        print(f"   ref_bases=[pos-5..pos+5] read: {ctx}")
        if a.has_tag("MD"):
            print(f"   MD={a.get_tag('MD')}")
        print(f"   read_length_seq={qlen} ref_span={a.reference_end - a.reference_start}")


names_tumor = {
    "K00139:315:HKKFGBBXX:3:1203:4989:18791",
    "K00139:315:HKKFGBBXX:5:1202:5658:24136",
    "K00139:315:HKKFGBBXX:7:2119:7201:3250",
    "K00139:315:HKKFGBBXX:5:2107:18579:25595",
    "K00139:315:HKKFGBBXX:1:1104:19767:12005",
    "K00139:315:HKKFGBBXX:5:1104:8267:16840",
    "K00139:315:HKKFGBBXX:1:2119:29856:6204",
    "K00139:315:HKKFGBBXX:1:1115:18732:48502",
    "K00139:315:HKKFGBBXX:5:2105:6542:41065",
}
names_norm = {
    "K00139:316:HKKGKBBXX:1:2127:30191:12410",
    "K00139:316:HKKGKBBXX:3:2223:22101:32223",
}
bt = bam_access.open_tumor()
dump(bt, "TUMOR alt reads", names_tumor)
bt.close()
bn = bam_access.open_normal()
dump(bn, "NORMAL alt reads", names_norm)
bn.close()