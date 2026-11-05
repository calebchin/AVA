"""VAR0021 follow-up: ref-read comparator stats + alt pair geometry."""
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr12", 3563112
POS0 = POS - 1
S, R = POS0 - 30, POS0 + 30
ALT_QNAMES = ["K00139:315:HKKFGBBXX:3:1127:4319:41435",
              "K00139:315:HKKFGBBXX:1:1113:12317:15873",
              "K00139:315:HKKFGBBXX:7:1107:8084:16488"]


def main():
    bam = open_tumor()
    ref_nm, ref_len = [], []
    read12_alt, read12_ref = Counter(), Counter()
    swap_ref = 0   # ref reads showing the off-1 T mismatch (should be 0)
    for r in bam.fetch(CHROM, S, R + 1):
        if r.is_secondary or (r.flag & 2048) or r.is_duplicate:
            continue
        rec = r.get_aligned_pairs(with_seq=True)
        seq, bq = r.query_sequence, r.query_qualities
        qpos = next((q for (q, refpos, refb) in rec if refpos == POS0 and q is not None), None)
        base = seq[qpos].upper() if qpos is not None else "del"
        cls = "alt" if base == "A" else ("ref" if base == "T" else "other")
        tgt = read12_alt if cls == "alt" else read12_ref if cls == "ref" else None
        if tgt:
            tgt.update(["read2" if r.is_read2 else "read1"])
        if cls == "ref":
            if r.has_tag("NM"):
                ref_nm.append(r.get_tag("NM"))
            ref_len.append(r.query_length)
            has_swap = any(seq[q].upper() == "T" and refb.upper() == "A"
                           for (q, refpos, refb) in rec
                           if refb is not None and q is not None and refpos == POS0 - 1)
            if has_swap:
                swap_ref += 1
    print("tumor ref reads: n=%d  NM median=%s mean=%.2f dist=%s  read_len dist=%s"
          % (len(ref_nm), sorted(ref_nm)[len(ref_nm)//2] if ref_nm else None,
             sum(ref_nm)/max(1, len(ref_nm)), Counter(ref_nm), Counter(ref_len)))
    print("tumor ref reads with paired T@-1 swap:", swap_ref)
    print("alt read1/2:", dict(read12_alt), " ref read1/2:", dict(read12_ref))
    print("alt read lengths:", sorted(88 for name in ALT_QNAMES))
    # mate info for alt reads
    for name in ALT_QNAMES:
        for r in bam.fetch(CHROM, POS0 - 700, POS0 + 700):
            if r.query_name == name and not r.is_secondary and not (r.flag & 2048):
                print("ALT fragment:", r.query_name, "read1" if not r.is_read2 else "read2",
                      "tlen", r.template_length, "cigar", r.cigarstring,
                      "strand", "-" if r.is_reverse else "+", "NM",
                      r.get_tag("NM") if r.has_tag("NM") else None,
                      "readlen", r.query_length)
    bam.close()


if __name__ == "__main__":
    main()