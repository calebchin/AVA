"""Custom read-level inspection for VAR0103 (modified copy, extra features):
- for every read overlapping chr4:66898924, list all mismatched ref positions
- for alt reads: read offset of the variant, mate info, neighbor mismatches
- check +/-30bp window for shared mismatches (context artifacts) in tumor & normal
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0103")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr4", 66898924, "G", "A"

def mismatches(read):
    """Yield (ref_pos1based, ref_base, read_base) for all mismatches vs ref."""
    out = []
    if read.is_unmapped or read.cigarstring is None:
        return out
    refseq = read.get_reference_sequence()
    seq = read.query_sequence
    qpos = read.get_reference_positions(full_length=True)
    for qi, rp in enumerate(qpos):
        if rp is None:
            continue
        r = refseq[qi]
        b = seq[qi]
        if r.upper() != b.upper():
            out.append((rp + 1, r, b))  # rp is 0-based
    return out

def inspect(sample, fh):
    reads = [r for r in fh.fetch(CHROM, POS - 201, POS + 200)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    span = [r for r in reads if r.reference_start < POS and r.reference_end > POS]
    byname = collections.defaultdict(list)
    for r in reads:
        byname[r.query_name].append(r)
    print(f"=== {sample}: reads spanning locus: {len(span)}")
    alt_reads = []
    for r in span:
        mm = mismatches(r)
        base_at_locus = r.query_sequence[posindex(r)] if has_pos(r) else None
        tag = ""
        if base_at_locus == ALT:
            tag = "  <-- ALT"
            alt_reads.append(r)
        qoff = read_offset(r) if has_pos(r) else None
        print(f"{r.query_name} strand={'+' if not r.is_reverse else '-'} start={r.reference_start+1} end={r.reference_end} "
              f"mq={r.mapping_quality} mmmolish={ '' } len_mm={len(mm)} at_locus={base_at_locus} qoff={qoff}{tag}")
        if tag:
            mm_here = [m for m in mm if m[0] != POS]
            print(f"   other mismatches: {mm_here}")
            print(f"   mate: {r.next_reference_name}:{r.next_reference_start+1 if r.next_reference_start>=0 else '?'} "
                  f"proper_pair={r.is_proper_pair} dup={r.is_duplicate} tlen={r.template_length}")
            rl = r.reference_end - r.reference_start
            for m in byname.get(r.query_name, []):
                if m.is_read1 == r.is_read1 and m.is_paired:
                    continue
                if not (m.reference_start < POS - 1 < m.reference_end):
                    print(f"   mate read (start {m.reference_start+1}, end {m.reference_end}) does NOT span locus")
                else:
                    mb = m.query_sequence[posindex(m)]
                    print(f"   MATE ALSO SPANS locus with base={mb}")
    # window mismatch clustering: positions with alt base in window among window reads
    cnt = collections.Counter()
    for r in span:
        for (rp, rb, qb) in mismatches(r):
            if POS - 30 <= rp <= POS + 30:
                cnt[(rp, rb, qb)] += 1
    print(f"--- {sample} window mismatches (pos, ref, alt) counts near locus:")
    for k, v in sorted(cnt.items()):
        print(f"   {k}: {v}")
    return alt_reads

def posindex(r):
    return POS - 1 - r.reference_start

def has_pos(r):
    return r.reference_start < POS - 1 < r.reference_end

def read_offset(r):
    qpos = r.get_reference_positions(full_length=True)
    qidx = posindex(r)
    idx_pos = qpos[qidx]
    if idx_pos is None:
        return None
    return idx_pos - r.query_alignment_start

if __name__ == "__main__":
    inspect("TUMOR", open_tumor())
    print()
    inspect("NORMAL", open_normal())