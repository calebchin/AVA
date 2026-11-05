"""Custom deep view for VAR0019 chr22:23941275 G>T. Written by VAR0019 agent."""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr22", 23941275  # 1-based
POS0 = POS - 1

def per_read_detail(bam, label):
    print(f"=== {label} per-read detail at {CHROM}:{POS} ===")
    rows = []
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            tag = "UNMAPPED/SECONDARY/SUPP"
        seq = read.query_sequence
        # find query position for POS
        pos_in_q = None
        refpos = read.reference_start
        aln_pairs = read.get_aligned_pairs(matches_only=False)
        for qp, rp in aln_pairs:
            if rp == POS0:
                pos_in_q = qp
                break
        base = seq[pos_in_q] if (pos_in_q is not None and seq is not None) else None
        bq = read.query_qualities[pos_in_q] if pos_in_q is not None else None
        # neighbors in alignment
        nb = []
        seqs = seq
        for d in (-2, -1, 1, 2):
            qp2 = pos_in_q + d
            nb.append(seqs[qp2] if seqs and 0 <= qp2 < len(seqs) else "-")
        # read length and end distance
        rlen = read.query_alignment_length if read.query_alignment_end is not None else None
        dist_left = pos_in_q  # bases from alignment start
        dist_right = (read.query_alignment_end - pos_in_q - 1) if read.query_alignment_end is not None else None
        # mismatch details via cigar/nm
        tags = dict(read.get_tags())
        rows.append({
            "name": read.query_name, "flag": read.flag, "strand": "-" if read.is_reverse else "+",
            "base": base, "bq": bq, "mapq": read.mapping_quality,
            "start": read.reference_start + 1, "end": read.reference_end,
            "nm": tags.get("NM"), "distL": dist_left, "distR": dist_right,
            "neighbors(-2-1 | +1+2)": "".join(nb[:2]) + "|" + "".join(nb[2:]),
            "mate_start": None,
        })
        try:
            if read.is_proper_pair and read.next_reference_start is not None:
                rows[-1]["mate_start"] = read.next_reference_start + 1
        except Exception:
            pass
    for r in sorted(rows, key=lambda x: (x["base"] != "T", x["start"])):
        print(json.dumps(r))
    print(f"{label}: n_reads={len(rows)}, alt_T={sum(1 for r in rows if r['base']=='T')}")
    return rows

def pileup_context(bam, label, half=15):
    print(f"=== {label} base counts across {CHROM}:{POS-half}-{POS+half} (min MQ 0) ===")
    counts = {}
    for p in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=True, stepper="nofilter", min_base_quality=0):
        c = collections.Counter()
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                c["del/skip"] += 1
            else:
                c[pr.alignment.query_sequence[pr.query_position]] += 1
        counts[p.reference_pos + 1] = dict(c)
    for pos in sorted(counts):
        marker = " <-- POS" if pos == POS else ""
        nonref = {k: v for k, v in counts[pos].items() if k not in ("del/skip",)}
        print(pos, counts[pos], marker)

def local_mismatch_profile(bam, label):
    """For alt-supporting reads, list every mismatch vs ref to see misalignment vs clean SNV."""
    print(f"=== {label} mismatch profiles of alt(T)-carrying reads ===")
    bam_ref = bam.header.references
    # fetch reference via forward read: use pysam.get_sequence not available without fasta; instead tally mismatches relative to consensus of ref reads
    # simpler: use read.get_forward_qualities & cigar strings to show indels/mismatches
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        pos_in_q = None
        for qp, rp in read.get_aligned_pairs():
            if rp == POS0:
                pos_in_q = qp
                break
        if pos_in_q is None or read.query_sequence[pos_in_q] != "T":
            continue
        tags = dict(read.get_tags())
        print(json.dumps({
            "name": read.query_name, "flag": read.flag, "strand": "-" if read.is_reverse else "+",
            "cigar": read.cigarstring, "mapq": read.mapping_quality, "nm": tags.get("NM"),
            "start": read.reference_start + 1,
        }))

for fn, lab in ((open_tumor, "TUMOR"), (open_normal, "NORMAL")):
    bam = fn()
    per_read_detail(bam, lab)
    local_mismatch_profile(bam, lab)
    pileup_context(bam, lab)
    bam.close()