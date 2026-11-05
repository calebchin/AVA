"""Custom check for VAR0167: window noise profile + per-read context (read-only)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

CHROM, POS = "chr10", 132378892  # 1-based
VPOS0 = POS - 1  # 0-based
WIN = 60

def window_noise(aln_file, label):
    counts = {}
    for p in pysam.PileupColumn.fetch(aln_file, CHROM, VPOS0 - WIN, VPOS0 + WIN + 1):
        ref_base = None  # need reference base; get from pileup reads agreement is biased.
        counts[p.reference_id, p.reference_pos] = (p.n,)
    return counts

def mismatch_profile(aln_file, label):
    """For each read covering the variant, tabulate mismatches vs ref per offset window."""
    rows = []
    for read in aln_file.fetch(CHROM, VPOS0 - 1, VPOS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq, quals = read.query_sequence, read.query_qualities
        if seq is None:
            continue
        pairs = read.get_aligned_pairs(matches_only=True, with_seq=True)
        mm = []  # (read_pos, ref_pos, read_base, ref_base, bq)
        for rp, (rq, refp) in [(qpos, (pair[1], pair[2])) for pair in pairs for qpos in [pair[0]] if pair[0] is not None]:
            pass
        mm = [(p[0], p[1], seq[p[0]], p[2].upper(), quals[p[0]]) for p in pairs if p[0] is not None and p[2] is not None and seq[p[0]].upper() != p[2].upper()]
        is_alt = len(read.get_query_sequences(), ) > 0 and seq[read.get_reference_positions(VPOS0) - read.reference_start if read.get_reference_positions(VPOS0) is not None else -1].upper() == "C" if read.get_reference_positions(VPOS0) is not None else False
        rows.append({
            "is_alt": is_alt,
            "mapq": read.mapping_quality,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "mismatches": mm,
            "cigar": read.cigarstring,
            "start": read.reference_start,
        })
    return rows

for f, label in [(open_tumor(), "TUMOR"), (open_normal(), "NORMAL")]:
    print(f"===== {label} =====")
    # Per-position non-ref counts across +-30 bp window using pileup
    ref_f = f.get_reference_sequence if hasattr(f, "get_reference_sequence") else None
    pc = f.pileup(CHROM, VPOS0 - 30, VPOS0 + 31, truncate=True, stepper="nofilter", min_base_quality=0)
    print("pos, depth, base_counts(ref omitted first)")
    for col in pc:
        b = {}
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                b["-"] = b.get("-", 0) + 1
                continue
            qseq = pr.alignment.query_sequence
            if qseq is None:
                continue
            base = qseq[pr.query_position].upper()
            b[base] = b.get(base, 0) + 1
        line = f"{CHROM}:{col.reference_pos+1} d={col.n} " + " ".join(f"{k}:{v}" for k, v in sorted(b.items()))
        print(line)
    f.close()