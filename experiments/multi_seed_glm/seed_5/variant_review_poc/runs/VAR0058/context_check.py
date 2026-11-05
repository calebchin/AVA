import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0058")
from bam_access import open_tumor, open_normal
from collections import Counter, defaultdict
import json

CHROM, POS0 = "chr4", 72678009 - 1  # 0-based

W = 30  # context window

def collect(fh, label):
    pileup = defaultdict(Counter)   # pos -> base counts
    read_alts = []                  # per-read detail for reads carrying alt at POS0
    neighbor_calls = Counter()      # mismatches within +/-W on alt reads (other than POS0)
    nonalt_reads = 0
    for read in fh.fetch(CHROM, POS0 - W, POS0 + W):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        if read.reference_start is None:
            continue
        # map query positions -> reference positions
        blocks = {}
        qpos = 0
        rpos = read.reference_start
        for op, length in read.cigartuples or []:
            if op in (0, 7, 8):  # M/=/X
                for i in range(length):
                    blocks[rpos + i] = qpos + i
                qpos += length; rpos += length
            elif op == 1:  # I
                qpos += length
            elif op == 2:  # D
                rpos += length
            elif op == 4:  # S
                qpos += length
            elif op == 3:  # N
                rpos += length
            elif op in (5, 6):  # H/P
                pass
        if POS0 not in blocks:
            nonalt_reads += 1
            continue
        qp = blocks[POS0]
        base = seq[qp]
        bq = qual[qp] if qual is not None else None
        pileup[POS0][base] += 1
        if base == "T":
            detail = {
                "strand": "-" if read.is_reverse else "+",
                "bq": bq,
                "mq": read.mapping_quality,
                "read_len": read.infer_query_length(),
                "offset_in_read": qp,
                "is_read1": read.is_read1,
                "is_read2": read.is_read2,
                "start": read.reference_start + 1,
                "mate_start": (read.next_reference_start + 1) if read.next_reference_start else None,
                "insert_size": read.template_length,
                "cigar": read.cigarstring,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            }
            # count other mismatches within window against... we don't have ref; approximate: any base != consensus
            read_alts.append(detail)
    return {"label": label, "pileup_pos": dict(pileup[POS0]), "alt_reads": read_alts}

out = {}
for fh, label in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    out[label] = collect(fh, label)
    fh.close()

print(json.dumps(out, indent=1))