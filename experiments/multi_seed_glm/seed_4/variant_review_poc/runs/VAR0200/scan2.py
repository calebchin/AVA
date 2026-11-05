"""Corrected scan: build per-position per-strand base counts, take read-consensus as
ref, and flag near the variant every position where reads disagree with the consensus
(mismatch sites) with the mismatch split by strand. Also report local T-consensus
positions with >=2 C-supporting reads."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr1", 159049177
P0 = POS - 1
W = 2000

def query_map(r):
    out_ref2q = {}
    refpos = r.reference_start
    qi = 0
    for op, ln in r.cigartuples:
        if op == 0 or op in (7, 8):
            for k in range(ln):
                out_ref2q[refpos + k] = qi + k
            refpos += ln; qi += ln
        elif op == 1:
            qi += ln
        elif op in (2, 3):
            refpos += ln
    return out_ref2q

def scan(bam, label):
    pos_counts = collections.defaultdict(lambda: {"+": collections.Counter(), "-": collections.Counter()})
    for r in bam.fetch(CHROM, P0 - W, P0 + W):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        strand = "+" if not r.is_reverse else "-"
        seq = r.query_sequence
        for rp, qpos in query_map(r).items():
            if P0 - W <= rp <= P0 + W:
                pos_counts[rp][strand][seq[qpos]] += 1
    print(f"===== {label} =====")
    flagged = 0
    for rp in sorted(pos_counts):
        fc, rc = pos_counts[rp]["+"], pos_counts[rp]["-"]
        tot = fc + rc
        if not tot:
            continue
        cons, n = tot.most_common(1)[0]
        if n / sum(tot.values()) < 0.75:
            continue  # low coverage or ambiguous site; skip
        for base in ("A", "C", "G", "T"):
            if base == cons:
                continue
            sf, sr = fc.get(base, 0), rc.get(base, 0)
            sf_tot, sr_tot = sum(fc.values()), sum(rc.values())
            if sf + sr >= 2 and (sf + sr) / (sf_tot + sr_tot) <= 0.25:
                flag = "  <<< VARIANT" if rp == P0 else ""
                flagged += 1
                print(f"{rp+1} cons={cons} {cons}->{base}: fwd={sf}/{sf_tot} rev={sr}/{sr_tot}{flag}")
    print(f"[{label}] minority-mismatch sites flagged: {flagged}\n")

scan(open_tumor(), "TUMOR")
scan(open_normal(), "NORMAL")