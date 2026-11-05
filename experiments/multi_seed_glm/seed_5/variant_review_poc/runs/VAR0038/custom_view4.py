import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 112935314
POS0 = POS1 - 1

def walk(aln):
    rp = aln.reference_start; qp = 0
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):
            for _ in range(ln):
                yield rp, qp; rp += 1; qp += 1
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qp += ln
        else:
            rp += ln

bt = bam_access.open_tumor()
reads = [r for r in bt.fetch(CHROM, POS0 - 400, POS1 + 400)
         if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail)
         and r.reference_end is not None]
col = collections.defaultdict(collections.Counter)
for r in reads:
    for rp, qp in walk(r):
        col[rp][r.query_sequence[qp].upper()] += 1

alt_reads, ref_reads = [], []
for r in reads:
    vb = None
    for rp, qp in walk(r):
        if rp == POS0:
            vb = r.query_sequence[qp].upper(); break
    if vb is None: continue
    (alt_reads if vb == "A" else ref_reads).append(r)

def diffs(r):
    out = []
    for rp, qp in walk(r):
        if rp == POS0: continue
        c = col[rp]; total = sum(c.values())
        cons, consn = c.most_common(1)[0]
        if r.query_sequence[qp].upper() != cons:
            out.append((rp, r.query_sequence[qp].upper(), cons, round(consn/total,2), total, r.query_qualities[qp]))
    return out

print("=== ALT reads: extra diffs vs consensus ===")
for r in alt_reads:
    d = diffs(r)
    print(f"NM={r.get_tag('NM')} cigar={r.cigarstring} len={r.query_length} diffs={d}")

print("=== REF reads with NM>=1: diffs vs consensus ===")
cnt = 0
for r in ref_reads:
    nm = r.get_tag("NM")
    if nm and nm >= 1:
        print(f"NM={nm} cigar={r.cigarstring} len={r.query_length} diffs={diffs(r)}")
        cnt += 1
print("ref reads with NM>=1:", cnt, "of", len(ref_reads))

# any indel in any read?
ind = [r.cigarstring for r in reads if any(op in (1,2) for op,_ in r.cigartuples)]
print("reads with I/D near site:", len(ind), ind[:5])
