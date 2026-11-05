"""VAR0117 analysis 3: indels near site, and exact tail inspection of alt reads."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0117")
from bam_access import open_tumor, open_normal

POS = 96869818
IDX = POS - 1
CHROM = "chr12"
t, n = open_tumor(), open_normal()

# --- indel scan in +/- 60 bp, both samples ---
for tag, bam in (("TUMOR", t), ("NORMAL", n)):
    indels = []
    for read in bam.fetch(CHROM, IDX - 60, IDX + 60):
        if read.is_unmapped:
            continue
        for op, ln in read.cigartuples or []:
            if op in (1, 2):
                # find ref pos by walking
                rp = read.reference_start
                qp = 0
                for o2, l2 in read.cigartuples:
                    if o2 == 0:
                        rp += l2; qp += l2
                        if IDX - 60 <= rp <= IDX + 60 and op == 1:
                            indels.append((rp, "INS", l2, read.query_name, read.query_sequence[qp:qp+l2]))
                    elif o2 == 1:
                        if IDX - 60 <= rp <= IDX + 60:
                            indels.append((rp, "INS", l2, read.query_name, read.query_sequence[qp:qp+l2]))
                        qp += l2
                    elif o2 == 2:
                        if IDX - 60 <= rp <= IDX + 60:
                            indels.append((rp, "DEL", l2, read.query_name, ""))
                        rp += l2
                    elif o2 == 4:
                        qp += l2
                    elif o2 in (5, 6):
                        pass
    print(f"=== {tag}: indels within +/-60bp: {len(indels)}")
    for x in indels:
        print("   ", x)

# --- alignment details of the suspect double-mismatch alt read ---
name = "K00139:315:HKKFGBBXX:5:1113:12784:10950"
for read in t.fetch(CHROM, IDX - 200, IDX + 200):
    if read.query_name == name and read.reference_start <= IDX < (read.reference_end or 0):
        ref = read.get_reference_sequence()
        seq = read.query_sequence
        qs = read.query_qualities
        pairs = read.get_aligned_pairs(with_seq=True)
        print("\n=== ALT READ 1 tail (last 25 aligned columns) ===")
        rows = []
        for p in pairs:
            qp, rp, rb = p[0], p[1], (p[2] if len(p) > 2 else None)
            if rp is not None and rp >= IDX - 12:
                rows.append((qp, rp, (seq[qp].upper() if qp is not None else '-'),
                             (rb.upper() if rb else '='), (qs[qp] if qp is not None else '-')))
        for qp, rp, qb, rb, bq in rows:
            mark = " <<< SITE" if rp == IDX else ("   <<< MISMATCH" if qb != rb else "")
            print(f"  ref={rp+1} read[{qp}]={qb} bq={bq} ref={rb} {mark}")

# --- the other read with A>G at 96869815 (BQ22): full identity/context ---
print("\n=== other tumor reads with a mismatch at 96869815 ===")
for read in t.fetch(CHROM, IDX - 60, IDX + 60):
    if read.is_unmapped or read.query_sequence is None:
        continue
    seq = read.query_sequence
    for triple in read.get_aligned_pairs(matches_only=True, with_seq=True):
        if triple[1] == IDX - 3:  # 0-based 96869815
            qb, rb = seq[triple[0]].upper(), triple[2].upper()
            if qb != rb:
                print(f"  {read.query_name} start={read.reference_start+1} str={'+' if not read.is_reverse else '-'} "
                      f"len={len(seq)} bq={read.query_qualities[triple[0]]} NM={read.get_tag('NM') if read.has_tag('NM') else '?'} "
                      f"chg={rb}>{qb} qpos={triple[0]}/{len(seq)-1}")

# --- context check: what do ref reads at the site look like in the 69818-neighborhood cycle ----
print("\n=== tumor ref-forward reads with site near read end (dEnd<=8), their site BQ ===")
cnt = 0
for read in t.fetch(CHROM, IDX - 1, IDX + 2):
    if read.is_unmapped or read.query_sequence is None:
        continue
    seq = read.query_sequence
    for triple in read.get_aligned_pairs(matches_only=True, with_seq=False):
        if triple[1] == IDX:
            qp = triple[0]
            dend = min(qp, len(seq) - 1 - qp)
            b = seq[qp].upper()
            bq = read.query_qualities[qp]
            if dend <= 8:
                print(f"  {read.query_name} base={b} bq={bq} dEnd={dend} str={'+' if not read.is_reverse else '-'} start={read.reference_start+1}")
                cnt += 1
print(f"  (n={cnt})")