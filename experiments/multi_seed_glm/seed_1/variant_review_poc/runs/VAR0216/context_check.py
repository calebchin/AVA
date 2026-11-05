import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 48508362  # 1-based
POS0 = POS - 1

tf = open_tumor()
region = tf.fetch("chr7", POS0 - 5, POS0 + 6)  # context window

# Extract contiguous reference context by finding a read spanning the position
ctx = None
for r in region:
    if r.reference_start <= POS0 and r.reference_end and r.reference_end > POS0:
        if r.reference_end - r.reference_start >= 15:
            seq = r.query_sequence
            off = POS0 - r.reference_start
            ctx = seq[max(0, off-10): off+11]
            ref_base = seq[off]
            break
print("context(+/-10bp, from a spanning read):", ctx)
print("spanning-read base at pos:", ref_base)

# NM distribution among REF reads at the position (tumor), and mate overlap check for alt reads
from collections import Counter
ref_nm = Counter()
alt_reads = []
for r in tf.fetch("chr7", POS0, POS0 + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.reference_start <= POS0 and r.reference_end and r.reference_end > POS0:
        qpos = POS0 - r.reference_start
        # adjust for indel gap at this position
        if len(r.cigartuples) > 1:
            cum = 0
            for op, ln in r.cigartuples:
                if op in (4,):
                    if cum <= qpos: pass
                if op == 0:
                    cum += ln
                elif op == 1:
                    cum += ln
                elif op == 7 or op == 8:
                    break
        base = r.query_sequence[qpos] if qpos < len(r.query_sequence) else None
        if base is None:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if base == "A":
            alt_reads.append({
                "qname": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "mate_strand": None,
                "nm": nm,
                "start": r.reference_start,
                "end": r.reference_end,
                "proper": r.is_proper_pair,
                "mate_start": r.next_reference_start if r.next_reference_start > 0 else None,
                "dup": r.is_duplicate,
            })
        else:
            ref_nm[nm] = ref_nm.get(nm, 0) + 1

print("tumor REF-read NM distribution:", dict(sorted(ref_nm.items(), key=lambda x: -x[1])[:6]))
print("tumor alt read count (re-derived):", len(alt_reads))
for a in alt_reads:
    print(json.dumps(a))
tf.close()

nf = open_normal()
alt_n = 0
tot = 0
for r in nf.fetch("chr7", POS0, POS0 + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.reference_start <= POS0 and r.reference_end and r.reference_end > POS0:
        qpos = POS0 - r.reference_start
        base = r.query_sequence[qpos] if qpos < len(r.query_sequence) else None
        if base:
            tot += 1
            if base == "A":
                alt_n += 1
print(f"normal re-derived: total={tot} alt(A)={alt_n}")
nf.close()