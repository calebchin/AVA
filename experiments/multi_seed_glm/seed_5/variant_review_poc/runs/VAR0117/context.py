"""VAR0117 analysis 2: reference context + local error spectrum."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0117")
from bam_access import open_tumor, open_normal

POS = 96869818
IDX = POS - 1
CHROM = "chr12"

t = open_tumor()
# 1. reference context +/- 25bp around site (from a read spanning it)
for read in t.fetch(CHROM, IDX - 10, IDX + 11):
    if not read.is_unmapped and read.reference_start <= IDX - 20 and read.reference_end >= IDX + 20:
        ref = read.get_reference_sequence()
        lo = IDX - 20
        off = lo - read.reference_start
        print("REF context 96869793..96869843:")
        for i in range(off, off + 51):
            rp = read.reference_start + i
            if rp == IDX:
                print(f"   ... {ref[max(0,i-6):i]}[{ref[i].upper()}]{ref[i+1:i+7]} ...   (96869818=ref, caret=ALT SITE)")
        break

def mismatch_table(tag, bam):
    agg = collections.Counter()  # (rp, ref>alt, strand, bq_bin, dEnd_bin)
    per_pos = collections.defaultdict(collections.Counter)
    readlist = []
    W = 150
    for read in bam.fetch(CHROM, IDX - W, IDX + W):
        if read.is_unmapped or read.query_sequence is None:
            continue
        strand = "+" if not read.is_reverse else "-"
        seq = read.query_sequence
        qs = read.query_qualities
        L = len(seq)
        for triple in read.get_aligned_pairs(matches_only=True, with_seq=True):
            qp, rp = triple[0], triple[1]
            if rp is None or not (IDX - W <= rp <= IDX + W):
                continue
            qb, rb = seq[qp].upper(), triple[2].upper()
            if qb != rb:
                bq = qs[qp]
                dend = min(qp, L - 1 - qp)
                agg[(rp + 1, f"{rb}>{qb}", strand, bq, dend)] += 1
                per_pos[rp + 1][(f"{rb}>{qb}", strand, bq, dend)] += 1
        readlist.append(read)
    print(f"===== {tag}: mismatch spectrum in ±150bp ({len(readlist)} reads) =====")
    for (rp, chg, strand, bq, dend), c in sorted(agg.items()):
        print(f"  {rp} {chg} strand={strand} BQ={bq} distEnd={dend} count={c}")
    # alt-change-focused: any other C>G on + strand in window
    return agg

a = mismatch_table("TUMOR", t)
b = mismatch_table("NORMAL", open_normal())

# 2. fragment overlap check: do mates of alt reads cover the site?
print("\n===== mate coverage check for the 3 tumor alt reads =====")
alt_names = {
    "K00139:315:HKKFGBBXX:5:1113:12784:10950",
    "K00139:315:HKKFGBBXX:5:2206:24487:12972",
    "K00139:315:HKKFGBBXX:1:1107:20274:19987",
}
mates = {}
for read in t.fetch(CHROM, IDX - 600, IDX + 600):
    if read.query_name in alt_names and read.reference_start <= IDX < (read.reference_end or 0):
        is_alt_read = read.query_name
        seq = read.query_sequence
        base = None
        for triple in read.get_aligned_pairs(matches_only=True):
            if triple[1] == IDX:
                base = seq[triple[0]].upper()
        print(f"  {read.query_name} flag={read.flag} start={read.reference_start+1} "
              f"strand='{'+' if not read.is_reverse else '-'}' base_at_site={base} "
              f"startpos={read.reference_start+1}")
        mates[read.query_name] = True
for nm in sorted(alt_names):
    if nm not in mates:
        print(f"  {nm}: only one read of the fragment covers the site (no mate corroboration)")