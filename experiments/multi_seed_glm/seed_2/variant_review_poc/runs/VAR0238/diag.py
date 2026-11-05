import sys, os, traceback
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr14"
POS1 = 94761506
POS0 = POS1 - 1

def try_op(fn, name):
    try:
        fn()
        print(f"[OK] {name}")
        return True
    except Exception as e:
        print(f"[FAIL] {name}: {type(e).__name__}: {e}")
        return False

print("=== TUMOR ===")
bt = open_tumor()
print("refs[:5]:", list(bt.get_reference_statistics())[:5] if hasattr(bt, 'get_reference_statistics') else "n/a")
lens = dict(zip(bt.references, bt.lengths))
ci = list(bt.references).index(CHROM) if CHROM in bt.references else -1
print("has chr14:", ci >= 0, "chr14 length:", lens.get(CHROM))
print("has_index:", bt.has_index())

def f_win():
    n = 0
    for r in bt.fetch(CHROM, POS0, POS0 + 1):
        n += 1
    print("  fetch window count:", n)

def f_pos_only():
    n = 0
    for r in bt.fetch(CHROM, POS0, POS0 + 50):
        n += 1
    print("  fetch 50bp window count:", n)

def f_pileup():
    n = 0
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0):
        n += len(col.pileups)
    print("  pileup depth:", n)

def f_stream_test():
    # stream whole chromosome from its linear-index start, break at our pos
    n = 0
    reached = False
    for r in bt.fetch(CHROM):
        if r.reference_end is not None and r.reference_end > POS0:
            reached = True
            break
        n += 1
        if n > 3_000_000:
            print("  stream: bailed after 3M reads before reaching pos")
            return
    print(f"  stream reached pos; scanned {n} earlier reads")

for name, fn in [("fetch 1bp window", f_win), ("fetch 50bp window", f_pos_only),
                 ("pileup", f_pileup), ("whole-chrom stream to pos", f_stream_test)]:
    print(name)
    try:
        fn()
    except Exception as e:
        print("  error:", type(e).__name__, e)
bt.close()

print("=== NORMAL ===")
bn = open_normal()
n = 0
try:
    for col in bn.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0):
        n += len(col.pileups)
    print("normal pileup depth:", n)
except Exception as e:
    print("normal error:", type(e).__name__, e)
bn.close()