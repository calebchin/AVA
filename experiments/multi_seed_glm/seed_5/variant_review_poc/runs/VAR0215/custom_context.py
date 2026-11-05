"""Custom context analysis for VAR0215 chr16:35201211 T>C.
Looks at strand-specific mismatch rates in a +-25bp window (context artifact
signal), per-read detail for alt reads (mismatch positions, base quality
context), and neighborhood sequence composition.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr16"
POS0 = 35201211 - 1          # 0-based variant position
LO, HI = POS0 - 30, POS0 + 30  # 0-based window [inclusive, exclusive)

def fetch(f):
    return f.fetch(CHROM, LO, HI)

def pileup_strand_mismatches(f, sample):
    """For each window position: counts of A/C/G/T reads by strand, and 'non-ref'
    is meaningless without reference; instead report full base composition by strand
    so we can see strand-specific error enrichment vs the majority base."""
    comp = {}
    starts = collections.Counter()
    for col in f.pileup(CHROM, LO, HI, truncate=True, stepper="nofilter",
                        min_base_quality=0, flag_filter=0):
        p = col.reference_pos
        c = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                c[("del", r.alignment.is_reverse)] += 1
                continue
            q = r.alignment.query_sequence[r.query_position]
            bq = r.alignment.query_qualities[r.query_position]
            if bq < 20:
                q = "low"
            c[(q, r.alignment.is_reverse)] += 1
        comp[p] = dict(c)
    return comp

out = {}
for name, f in (("tumor", open_tumor()), ("normal", open_normal())):
    comp = {}
    for col in f.pileup(CHROM, LO, HI, truncate=True, stepper="nofilter",
                        min_base_quality=0, flag_filter=1024):
        p = col.reference_pos
        c = collections.defaultdict(collections.Counter)
        for r in col.pileups:
            a = r.alignment
            if r.is_del or r.is_refskip:
                key = ("-", "del")
            else:
                key = (a.query_sequence[r.query_position], "+" if not a.is_reverse else "-")
            bqs = a.query_qualities[r.query_position] if not (r.is_del or r.is_refskip) else 0
            c[key]["n"] += 1
            if key[0] == "C" and p == POS0 and bqs >= 30:
                c[key]["hi_q"] += 1
        comp[p] = {f"{k[0]}@{k[1]}": v for k, v in sorted(c.items())}
    out[name] = comp
    f.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0215/window_base_comp.json", "w") as fh:
    json.dump({name: {str(p): v for p, v in comp.items()} for name, comp in out.items()}, fh, indent=1)

# Summarize: per position, forward vs reverse counts of each base
for name, comp in out.items():
    print(f"=== {name} ===")
    for p in sorted(comp):
        d = comp[p]
        fwd = {k[0]: d[f"{k[0]}@+"]['n'] for k in list(d) if k.endswith('@+')} if isinstance(list(d)[0], tuple) else None
        # printed below in a compact custom way from the dict-of-dicts form
    # compact print
    for p in sorted(comp):
        d = comp[p]
        items = []
        for k, v in d.items():
            items.append(f"{k}={v['n']}" + (f"(hq={v['hi_q']})" if v.get('hi_q') else ""))
        mark = " <-- VARIANT" if p == POS0 else ""
        print(f"{CHROM}:{p+1}  " + "  ".join(items) + mark)