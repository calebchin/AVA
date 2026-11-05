# Custom supplementary view for VAR0005 chr3:77541275 C>T
# Uses the shared bam_access helper (read-only) to inspect read-level detail not
# in the stock extractor output:
#   1) mismatch profile of alt reads across +/-15bp window (neighbor-variant / misalignment check)
#   2) reference base sequence context around the site
#   3) per-alt-read QNAME overlap vs normal reads (index-hopping check)
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM="chr3"; POS=77541275; REF="C"; ALT="T"
WIN=15
out={}

def pileup_window(bam, want_alt_names=None):
    cols=collections.defaultdict(lambda: collections.Counter())
    qual=collections.defaultdict(list)
    names=collections.defaultdict(set)
    start=POS-1-WIN; end=POS-1+WIN
    for r in bam.fetch(CHROM, start, end):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.mapq<20:
            continue
        for qp, q in r.get_aligned_pairs(with_seq=False):
            if qp is None: continue
            rp = r.reference_start + qp
            if start <= rp <= end:
                b = r.seq[qp]
                cols[rp][b]+=1
                qual[rp].append(r.query_qualities[qp])
                if b == ALT:
                    names[rp].add(r.query_name)
    return cols, names

def refbase(bam):
    for r in bam.fetch(CHROM, POS-1, POS):
        # derive base at POS-1 offset from aligned pairs referencing seq; fallback: use first read
        i = POS-1 - r.reference_start
        return r.seq[i]
    return None

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    cols, altnames = pileup_window(bam)
    # context string of consensus around site
    ctx=[]
    for p in range(POS-1-WIN, POS-1+WIN+1):
        c=cols.get(p)
        if c:
            base,count = c.most_common(1)[0]
            ctx.append(base.upper() if count>=3 else base.lower())
        else:
            ctx.append("?")
    out[label] = {
        "context_-15..+15": "".join(ctx),
        "positions_with_nonref": {
            str(p+1): dict(c) for p,c in sorted(cols.items())
            if set(c) - {REF.lower(), REF.upper()}
        },
        "alt_read_names": sorted(altnames.get(POS-1, set())),
    }
    bam.close()

out["shared_alt_names_tumor_vs_normal"] = sorted(set(out["tumor"]["alt_read_names"]) & set(out["normal"]["alt_read_names"]))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0005/custom_window.json","w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))