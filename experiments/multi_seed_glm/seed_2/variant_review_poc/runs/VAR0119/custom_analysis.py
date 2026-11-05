"""Custom read-level checks for VAR0119 chr5:161359373 A>T.

Derived features beyond the shared extractor (my own copy in this dir):
  1. NM distribution of REF reads (to see if alt reads' NM=2-3 is elevated or baseline).
  2. Mismatch POSITIONS on alt reads vs a read-consensus, and how often ref reads
     mismatch at those same positions (shared local misalignment vs private noise).
  3. Neighboring-variant context: consensus support at nearby positions (pos±40).
  4. The single 'other' base in the normal: which base, which read, its BQ/MQ/strand.
  5. Full read names/tags of the 3 tumor alt reads.
All access strictly via bam_access open_tumor()/open_normal().
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 161359373
ZERO = POS - 1
W = 40  # window bp each side

def collect(bam, sample):
    reads = list(bam.fetch(CHROM, ZERO - W, ZERO + W + 1))
    cols = collections.defaultdict(collections.Counter)   # refpos -> base -> [n]
    bases = {}  # read name -> {refpos: (base, bq, mq, strand)}
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
            continue
        strand = "+" if not r.is_reverse else "-"
        d = {}
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if not (ZERO - W <= rp <= ZERO + W):
                continue
            bq = r.query_qualities[qp]
            if bq is None or bq <= 0:
                continue
            b = r.query_sequence[qp]
            cols[rp][b] += 1
            d[rp] = (b, bq, strand)
        bases[r.query_name + "|" + strand] = d
    consensus = {}
    othersupport = {}
    for rp, c in cols.items():
        tot = sum(c.values())
        best_b, best_n = c.most_common(1)[0]
        consensus[rp] = best_b
        if best_n / tot < 0.85:  # site with real disagreement -> nearby variant context
            othersupport[rp] = {b: n for b, n in c.items()}
    return reads, cols, consensus, othersupport

out = {}

# ---- TUMOR ----
treads, tcols, tcons, tothers = collect(open_tumor(), "tumor")
alts = []
refnms = []
altnms = []
alt_mismatchpos = {}
tum_other = []
for r in treads:
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
        continue
    strand = "+" if not r.is_reverse else "-"
    d = {}
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or not (ZERO - W <= rp <= ZERO + W):
            continue
        if r.query_qualities[qp] is None or r.query_qualities[qp] <= 0:
            continue
        d[rp] = (r.query_sequence[qp], r.query_qualities[qp])
    nmv = r.get_tag("NM") if r.has_tag("NM") else None
    base_at_site = d.get(ZERO, ("-", 0))[0]
    info = dict(name=r.query_name, strand=strand, base=base_at_site,
                bq=d.get(ZERO, ("-", 0))[1], mq=r.mapping_quality, nm=nmv,
                start=r.reference_start, cigar=r.cigarstring,
                read_len=r.query_length if r.query_length else None)
    if base_at_site == "T":
        alts.append(info)
        mism = sorted(rp for rp, (b, _) in d.items() if rp != ZERO and tcons.get(rp, ".") not in (".", b))
        alt_mismatchpos[r.query_name + "|" + strand] = [rp - ZERO for rp in mism]
        altnms.append(nmv)
    elif base_at_site == "A":
        refnms.append(nmv)
    elif d.get(ZERO, ("-", 0))[1] > 0:
        info["start"] = r.reference_start
        tum_other.append(info)

# how often ref reads mismatch at the alt reads' mismatch positions
shared = {}
all_altpos = sorted({p for v in alt_mismatchpos.values() for p in v})
for p in all_altpos:
    rp = ZERO + p
    disagree = 0
    tot = 0
    for r in treads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
            continue
        strand = "+" if not r.is_reverse else "-"
        for qp, rpp in r.get_aligned_pairs(matches_only=True):
            if rpp == rp:
                tot += 1
                if r.query_sequence[qp] != "A":
                    disagree += 1
                break
    shared[p] = dict(disagreeing=disagree, total=tot)

out["tumor"] = dict(
    ref_nm_count=refnms, ref_nm_median=sorted(refnms)[len(refnms)//2] if refnms else None,
    ref_nm_mean=(sum(refnms)/len(refnms)) if refnms else None,
    ref_nm_nonzero=sum(1 for x in refnms if x and x > 0),
    alt_nm_list=altnms,
    alt_mismatch_positions_relative=alt_mismatchpos,
    ref_reads_disagreeing_at_alt_mismatch_positions=shared,
    tumor_other_reads=tum_other,
    nearby_variable_sites={str(rp - ZERO): tothers for rp, tothers in sorted(tothers.items(), key=lambda x: abs(x[0] - ZERO))},
    alt_reads=alts,
)

# ---- NORMAL ----
nreads, ncols, ncons, nothers = collect(open_normal(), "normal")
norm_other = []
nrefnms = []
for r in nreads:
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.is_unmapped:
        continue
    strand = "+" if not r.is_reverse else "-"
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == ZERO:
            b, q = r.query_sequence[qp], r.query_qualities[qp]
            if q <= 0:
                continue
            if b != "A":
                norm_other.append(dict(name=r.query_name, strand=strand, base=b, bq=q,
                                       mq=r.mapping_quality, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                                       start=r.reference_start))
            else:
                nrefnms.append(r.get_tag("NM") if r.has_tag("NM") else None)
            break
out["normal"] = dict(
    other_reads_at_site=norm_other,
    ref_nm_median=sorted(nrefnms)[len(nrefnms)//2] if nrefnms else None,
    ref_nm_mean=(sum(nrefnms)/len(nrefnms)) if nrefnms else None,
    nearby_variable_sites=nothers,
)

def defaultjson(o):
    try:
        return sorted(set(o))
    except Exception:
        return str(o)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0119/custom_analysis.json", "w") as f:
    json.dump(out, f, indent=1, default=defaultjson)

print(json.dumps(out, indent=1, default=defaultjson))