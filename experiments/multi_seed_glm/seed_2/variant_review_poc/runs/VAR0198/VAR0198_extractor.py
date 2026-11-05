"""Custom follow-up analysis for VAR0198 (chr15:54556870 G>A).

Copied concept from the shared extractor; adds:
- per-read full mismatch inventory (MD/NM) for ALL reads at the site, so alt
  reads can be compared to ref reads (are alt reads the same pile of
  misaligned reads, or clean?)
- read-position of each alt base within full read length (both ends)
- local reference context (-4..+4) assembled from consensus of ref reads
- neighbor-mismatch check: shared off-site mismatches among alt reads
- normal re-check at exact alt position with same read inventory
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 54556870, "G", "A"
OUT = os.path.dirname(os.path.abspath(__file__))

def read_inventory(bam, name):
    reads = []
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=True)
        base = bq = None
        for q, p in pairs:
            if p == POS - 1:
                base = seq[q]
                bq = qual[q]
                break
        if base is None:
            continue
        md = r.get_tag("MD") if r.has_tag("MD") else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # off-site mismatches (positions aligned in read coords via pairs)
        mism = []
        if md:
            pos_ref = r.reference_start
            num = ""
            for ch in md:
                if ch.isdigit():
                    num += ch
                else:
                    pos_ref += int(num or 0); num = ""
                    if ch == "^":
                        pass
                    else:
                        if pos_ref != POS - 1:
                            mism.append((pos_ref + 1, ch))
                        pos_ref += 1
        qpos = None
        for q, p in pairs:
            if p == POS - 1:
                qpos = q
        rl = r.query_length
        reads.append(dict(
            name=name, qname=r.query_name, strand="-" if r.is_reverse else "+",
            base=base, bq=bq, mq=r.mapping_quality, nm=nm, md=md,
            qpos=qpos, read_len=rl,
            dist_to_start=qpos if qpos is not None else None,
            dist_to_end=(rl - 1 - qpos) if qpos is not None else None,
            start=r.reference_start,
            off_mism=mism,
            dup=bool(r.is_duplicate), proper=r.is_proper_pair,
        ))
    return reads

t = read_inventory(open_tumor(), "tumor")
n = read_inventory(open_normal(), "normal")

def summarize(reads):
    c = collections.Counter(r["base"] for r in reads)
    out = {"counts": dict(c), "n": len(reads)}
    alt = [r for r in reads if r["base"] == ALT]
    ref = [r for r in reads if r["base"] == REF]
    out["alt"] = alt
    out["alt_nm"] = sorted(r["nm"] for r in alt)
    out["ref_nm"] = sorted(r["nm"] for r in ref)
    out["alt_bq"] = sorted(r["bq"] for r in alt)
    out["ref_bq"] = sorted(r["bq"] for r in ref)
    out["alt_mq"] = sorted(r["mq"] for r in alt)
    # mismatch sites seen across reads
    mm = collections.Counter()
    for r in alt:
        for m in r["off_mism"]:
            mm[m] += 1
    out["alt_offsite_mismatch_positions"] = mm.most_common()
    mmr = collections.Counter()
    for r in ref:
        for m in r["off_mism"]:
            mmr[m] += 1
    out["ref_offsite_mismatch_positions"] = mmr.most_common(15)
    # alt read read-lengths and position context
    out["alt_read_detail"] = [
        {"strand": r["strand"], "bq": r["bq"], "mq": r["mq"], "nm": r["nm"],
         "read_len": r["read_len"], "dist_to_start": r["dist_to_start"],
         "dist_to_end": r["dist_to_end"], "start": r["start"],
         "md": r["md"], "dup": r["dup"], "proper": r["proper"],
         "off_mism": r["off_mism"]} for r in alt]
    out["alt_starts"] = sorted(r["start"] for r in alt)
    # mate info: do alt reads pair with reads that also show alt?
    return out

ts = summarize(t)
nsp = summarize(n)

# local context (ref consensus around site) from tumor ref reads
# assemble local consensus reference +-10bp from all tumor ref reads
def context(bam):
    acc = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, POS - 11, POS + 10):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for q, p in r.get_aligned_pairs(matches_only=True):
            if POS - 11 <= p < POS + 10:
               acc[p][r.query_sequence[q]] += 1
    cons = "".join([acc[p].most_common(1)[0][0] if acc[p] else "N" for p in range(POS - 11, POS + 10)])
    return cons

tumor_ctx = context(open_tumor())
print(json.dumps({
    "tumor_site_pos0": POS - 1,
    "ref_context_pm10": tumor_ctx,
    "tumor": {k: v for k, v in ts.items() if k not in ("alt",)},
    "normal": {k: v for k, v in nsp.items() if k not in ("alt",)},
}, indent=2, default=str))