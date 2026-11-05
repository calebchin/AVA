#!/usr/bin/env python
"""Custom extra-view extractor for VAR0035 (my modified copy, run in my workdir).

Adds features the stock extractor does not compute:
  * fragment/orientation view: read1/read2 x strand contingency for ref vs alt
    (F1R2/F2R1 orientation-bias artifact check), and whether an alt read's MATE
    also covers the locus and what base it shows there.
  * local error context: per-read mismatch count within +/-35bp of the locus for
    alt vs ref reads, with the offset distribution of those mismatches.
  * sequence context (trinucleotide) at the locus from the read consensus.
Fetch-based (no long-lived pileup columns). Reads only the two alignment files
via bam_access. No labels, no network beyond the BAM streams themselves.
"""
import json, os, sys, time
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr9", 88422638
POS0 = POS1 - 1
REF, ALT = "C", "A"
HALF = 35


def fetch_reads(bam, chrom, start0, end0, tries=4):
    last = None
    for i in range(tries):
        try:
            return list(bam.fetch(chrom, start0, end0))
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise last


def collect(bam):
    """Return [(qname, read1, rev, ref->base map, bq map, mapq, nm, ref_start, next_ref)] for primary reads."""
    reads = {}
    for aln in fetch_reads(bam, CHROM, POS0 - HALF, POS0 + HALF + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        key = (aln.query_name, aln.is_read1 if aln.is_paired else None)
        seq = aln.query_sequence
        quals = aln.query_qualities
        refpos = aln.get_reference_positions(full_length=False)
        bmap, qmap = {}, {}
        for i, p in enumerate(refpos):
            if POS0 - HALF <= p <= POS0 + HALF:
                bmap[p] = seq[i].upper()
                qmap[p] = int(quals[i]) if quals is not None else None
        r = reads.setdefault(key, dict(qname=aln.query_name, rev=aln.is_reverse,
                                       r1=aln.is_read1 if aln.is_paired else None,
                                       mapq=int(aln.mapping_quality),
                                       nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                                       ref_start=int(aln.reference_start),
                                       ref_end=(int(aln.reference_end)
                                                if aln.reference_end is not None else None),
                                       next_ref=int(aln.next_reference_start) if aln.next_reference_id >= 0 else None,
                                       bmap={}, qmap={}))
        r["bmap"].update(bmap)
        r["qmap"].update(qmap)
    return reads


def consensus(reads):
    counts = defaultdict(Counter)
    for r in reads.values():
        for p, b in r["bmap"].items():
            if r["qmap"][p] is not None and r["qmap"][p] >= 30:
                counts[p][b] += 1
    return dict((p, c.most_common(1)[0][0]) for p, c in counts.items())


def process(name):
    bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
    refseq = consensus(collect(bam))
    bam.close()
    results = {}
    for sample in ("tumor", "normal"):
        bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
        reads = collect(bam)
        bam.close()
    # not used further
    return refseq, None


# ---- main pass ----
bt = bam_access.open_tumor()
tumor_reads = collect(bt)
bt.close()
REFSEQ = consensus(tumor_reads)
center = POS0
ctx_tri = "".join(REFSEQ.get(POS0 + o, "?") for o in range(-1, 2))
ctx11 = "".join(REFSEQ.get(POS0 + o, "?") for o in range(-5, 6))

bn = bam_access.open_normal()
normal_reads = collect(bn)
bn.close()

out = {}
for name, reads in (("tumor", tumor_reads), ("normal", normal_reads)):
    covering = [r for r in reads.values() if center in r["bmap"]]
    ref = [r for r in covering if r["bmap"][center] == REF]
    alt = [r for r in covering if r["bmap"][center] == ALT]
    other = [r for r in covering if r["bmap"][center] not in (REF, ALT)]
    # dedupe overlapping mates: if both mates of a qname cover center, keep both flagged
    qs = Counter(r["qname"] for r in covering)
    overlap_pairs = sum(1 for q, c in qs.items() if c == 2)
    # alt fragment table with mate info
    by_qname = defaultdict(list)
    for r in reads.values():
        by_qname[r["qname"]].append(r)
    a_table = []
    for r in alt:
        mates = [m for m in by_qname[r["qname"]] if m is not r]
        mate = mates[0] if mates else None
        mate_base = mate["bmap"].get(center) if mate else None
        mism = Counter()
        for p, b in r["bmap"].items():
            if p in REFSEQ and b != REFSEQ[p]:
                mism[p - center] += 1
        cyc_qpos = None
        # recompute cycle: find position of center in aligned query
        # (qpos list): use sorted refpos; approximate via index
        keys = sorted(r["bmap"].keys())
        idx = keys.index(center)
        cyc_from_start = idx
        cyc_from_end = len(keys) - 1 - idx
        a_table.append(dict(qname=r["qname"], rev=r["rev"],
                            orientation=("F1" if r["r1"] else "F2") + ("R" if r["rev"] else "F"),
                            bq=r["qmap"][center], mapq=r["mapq"], nm=r["nm"],
                            ref_start=r["ref_start"], mate_covers_center=mate_base is not None,
                            mate_base=mate_base, cyc_from_start=cyc_from_start,
                            cyc_from_end=cyc_from_end,
                            win_mismatch_offsets=dict(sorted(mism.items())),
                            win_mismatch_total=sum(mism.values())))
    ref_mism = []
    off_dist = Counter()
    for r in ref:
        for p, b in r["bmap"].items():
            if p in REFSEQ and b != REFSEQ[p]:
                ref_mism.append(p - center)
                off_dist[p - center] += 1
    out[name] = dict(
        center_depth=len(covering), ref=len(ref), alt=len(alt), other=len(other),
        overlap_pairs=overlap_pairs,
        ref_orientation=dict(Counter(("F1" if r["r1"] else "F2") + ("R" if r["rev"] else "F") for r in ref)),
        alt_orientation=dict(Counter(("F1" if r["r1"] else "F2") + ("R" if r["rev"] else "F") for r in alt)),
        alt_table=a_table,
        alt_mean_win_mism=round(sum(a["win_mismatch_total"] for a in a_table) / len(a_table), 3) if a_table else None,
        ref_mean_win_mism=round(len(ref_mism) / len(ref), 4) if ref else None,
        ref_mismatch_offset_hist=dict(sorted(Counter(ref_mism).items())) if ref_mism else {},
    )
out["context_tri"] = ctx_tri
out["context_11"] = ctx11

out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json")
with open(out_path, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))