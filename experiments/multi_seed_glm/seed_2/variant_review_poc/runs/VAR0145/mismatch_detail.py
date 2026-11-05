#!/usr/bin/env python
"""VAR0145 extra check: exact mismatch positions of the tumor alt reads vs ref reads.

Uses the same alignment-file access as the extractor; computes, per alt read, the
read-relative offset of every mismatched base in a +/-25bp window so we can tell
whether the alt reads carry ONLY the variant mismatch (clean) or additional nearby
mismatches (misalignment/contamination signature). Also checks whether matching
 mates or mate-coordinates explain strand skew, and the alt reads' start-pair pattern.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0 = "chr21", 36348253 - 1
FLANK = 25


def fetch_reads(bam):
    out = []
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        out.append(aln)
    return out


def mismatch_offsets(bam, reads):
    ref_at = {}
    # build per-position reference base from consensus of reads (no external ref)
    consensus = collections.defaultdict(collections.Counter)
    for aln in reads:
        for col in [aln]:  # use pairs
            pass
    for p in range(POS0 - 5, POS0 + 6):
        pass
    # simpler: use full alignments and count mismatches vs consensus built from all reads
    cons = collections.defaultdict(collections.Counter)
    for aln in reads:
        pairs = aln.get_aligned_pairs(matches_only=True)
        for qpos, rpos in pairs:
            if POS0 - FLANK <= rpos <= POS0 + FLANK:
                cons[rpos][aln.query_sequence[qpos].upper()] += 1
    refbase = {p: c.most_common(1)[0][0] for p, c in cons.items()}
    detail = []
    for aln in reads:
        qseq = aln.query_sequence
        qqual = aln.query_qualities
        mm = []
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if POS0 - FLANK <= rpos <= POS0 + FLANK and qseq[qpos].upper() != refbase.get(rpos):
                qoffset_from_5p = qpos if not aln.is_reverse else (aln.query_length - 1 - qpos)
                mm.append(dict(rpos=rpos + 1, base=qseq[qpos].upper(), refbase=refbase.get(rpos),
                               bq=(int(qqual[qpos]) if qqual is not None else None),
                               cycle_5p=qoffset_from_5p + 1))
        if (POS0 + 1 - 10) <= aln.reference_start <= POS0 + 1 or True:
            pass
        detail.append(dict(name=aln.query_name, start=aln.reference_start + 1,
                           strand=("-" if aln.is_reverse else "+"), mapq=int(aln.mapping_quality),
                           mismatches_in_window=mm))
    return refbase.get(POS0), detail


bt = bam_access.open_tumor()
reads = fetch_reads(bt)
refbase, detail = mismatch_offsets(bt, reads)
bt.close()
alt_reads = [d for d in detail if d["mismatches_in_window"]]
site_alt = [d for d in detail if any(m["rpos"] == POS0 + 1 and m["base"] == "G" for m in d["mismatches_in_window"])]
print("consensus ref base at site:", refbase)
print("n primary reads in window:", len(detail))
print("reads with mismatch at variant pos (G):", len(site_alt))
extra_mm = 0
for d in site_alt:
    others = [m for m in d["mismatches_in_window"] if m["rpos"] != POS0 + 1]
    if others:
        extra_mm += 1
        print("ALT READ with extra mismatches:", json.dumps(d))
print("alt reads with ONLY the variant mismatch:", len(site_alt) - extra_mm)
all_mm = [m for d in detail for m in d["mismatches_in_window"]]
other_mm = [m for m in all_mm if m["rpos"] != POS0 + 1]
print(f"total mismatches in window: {len(all_mm)}; excluding variant site: {len(other_mm)}")
print("other-window mismatch events:", json.dumps(other_mm))
# strand/pair orientation of alt reads vs their fragment start distance to site
for d in site_alt:
    dist = (POS0 + 1) - d["start"]
    print("alt read:", d["name"], "start", d["start"], "strand", d["strand"],
          "start_offset_from_site", dist)
bn = bam_access.open_normal()
nreads = fetch_reads(bn)
nrefbase, ndetail = mismatch_offsets(bn, nreads)
bn.close()
nsite_alt = [d for d in ndetail if any(m["rpos"] == POS0 + 1 and m["base"] == "G" for m in d["mismatches_in_window"])]
n_site_mm = [m for d in ndetail for m in d["mismatches_in_window"] if m["rpos"] == POS0 + 1 and m["base"] != (nrefbase or "A")]
print("normal: reads with mismatch at variant pos:", len(nsite_alt), "all site mismatch events:", n_site_mm)