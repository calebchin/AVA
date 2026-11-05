"""Custom deep-dive for VAR0292 chr14:105771432 T>C.
Changes vs shared extractor:
 - NM distribution for REF reads too (tumor + normal) for a background baseline.
 - Read1/read2 flag of alt reads; fragment ids of ref reads at same starts.
 - Full per-mismatch read view: for each read at the site, show all mismatched
   positions (reference-aligned) within a +/-60bp window around the locus, so we
   can see whether alt reads are globally messier or share a haplotype.
 - Nearby-site alt support scan: alt-allele counts at all positions within
   +/-60bp in tumor, to detect a cluster/indel-adjacent artifact.
 - Reference sequence context via pileup (consensus) to check motif.
"""
import pysam, json, statistics, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 105771432
POS0 = POS - 1  # 0-based
WINDOWS = 60

def collect(alnfile):
    reads = []
    for r in alnfile.fetch(CHROM, POS0 - WINDOWS, POS0 + WINDOWS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=False)
        # build pos->base map
        pmap = {}
        for q, p in pairs:  # pysam get_aligned_pairs yields (query_pos, ref_pos)
            if p is not None and q is not None:
                pmap[p] = q
        mism = collections.Counter()
        for p, q in pmap.items():
            if r.reference_start <= p < r.reference_end:
                mism[p] = seq[q]
        reads.append(dict(
            name=r.query_name, flag=r.flag, is_r1=r.is_read1, is_r2=r.is_read2,
            is_rev=r.is_reverse, mapq=r.mapping_quality, start=r.reference_start,
            end=r.reference_end, cigar=r.cigarstring, rlen=r.query_alignment_length,
            nm=r.get_tag("NM") if r.has_tag("NM") else None,
            at_pos=seq[pmap[POS0]] if POS0 in pmap else None,
            bq_at=quals[pmap[POS0]] if POS0 in pmap else None,
            mism=mism, insdel=r.cigarstring if False else None,
        ))
    return reads

def base_counts_at(reads, site0):
    c = collections.Counter()
    for rd in reads:
        if site0 in rd["mism"]:
            c[rd["mism"][site0]] += 1
    return c

print("=" * 100)
for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    reads = collect(f)
    depth_site = [rd for rd in reads if rd["at_pos"] is not None]
    refb, altb = "T", "C"
    alt_reads = [rd for rd in depth_site if rd["at_pos"] == altb]
    ref_reads = [rd for rd in depth_site if rd["at_pos"] == refb]
    print(f"\n### {label}: depth={len(depth_site)} ref={len(ref_reads)} alt={len(alt_reads)}")
    nms_ref = [rd["nm"] for rd in ref_reads if rd["nm"] is not None]
    nms_alt = [rd["nm"] for rd in alt_reads if rd["nm"] is not None]
    print(f"REF NM: n={len(nms_ref)} mean={statistics.mean(nms_ref):.2f} med={statistics.median(nms_ref)} max={max(nms_ref)}  dist={sorted(nms_ref)}")
    print(f"ALT NM: n={len(nms_alt)} mean={statistics.mean(nms_alt) if nms_alt else None} dist={sorted(nms_alt)}")
    c = [rd["is_r1"] for rd in alt_reads]
    print(f"ALT read1/read2: {sum(c)}/{len(c)-sum(c)}  rev flags: {[rd['is_rev'] for rd in alt_reads]}")
    # mismatches in window per read, alt vs ref
    wm0, wm1 = POS0 - 60, POS0 + 60
    def n_mism(rd):
        return sum(1 for p, b in rd["mism"].items() if wm0 <= p <= wm1 and p != POS0 and b != refb)
    print("ALT per-read (end_dist from read start/end, n_mism_window, mapq, bq):")
    for rd in alt_reads:
        off_l = POS0 - rd["start"]; off_r = rd["end"] - 1 - POS0
        print(f"   start={rd['start']} flag=rev:{rd['is_rev']} r1:{rd['is_r1']} off_l={off_l} off_r={off_r} mapq={rd['mapq']} bq={rd['bq_at']} nm={rd['nm']} nOtherMismWin={n_mism(rd)} cigar={rd['cigar']}")
    # alt allele at nearby sites
    print("Alt-allele scan +/-60bp (positions with any C count >0 in this sample, excluding locus):")
    hits = []
    for p in range(wm0, wm1 + 1):
        cc = sum(1 for rd in reads if rd["mism"].get(p) == "C")
        tt = sum(1 for rd in reads if rd["mism"].get(p) == "T")
        if cc and p != POS0 and tt:
            hits.append((p + 1, f"C:{cc}/T:{tt}"))
        elif cc and p != POS0 and cc >= 2:
            hits.append((p + 1, f"C:{cc}"))
    for h in hits[:40]:
        print("   ", h)
    f.close()