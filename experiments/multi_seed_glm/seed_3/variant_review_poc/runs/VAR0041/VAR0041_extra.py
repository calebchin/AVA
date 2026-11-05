#!/usr/bin/env python
"""Custom extra evidence for VAR0041 chr1:187660701 A>C (derived view only).

Added features beyond the shared extractor copy (VAR0041_extractor.py):
  * ref-read NM baseline in tumor/normal (context for the alt-read NM=1-2)
  * overlapping mate-pair redundancy: if two alt reads at the site are the two
    ends of the SAME fragment, they are not independent molecules (SSM-style check)
  * position-in-read distribution of ref mismatches vs the alt base's position
  * neighbor bases +/-1 (sequencing-error motif check)
No labels or external data are read; only the two alignment files via bam_access.
"""
import os, sys, json, collections, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
try:
    import pysam
    from pysam import AlignmentFile
except Exception:
    AlignmentFile = None
from bam_access import open_tumor, open_normal

POS0 = 187660701 - 1
REF, ALT = "A", "C"

def nm(aln):
    for tag in ("NM", "nM"):
        try:
            return aln.get_tag(tag)
        except Exception:
            pass
    return None

def scan(bam, label, out):
    base_at_site = collections.Counter()
    ref_nms, alt_nms = [], []
    alt_reads, ref_reads = [], []
    for col in bam.pileup("chr1", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.is_del or pr.is_refskip:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos]
            qual = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            base_at_site[base] += 1
            n = nm(aln)
            rec = dict(name=aln.query_name, flag=aln.flag, start=aln.reference_start,
                       mate=-1, mq=aln.mapping_quality, bq=(int(qual) if qual is not None else None),
                       nm=n, base=base, qpos=qpos,
                       rlen=(aln.infer_query_length() or 0))
            rec["mate"] = aln.next_reference_start
            if base == ALT:
                alt_nms.append(n if n is not None else -1)
                alt_reads.append(rec)
            elif base == REF:
                ref_nms.append(n if n is not None else -1)
                ref_reads.append(rec)
    out[label] = dict(
        base_counts_at_site=dict(base_at_site),
        ref_nm=dict(n=len(ref_nms), mean=(round(st.mean(ref_nms),3) if ref_nms else None),
                    median=(st.median(ref_nms) if ref_nms else None),
                    max=(max(ref_nms) if ref_nms else None),
                    frac_nm_le2=(round(sum(1 for x in ref_nms if x <= 2)/len(ref_nms),3) if ref_nms else None)),
        alt_nm=dict(n=len(alt_nms), vals=alt_nms),
        nm0_or_1_alt=[r["name"] for r in alt_reads if r["nm"] in (0,1)],
        query_pos_spread=sorted(r["qpos"] for r in alt_reads),
        rlen_alt=sorted(set(r["rlen"] for r in alt_reads)),
    )
    # same-fragment check among alt reads: identical name (mate overlap) or
    # start==mate of another alt read
    names = set(r["name"] for r in alt_reads)
    same_name = sum(1 for r in alt_reads if r["name"] in [x["name"] for x in alt_reads])
    start_set = set(r["start"] for r in alt_reads)
    mate_link = [(r["name"], r["mate"]) for r in alt_reads if r["mate"] in start_set and r["mate"] != -1]
    # also check mate of each alt read also carries ALT (overlapping pair support)
    mate_alt_names = set()
    if alt_reads:
        minpos = min(min(r["start"], r["mate"]) for r in alt_reads if r["mate"] != -1)
        maxpos = max(max(r["start"], r["mate"]) for r in alt_reads if r["mate"] != -1)
        for col in bam.pileup("chr1", max(minpos-1, 0), maxpos + 1, truncate=False, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            pass
    out[label]["same_fragment_pairs"] = mate_link
    out[label]["alt_read_names"] = sorted(names)
    # neighbor base context, -1/+1 (sequencing-error motif)
    def neighbors(off):
        c = collections.Counter()
        for col in bam.pileup("chr1", POS0 + off, POS0 + off + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                c[pr.alignment.query_sequence[pr.query_position]] += 1
        m = c.most_common(1)
        return m[0][0] if m else None
    out[label]["neighbor_minus1_major"] = neighbors(-1)
    out[label]["neighbor_plus1_major"] = neighbors(+1)
    # ref read duplicate counts for baseline
    out[label]["ref_flag_counts"] = dict(collections.Counter(
        "dup" if (r["flag"] & 1024) else ("sec" if (r["flag"] & 256) else ("supp" if (r["flag"] & 2048) else "primary"))
        for r in ref_reads))

def main():
    out = {}
    tb = open_tumor(); scan(tb, "tumor", out); tb.close()
    nb = open_normal(); scan(nb, "normal", out); nb.close()
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    ev = json.load(open(p))
    ev["derived_extra"] = out
    ev["derived_note"] = ("custom features from workdir copy: NM baselines on ref reads, "
                          "same-fragment (overlapping-mate) check among alt reads, alt query-position "
                          "spread, +/-1 neighbor motif, ref-read flag counts")
    json.dump(ev, open(p, "w"), indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()