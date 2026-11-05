"""VAR0114 extra context features (custom, read-level only).

Adds beyond the base extractor:
  - NM baseline on REF reads in both samples (is alt-NM 3-4 normal for this locus?)
  - per-alt-read mate/template info: are the 3 alt reads the same fragment (both mates)?
  - local sequence context: counts of non-ref bases at flanking positions in a +/-30bp
    window (a low-complexity / error-prone neighborhood check)
  - indel presence in window (CIGAR indels near the site)
No labels, no external files: only bam_access handles.
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr13", 80705452, "C", "T"
p0 = POS - 1
W = 30  # flanking window

def close(b, tag):
    try:
        b.close()
    except Exception:
        pass

def window_profile(bam, name):
    out = {"sample": name}
    # pileup across window, no filters
    site_rows = []
    flank_nonref = 0
    flank_depth = 0
    other_by_pos = {}
    indel_near = 0
    for col in bam.pileup(CHROM, p0 - W, p0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            pos1 = col.reference_pos + 1
            if pos1 == POS:
                if qp is not None and aln.query_sequence is not None:
                    base = aln.query_sequence[qp].upper()
                    try:
                        nm = int(aln.get_tag("NM"))
                    except KeyError:
                        nm = None
                    site_rows.append(dict(
                        base=base,
                        is_rev=aln.is_reverse,
                        mapq=int(aln.mapping_quality),
                        nm=nm,
                        ref_start=int(aln.reference_start),
                        next_ref_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                        next_ref_id=aln.next_reference_id,
                        mate_is_rev=aln.mate_is_reverse,
                        read1=aln.is_read1,
                        read2=aln.is_read2,
                        cig=aln.cigarstring,
                    ))
            else:
                # flank positions: count non-REF-allele mismatches at this column
                if pos1 in range(POS - W, POS + W + 1):
                    flank_depth += 1
                    if qp is not None and aln.query_sequence is not None:
                        b = aln.query_sequence[qp].upper()
                        if b not in (REF, ALT):  # any base that is neither ref base nor alt
                            flank_nonref += 1
                            other_by_pos[str(pos1)] = other_by_pos.get(str(pos1), 0) + 1
        # CIGAR indels that overlap the window
    # fetch reads overlapping window for indels
    for aln in bam.fetch(CHROM, p0 - W, p0 + W + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.cigartuples:
            for op, ln in aln.cigartuples:
                if op in (1, 2) and ln >= 3:
                    # does it overlap the window roughly?
                    indel_near += 1
                    break
    alt_rows = [r for r in site_rows if r["base"] == ALT]
    ref_rows = [r for r in site_rows if r["base"] == REF]
    out["site_reads"] = len(site_rows)
    out["site_alt_reads_detail"] = [
        {k: r[k] for k in ("base", "mapq", "nm", "ref_start", "next_ref_start",
                           "next_ref_id", "mate_is_rev", "read1", "read2", "is_rev", "cig")}
        for r in alt_rows]
    # fragment dedupe by (ref_start, mate pos, read#): real distinct molecules?
    frags = {}
    for r in site_rows:
        k = (r["ref_start"], r["next_ref_start"], r["read1"], r["read2"])
        frags.setdefault(k, []).append(r["base"])
    out["fragments_at_site"] = {str(k): v for k, v in frags.items()}
    alt_frag_keys = [k for k, v in frags.items() if ALT in v]
    out["alt_fragment_count"] = len(alt_frag_keys)
    out["alt_reads_sharing_fragment"] = sorted(
        len(v) for k, v in frags.items() if ALT in v)
    out["ref_nm"] = dict(
        n=len([r["nm"] for r in ref_rows if r["nm"] is not None]),
        mean=round(float(st.mean([r["nm"] for r in ref_rows if r["nm"] is not None])), 3) if any(r["nm"] is not None for r in ref_rows) else None,
        median=st.median([r["nm"] for r in ref_rows if r["nm"] is not None]) if any(r["nm"] is not None for r in ref_rows) else None,
        max=max([r["nm"] for r in ref_rows if r["nm"] is not None]) if any(r["nm"] is not None for r in ref_rows) else None,
    )
    out["flank_window_nonref_count"] = flank_nonref
    out["flank_window_depth_sum"] = flank_depth
    out["flank_nonref_by_pos"] = other_by_pos
    out["reads_with_window_indel_gt3bp"] = indel_near
    return out

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
rep = dict(variant_id="VAR0114", locus=f"{CHROM}:{POS}", ref=REF, alt=ALT,
           extra_features={
               "tumor": window_profile(bt, "tumor"),
               "normal": window_profile(bn, "normal"),
           })
bt.close(); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0114/evidence.json") as f:
    base = json.load(f)
base["var0114_extra"] = rep["extra_features"]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0114/evidence.json", "w") as f:
    json.dump(base, f, indent=2)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("site_alt_reads_detail", "fragments_at_site")} for k, v in rep["extra_features"].items()}, indent=2))
print("ALT read detail (tumor):")
print(json.dumps(rep["extra_features"]["tumor"]["site_alt_reads_detail"], indent=2))
print("Fragments at site (tumor):")
print(json.dumps(rep["extra_features"]["tumor"]["fragments_at_site"], indent=2))