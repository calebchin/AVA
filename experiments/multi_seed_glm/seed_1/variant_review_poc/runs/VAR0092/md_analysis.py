#!/usr/bin/env python
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam

CHROM, POS0 = "chr11", 108864493 - 1
REF, ALT = "G", "T"


def decode_md(aln):
    """Yield (ref_offset_global, ref_base, read_base, bq) for every mismatch in the read,
    using the MD tag. Returns (mismatches, covered_positions)."""
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    out = []
    if md is None or aln.query_sequence is None:
        return out
    refl = aln.reference_start
    qoff = 0
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            n = int(md[i:j]); i = j
            refl += n; qoff += n
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            refl += (j - i - 1); i = j
        else:
            bq = int(aln.query_qualities[qoff]) if aln.query_qualities else None
            out.append(dict(ref_pos=refl, ref_base=c.upper(),
                            read_base=aln.query_sequence[qoff].upper(),
                            bq=bq, qoff=qoff,
                            end_dist=min(qoff, (aln.query_length or len(aln.query_sequence)) - 1 - qoff)))
            refl += 1; qoff += 1; i += 1
    return out


def base_at(aln, pos0):
    off = None
    refl, qoff = aln.reference_start, 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            if refl <= pos0 < refl + l: off = qoff + (pos0 - refl); break
            refl += l; qoff += l
        elif op == 1: qoff += l
        elif op in (2, 3):
            refl += l
            if refl > pos0: break
        elif op == 4: qoff += l
    if off is None: return None
    return aln.query_sequence[off].upper()


def scan(bam, label):
    # reads covering the site (any primary read in the fragment window)
    reads = [r for r in bam.fetch(contig=CHROM, start=POS0, stop=POS0 + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate)
             and r.query_sequence]
    report = dict(sample=label, n_reads_covering_site=len(reads))

    # read-length distribution
    qlens = sorted(len(r.query_sequence) for r in reads)
    report["qlen_min"] = qlens[0]; report["qlen_median"] = qlens[len(qlens)//2]
    report["qlen_max"] = qlens[-1]
    report["qlen_lt100_count"] = sum(1 for q in qlens if q < 100)
    report["qlen_lt90_count"] = sum(1 for q in qlens if q < 90)

    # split by base at site
    site = {"G": [], "T": [], "other": []}
    for r in reads:
        b = base_at(r, POS0)
        (site["G"] if b == "G" else site["T"] if b == "T" else site["other"]).append(r)
    report["site_base_counts"] = {k: len(v) for k, v in site.items()}

    # G>T (and all G>X) mismatch burden in MD across ALL reads at the site,
    # with BQ, split by whether the mismatch is G->T
    def md_stats(rs):
        tot = gt = gt_lowbq = 0
        gx_other = 0
        nm_vals = []
        for r in rs:
            try: nm_vals.append(int(r.get_tag("NM")))
            except KeyError: pass
            for m in decode_md(r):
                if m["ref_base"] == "G":
                    tot += 1
                    if m["read_base"] == "T":
                        gt += 1
                        if m["bq"] is not None and m["bq"] < 20:
                            gt_lowbq += 1
                    else:
                        gx_other += 1
        return dict(G_mismatches=tot, G_to_T=gt, G_to_T_lowBQ=gt_lowbq, G_to_nonT=gx_other,
                    n_reads=len(rs), NM_median=sorted(nm_vals)[len(nm_vals)//2] if nm_vals else None,
                    NM_ge3_reads=sum(1 for v in nm_vals if v >= 3))
    report["ref_base_reads_md"] = md_stats(site["G"])
    report["alt_base_reads_md"] = md_stats(site["T"])
    report["other_reads_md"] = md_stats(site["other"])

    # per-alt read: all mismatches listed
    report["alt_read_mismatches"] = [
        dict(qname=r.query_name, site_base=base_at(r, POS0), md=(r.get_tag("MD") if r.has_tag("MD") else None),
             cigar=r.cigarstring,
             mismatches=decode_md(r))
        for r in site["T"]]

    # read-1/read-2 pairing pattern of the alt reads: which mate in the fragment shows the alt
    by_name = {}
    for r in site["T"]:
        by_name[r.query_name] = r
    report["alt_read_read1_r2"] = [dict(qname=q, is_read1=r.is_read1, is_rev=r.is_reverse) for q, r in by_name.items()]
    return report


def main():
    import bam_access
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    out = dict(tumor=scan(bt, "tumor"), normal=scan(bn, "normal"))
    bt.close(); bn.close()
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0092/md_analysis.json"
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    for s in ("tumor", "normal"):
        r = out[s]
        print(f"== {s}: reads={r['n_reads_covering_site']} qlen(med)={r['qlen_median']} min={r['qlen_min']} max={r['qlen_max']} <90bp={r['qlen_lt90_count']}")
        for k in ("ref_base_reads_md", "alt_base_reads_md", "other_reads_md"):
            print(f"   {k}: {json.dumps(r[k])}")
    print("written", out_path)


if __name__ == "__main__":
    main()
