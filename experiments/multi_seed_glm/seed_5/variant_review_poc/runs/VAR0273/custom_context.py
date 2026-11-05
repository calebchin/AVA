"""Custom context analysis for VAR0273 (working copy; not the shared extractor).

Derived features:
 1. NM distribution of REF reads in tumor (compare against alt NM med=2).
 2. Per-alt-read mismatch positions other than the candidate (clustering?)
 3. Fragment identity: distinct query_names among alt reads (mate pairs).
 4. Neighborhood pileup +/-50bp: other low-VAF mismatch positions (error-prone context)
 5. Normal reads at +/-50bp neighborhood: any alt-like mismatches nearby.
"""
import sys, os, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr22", 23237703, "G", "A"
POS0 = POS1 - 1
REF_BASE = "G"

def mismatches(aln):
    refseq = aln.get_reference_sequence()
    qseq = aln.query_sequence
    if not qseq or not refseq:
        return []
    out = []
    for op, qlen, rlen in aln.get_aligned_pairs(matches_only=True, with_seq=True):
        pass
    return out

def mm_positions(aln, pos0):
    """Return list of (ref_pos0, delta) for substitutions vs reference, excluding candidate."""
    try:
        refseg = aln.get_reference_sequence()
        qseq = aln.query_sequence
        if not refseg or not qseq:
            return []
        out = []
        last = None
        for pair in aln.get_aligned_pairs():
            rp, qp = pair
            if rp is None or qp is None:
                continue
            if rp == pos0:
                last = (rp, qp)
                continue
            # cheap substitution check via reference sequence cache is not available;
            # use md tag instead
        return last
    except Exception:
        return None

def via_md(aln, pos0):
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    if md is None:
        return None
    # parse MD: numbers = matches, letters = substitution, ^SEQ = deletion
    subs = []
    i, num = 0, 0
    rp = aln.reference_start
    import re
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            num = int(md[i:j]); rp += num; i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            rp += (j - i - 1); i = j
        elif c.isalpha():
            subs.append((rp, c)); rp += 1; i += 1
        else:
            i += 1
    cand = [s for s in subs if s[0] == pos0]
    others = [s for s in subs if s[0] != pos0]
    return cand, others

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    # ---- ref-read NM distribution in tumor at the candidate site ----
    ref_nms, alt_nms = [], []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            base = aln.query_sequence[qpos].upper()
            if base == REF_BASE and nm is not None:
                ref_nms.append(nm)
            elif base == ALT and nm is not None:
                alt_nms.append(nm)
    def agg(v):
        if not v: return None
        return dict(n=len(v), mean=round(st.mean(v),2), median=st.median(v),
                    p90=sorted(v)[int(0.9*(len(v)-1))], max=max(v))
    print("TUMOR ref-read NM:", agg(ref_nms))
    print("TUMOR alt-read NM:", agg(alt_nms))

    # ---- alt reads: query names (fragment identity), MD other-substitutions ----
    alt_qnames = []
    alt_others = []
    alt_details = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != ALT:
                continue
            if aln.is_secondary or aln.is_supplementary:
                continue
            res = via_md(aln, POS0)
            others = res[1] if res else None
            cand_ok = res[0][0][1] == ALT.lower() if res and res[0] else None
            alt_qnames.append(aln.query_name)
            alt_others.extend(others or [])
            alt_details.append(dict(
                qname=aln.query_name,
                is_rev=aln.is_reverse,
                read1=(aln.is_read1), read2=(aln.is_read2),
                start=aln.reference_start,
                mate_start=aln.next_reference_start,
                tlen=aln.template_length,
                cand_md_base=(res[0][0][1] if res and res[0] else None),
                cand_md_ok=cand_ok,
                others=[(p - POS0, b) for p, b in (others or [])],
            ))
    frag_starts = {(d["qname"], d["tlen"], d["mate_start"]) for d in alt_details}
    print(f"\nALT reads: {len(alt_details)}; distinct qnames={len(set(alt_qnames))}; "
          f"distinct fragments(qname,tlen,mate)={len(frag_starts)}")
    print("alt-read MD check (candidate base matches ALT in MD):",
          collections.Counter(d["cand_md_ok"] for d in alt_details))
    other_mm = collections.Counter()
    for d in alt_details:
        for off, b in d["others"]:
            other_mm[(off, b)] += 1
    print("alt-read OTHER substitution positions (offset,observed)->count:",
          sorted(other_mm.items(), key=lambda kv: -kv[1]))
    per_read_counts = collections.Counter(len(d["others"]) for d in alt_details)
    print("alt-read other-mm count per read:", dict(sorted(per_read_counts.items())))

    # ---- neighborhood pileup +/-50 bp, tumor: positions with alt-like or other mismatches ----
    W = 50
    pos_counts = collections.defaultdict(lambda: collections.Counter())
    for col in bt.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            pos_counts[col.reference_pos][aln.query_sequence[qpos].upper()] += 1
    print(f"\nTUMOR neighborhood +/-{W}bp: non-ref positions with count>=2:")
    for p in sorted(pos_counts):
        c = pos_counts[p]
        tot = sum(c.values())
        nb = c.most_common(1)[0][0]
        # NOTE: we do not have the true reference base offline; report top-base counts
        altshare = tot - c[nb]
        if altshare >= 2:
            print(f"  pos {p+1}: total={tot} top={nb} counts={dict(c)}")

    # ---- normal alt-like signal in neighborhood ----
    npos = collections.defaultdict(lambda: collections.Counter())
    for col in bn.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            npos[col.reference_pos][aln.query_sequence[qpos].upper()] += 1
    print(f"NORMAL neighborhood +/-{W}bp: non-ref positions with count>=2:")
    for p in sorted(npos):
        c = npos[p]
        tot = sum(c.values())
        nb = c.most_common(1)[0][0]
        altshare = tot - c[nb]
        if altshare >= 2:
            print(f"  pos {p+1}: total={tot} top={nb} counts={dict(c)}")

    bt.close(); bn.close()

if __name__ == "__main__":
    main()