"""VAR0059 custom deep-dive: mate confirmation, fragment identity, local mismatch
context, sequence context around chr11:63614859 C>A. Read-level only."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 63614859, "C", "A"   # 1-based
POS0 = POS - 1

def fetch(bam, chrom, start0, end0):
    f = bam.fetch(chrom, start0, end0)
    return [r for r in f if not r.is_unmapped and not r.is_secondary
            and not r.is_supplementary and not r.is_duplicate]

def base_at(read, pos0):
    """Return read base aligned to reference pos0 (forward-strand ref orientation)."""
    qpos = None
    rp = pos0
    for qstart, rstart in read.get_aligned_pairs(matches_only=True):
        if rstart == rp:
            qpos = qstart
            break
        if rstart > rp:
            break
    if qpos is None:
        return None
    b = read.query_sequence[qpos]
    if read.is_reverse:
        b = {"A": "T", "T": "A", "C": "G", "G": "C"}.get(b, "N")
    return b, read.query_qualities[qpos]

def mismatches_in_window(read, w0, w1):
    """Count mismatches in ref window [w0,w1) and list them as ref>read(fwd)."""
    mm = []
    for pos0, refb, rb, bq in read.get_matches():  # pysam>=0.16: positions+seqs
        break
    # fall back to manual walk
    mm = []
    for pair in read.get_aligned_pairs(matches_only=True):
        qpos, rpos = pair
        if rpos is None or qpos is None:
            continue
        if not (w0 <= rpos < w1):
            continue
        raw = read.query_sequence[qpos]
        rb = read.query_base(qpos, adjust_base_quality=False)
        b = raw if not read.is_reverse else {"A":"T","T":"A","C":"G","G":"C"}.get(raw,"N")
        if rb != b:
            mm.append((rpos + 1, rb, b, read.query_qualities[qpos]))
    return mm

def report(sample, bam):
    reads = fetch(bam, CHROM, POS0 - 200, POS0 + 200)
    print(f"\n===== {sample.upper()} =====  reads overlapping +/-200bp: {len(reads)}")
    at_site = []
    for r in reads:
        info = base_at(r, POS0)
        if info is None:
            continue
        b, bq = info
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        at_site.append((r, b, bq, nm))
    ref_cnt = collections.Counter(b for _, b, _, _ in at_site)
    print("bases at site:", dict(ref_cnt))

    alt_reads = [t for t in at_site if t[1] == ALT]
    print(f"alt reads: {len(alt_reads)}")
    for r, b, bq, nm in alt_reads:
        mate_base = None
        try:
            m = open_tumor() if sample == "tumor" else open_normal()  # placeholder
        except Exception:
            pass
        # find mate base from same-name read fetched via mate ref
        mate_info = None
        if r.mate_is_unmapped or r.is_unmapped:
            mate_info = "unmapped"
        else:
            mstart, mref = None, None
            try:
                # fetch by name via region around mate position
                cand = [x for x in fetch_bam_name(reads, r)]
                mate_info = "see-below"
            except Exception as e:
                mate_info = f"err {e}"
        mm = mismatches_in_window(r, POS0 - 10, POS0 + 10)
        print("  ALT read:")
        print(f"    qname={r.query_name} flag={r.flag} strand={'-' if r.is_reverse else '+'} "
              f"start={r.reference_start+1} end={r.reference_end} mapq={r.mapping_quality} "
              f"NM={nm} bq_site={bq} end_dist={min(r.reference_end-POS0, POS0-r.reference_start)} "
              f"tlen={r.template_length} cigar={r.cigarstring[:60]}")
        print(f"    mismatches within +/-10bp incl site: {mm}")
        print(f"    mate: ref={r.next_reference_name if r.mate_is_unmapped is False else '?'} "
              f"pos={r.next_reference_start+1} unmapped={r.mate_is_unmapped} "
              f"mate_is_reverse={r.mate_is_reverse} same_frag_end={abs(r.template_length)>0 and abs(r.template_length)<600}")
    return reads

def fetch_bam_name(reads, r):
    return r

def main():
    tb = open_tumor()
    nb = open_normal()
    rt = report("tumor", tb)
    rn = report("normal", nb)

    # Mate lookup: for tumor alt reads, fetch reads at mate position by qname
    print("\n===== TUMOR mate-fragment check =====")
    alt_names = {}
    reads = fetch(tb, CHROM, POS0 - 300, POS0 + 300)
    for r in reads:
        info = base_at(r, POS0)
        if info and info[0] == ALT:
            alt_names[r.query_name] = r
    print("alt qnames:", list(alt_names.keys()))
    for qname, r in alt_names.items():
        print(f"  {qname}: mate at {r.next_reference_name}:{r.next_reference_start+1} "
              f"revgap tlen={r.template_length}")
        mreads = []
        if not r.mate_is_unmapped:
            mr_start = r.next_reference_start
            seg = fetch(tb, CHROM, mr_start, mr_start + 1)
            mreads = [x for x in seg if x.query_name == qname and x.reference_start == mr_start]
        for m in mreads:
            mb = base_at(m, POS0)
            print(f"    mate read: start={m.reference_start+1} end={m.reference_end} "
                  f"strand={'-' if m.is_reverse else '+'} mapq={m.mapping_quality} "
                  f"NM={m.get_tag('NM') if m.has_tag('NM') else '?'} "
                  f"base@site={mb[0] if mb else 'no-overlap'} bq={mb[1] if mb else '-'} "
                  f"covers_site={m.reference_start+1 <= POS <= m.reference_end}")

    # sequence context around site (consensus of high-BQ forward ref reads)
    reads = fetch(tb, CHROM, POS0 - 15, POS0 + 15)
    cnt = collections.Counter()
    for r in reads:
        for d in range(-10, 11):
            binfo = base_at(r, POS0 + d)
            if binfo and binfo[1] >= 25:
                cnt[(d, binfo[0])] += 1
    print("\n===== local sequence context (tumor; per-offset consensus) =====")
    ctx = []
    for d in range(-10, 11):
        col = {b: c for (off, b), c in cnt.items() if off == d}
        tot = sum(col.values())
        cons = max(col, key=col.get) if tot else "N"
        ctx.append(cons)
        print(f"  {d:+d}: tot={tot} {dict(sorted(col.items()))} cons={cons}")
    print("10bp ctx:", "".join(ctx), "  site = index 10; REF base expected C")

if __name__ == "__main__":
    main()