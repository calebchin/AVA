"""Custom read-level probe for VAR0118 chr7:77064413 G>A (blind, read-level only).

Derives features the stock extractor does not:
  - local reference context (consensus from ref reads, +-6bp)
  - per-alt-read full mismatch profile from MD tags (positions, read-space substitution)
  - mismatch clustering distance profile on alt reads vs ref reads
  - neighboring low-frequency mismatches within +-60bp (context artifact check)
  - mate/insert info and overlap of alt-read pairs
No verdict here: evidence only.
"""
import json, os, sys, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 77064413 - 1
REF, ALT = "G", "A"
WIN = 60

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

def read_seq_in_refspace(aln):
    return aln.query_sequence

def mismatch_profile(bam, sample):
    out = {"alt_reads": [], "ref_reads": [], "window_subs": collections.Counter(),
           "window_subs_by_strand_count": collections.defaultdict(collections.Counter),
           "context_consensus": {}, "context_depth": None, "context_alt_like": {}}
    # --- local context from a window pileup: per-position base counts
    pos_counts = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        counts = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is not None and aln.query_sequence is not None:
                counts[aln.query_sequence[qp].upper()] += 1
        pos_counts[col.reference_pos] = counts
    # context consensus around center (+-6 bp), report any non-consensus base >1 read
    for p in range(POS0 - 6, POS0 + 7):
        c = pos_counts.get(p)
        if not c:
            continue
        consensus = c.most_common(1)[0][0]
        out.setdefault("context_consensus", {})
        out["context_consensus"][p - POS0] = consensus
        minor = {b: n for b, n in c.items() if b != consensus and n >= 1}
        out["context_alt_like"][p - POS0] = {"consensus": consensus, "depth": sum(c.values()),
                                             "minority": minor}
    # --- per-read fetch around center
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        refpos = aln.get_reference_positions(full_length=True)
        if refpos is None:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        qual = aln.query_qualities
        # find base at center
        ci = refpos.index(POS0) if POS0 in refpos else None
        if ci is None:
            continue
        base = seq[ci].upper()
        rev = aln.is_reverse
        is_alt = (base == ALT)
        # MD-tag-driven single-nucleotide mismatch list (excludes indels)
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mism = []
        indels = []
        if md is not None:
            mp = pysam.get_md_tag_mismatches(aln) if hasattr(pysam, "get_md_tag_mismatches") else None
        # do it manually -- robust across pysam versions
        if md is not None:
            import re
            i = 0  # query index counter walked via cigar
            # walk cigar ops in query space using aligned pairs
            pairs = aln.get_aligned_pairs()
            # build ref -> query index map
            r2q = {r: q for q, r in pairs if r is not None and q is not None}
            cur = 0
            for tok in re.findall(r"\d+|[A-Z]", md):
                if tok.isdigit():
                    cur += int(tok)
                else:
                    for ch in tok:
                        r = POS0 - int(aln.reference_start) + cur  # ref offset from read start
                        cur += 1
            # simpler: use aligned pairs against MD positions
        # Use aligned_pairs + MD string properly:
        mism = []
        if md is not None:
            import re
            pairs = aln.get_aligned_pairs()
            r2q = {}
            for q, r in pairs:
                if r is not None and q is not None:
                    r2q[r] = q
            ref0 = aln.reference_start
            i = 0
            for m in re.finditer(r"(\d+)|([ACGTN])", md):
                if m.group(1):
                    i += int(m.group(1))
                    continue
                rabs = ref0 + i
                i += 1
                q = r2q.get(rabs)
                if q is not None:
                    read_base = seq[q].upper()
                    # ref base as written in MD
                    refb = m.group(2)
                    # read-space substitution: what the molecule's base is vs ref,
                    # reported in READ orientation (5'->3' of the read)
                    mism.append(dict(refpos=rabs + 1, r_offset=rabs - POS0,
                                     read_base=read_base,
                                     bq=(int(qual[q]) if qual is not None else None)))
        indels = [(op, l) for op, l in (aln.cigartuples or []) if op in (1, 2)]
        entry = dict(base_at_site=base, rev=rev, mapq=int(aln.mapping_quality),
                     nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                     n_mismatch=len(mism), indels=indels,
                     mism=[dict(r_offset=m["r_offset"], read_base=m["read_base"], bq=m["bq"])
                           for m in mism if m["r_offset"] != 0][:20],
                     insert=aln.template_length,
                     read_len=int(len(seq)))
        if is_alt:
            out["alt_reads"].append(entry)
        elif base == REF:
            out["ref_reads"].append(entry)
    # read-space substitution classes among mismatches on alt reads
    subs = collections.Counter()
    for e in out["alt_reads"]:
        for m in e["mism"]:
            key = (m["read_base"] if e["rev"] else COMP.get(m["read_base"], "?"))
             # ref in read space for a rev read is complement of genome ref
            ref_read_space = COMP[REF] if e["rev"] else REF
            subs[f"{ref_read_space}>{m['read_base']}"] += 1
    out["alt_read_readspace_subtypes"] = dict(subs)
    # neighboring sites with >=3 reads of same minority base (context artifacts)
    # recompute quickly: uses pos_counts from context loop above
    neigh = []
    for p, c in pos_counts.items():
        if p == POS0 or not c:
            continue
        cons, n = c.most_common(1)[0]
        for b, cnt in c.items():
            if b != cons and cnt >= 3:
                neigh.append(dict(pos=p - POS0, majority=cons, minority=b, minority_count=cnt,
                                  depth=sum(c.values())))
    out["neighbor_minority_sites_gt3reads"] = neigh[:40]
    del out["window_subs"]; del out["window_subs_by_strand_count"]
    del out["context_depth"]
    return out


report = {"variant": "VAR0118 chr7:77064413 G>A", "pos0": POS0}
bt = bam_access.open_tumor()
report["tumor"] = mismatch_profile(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
report["normal"] = mismatch_profile(bn, "normal")
bn.close()
report["tumor"]["n_alt_reads_profiled"] = len(report["tumor"]["alt_reads"])
report["tumor"]["n_ref_reads_profiled"] = len(report["tumor"]["ref_reads"])
# summarize ref-read mismatch stats
import statistics as st
for s in ("tumor", "normal"):
    d = report[s]
    ref_mms = [e["n_mismatch"] for e in d["ref_reads"]]
    d["ref_nm_summary"] = dict(n=len(ref_mms),
                               mean=round(st.mean(ref_mms), 2) if ref_mms else None,
                               median=st.median(ref_mms) if ref_mms else None,
                               max=max(ref_mms) if ref_mms else None)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0118/extra_features.json", "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print(json.dumps({k: v for k, v in report.items()}, indent=2, default=str)[:100])
print("WROTE extra_features.json")
print("tumor alt-read mismatch offsets (center-relative):")
for e in report["tumor"]["alt_reads"]:
    print("  base=", e["base_at_site"], "rev=", e["rev"], "nm=", e["nm"], "n_mm=", e["n_mismatch"],
          "offs/", e["mism"])
print("tumor ref-read readspace-sub of nearest mismatches (first 60):")
cnt = collections.Counter()
for e in report["tumor"]["ref_reads"]:
    for m in e["mism"]:
        rs = COMP[REF] if e["rev"] else REF
        cnt[f"{rs}>{m['read_base']}"] += 1
print(dict(cnt.most_common()))
print("neighbor minority sites (tumor):", report["tumor"]["neighbor_minority_sites_gt3reads"])
print("context (center-relative -> consensus):", report["tumor"]["context_consensus"])
print("context alt-like counts:", report["tumor"]["context_alt_like"])
print("normal alt reads:", report["normal"]["alt_reads"])
print("normal neighbor sites:", report["normal"]["neighbor_minority_sites_gt3reads"])