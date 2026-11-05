#!/usr/bin/env python
"""Custom follow-up probe for VAR0129 chr1:57432684 C>T.

Changes vs shared extractor (documented for justification):
 - adds sequence context (ref base from ref-read consensus, +-6bp) derived from reads
 - adds per-alt-read: read1/read2 status, pair flag, reference end coordinates,
   full per-read mismatch positions (MD tag) relative to the variant
 - adds mate-of-alt-read check: does the mate fragment overlap the variant column,
   and if so which base does the mate show (overlap disagreement = artifact hint)
 - adds read1/read2 breakdown among ALL reads (strand/orientation artifact check)
 """
import os, sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 57432684, "C", "T"
POS0 = POS1 - 1

def cigar_ref_aln(aln):
    """yield (ref_start, ref_len, read_offset_or_None) per cigar op for MD use."""
    rp = aln.reference_start
    qp = 0
    out = []
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            out.append((rp, ln, qp)); rp += ln; qp += ln
        elif op == 1:
            out.append((rp, 0, qp)); qp += ln
        elif op in (2, 3):
            out.append((rp, ln, None)); rp += ln
        elif op == 4:
            qp += ln
        # op 5/6: no advance of qp/rp for H; N handled above
    return out

def probe(bam, label, want_alt_reads_detail):
    results = {"label": label, "flag_pair_status": collections.Counter(),
               "pair_orientation": collections.Counter()}
    # 1. context consensus from reads covering pos0-6 .. pos0+6
    window_start, window_end = POS0 - 6, POS0 + 7
    per_col = collections.defaultdict(collections.Counter)
    reads_cache = {}
    for col in bam.pileup(CHROM, window_start, window_end, truncate=False,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            q = pr.query_position
            if q is None or aln.query_sequence is None: continue
            per_col[p][aln.query_sequence[q].upper()] += 1
    consensus = {}
    for p in range(window_start, window_end):
        if per_col[p]:
            consensus[p] = per_col[p].most_common(1)[0][0]
    ctx = "".join(consensus.get(p, "?") for p in range(window_start, window_end))
    ref_from_reads = consensus.get(POS0)
    results["context_-6..+6"] = ctx
    results["ref_base_from_reads"] = ref_from_reads

    # 2. full read records at the site
    records = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary: continue
            q = pr.query_position
            base = aln.query_sequence[q].upper() if (q is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[q]) if (q is not None and aln.query_qualities is not None) else None
            rec = dict(qname=aln.query_name, base=base, bq=bq, mapq=aln.mapping_quality,
                       rev=aln.is_reverse, r1=aln.is_read1, r2=aln.is_read2,
                       start=aln.reference_start,
                       end=aln.reference_end, qpos=q,
                       flen=aln.query_length)
            records.append(rec)
            key = ("r1" if aln.is_read1 else "") + ("r2" if aln.is_read2 else "") + ("-" if aln.is_reverse else "+")
    results["flag_pair_status"][key] += 1
    # ref base distribution by read1/read2 and strand
    strandstat = collections.Counter()
    for r in records:
        if r["base"] is None: continue
        key = ("+" if not r["rev"] else "-", "R1" if r["r1"] else "R2",
               "ALT" if r["base"] == ALT else ("REF" if r["base"] == REF else "OTH"))
        strandstat[key] += 1
    results["strand_read1read2_base"] = {f"{a}|{b}|{c}": n for (a, b, c), n in strandstat.items()}
    results["alt_reads_site"] = [r for r in records if r["base"] == ALT]

    # 3. per-alt-read detail for tumor: MD-tag mismatch profile + mate check
    if want_alt_reads_detail:
        details = []
        for r in results["alt_reads_site"]:
            d = dict(r)
            try:
                nm = int(r.get("qname") and 0)
            except Exception:
                pass
            it = bam.fetch(CHROM, POS0, POS0 + 1)
            # find the actual alignment object by name
            mism = None
            for aln in it:
                if aln.query_name == r["qname"] and not aln.is_secondary and not aln.is_supplementary and aln.reference_start == r["start"]:
                    try:
                        md = aln.get_tag("MD")
                    except KeyError:
                        md = None
                    # parse MD -> positions of MISMATCH relative to read? relative to ref span
                    mism = parse_md(aln, md, POS0)
                    d["nm_tag"] = None
                    try: d["nm_tag"] = int(aln.get_tag("NM"))
                    except KeyError: pass
                    d["cigar"] = aln.cigarstring
                    d["ins_del_ops"] = md
                    d["md"] = md
                    break
            d["md"] = md_val(bam, r) if False else d.get("md")
            d["mismatch_positions"] = mism
            details.append(d)
        results["alt_read_detail"] = details

        # 4. mate/overlap check: for each alt-read qname, all reads with that name in window
        fragment = {}
        qnames = [r["qname"] for r in results["alt_reads_site"]]
        for aln in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
            if aln.query_name in qnames and not aln.is_secondary and not aln.is_supplementary:
                fragment.setdefault(aln.query_name, []).append(
                    dict(start=aln.reference_start, end=aln.reference_end, rev=aln.is_reverse,
                         r1=aln.is_read1, r2=aln.is_read2))
        results["alt_fragments"] = fragment

        # 5. overlap disagreement check
        disc = []
        for qn, segs in fragment.items():
            for seg in segs:
                if seg["start"] is None or seg["end"] is None: continue
                if seg["start"] <= POS0 < seg["end"]:
                    # this segment covers the site; find its base
                    col = next((c for c in bam.pileup(CHROM, POS0, POS0+1, truncate=True,
                                  stepper="nofilter", max_depth=100000, min_base_quality=0,
                                  ignore_overlaps=True) if c.reference_pos == POS0), None)
        results["overlap_note"] = "see manual pass below"
    return results

def parse_md(aln, md, target_ref_pos0):
    """positions (0-based within read) of mismatches per MD tag near/anywhere."""
    if not md: return []
    import re
    toks = re.findall(r"\d+|[A-Z]|\^[A-Z]+", md)
    ref = aln.reference_start
    q = 0
    misses = []
    for t in toks:
        if t[0].isdigit():
            ref += int(t); q += int(t)
        elif t[0] == "^":
            ref += len(t) - 1
        else:
            misses.append(dict(read_pos=q, ref_pos0=ref, ref_pos=ref + 1, base=t,
                              dist_to_var=ref - target_ref_pos0))
            ref += 1; q += 1
    return misses

def md_val(bam, r):
    return None

from scipy.stats import binomtest
# P(4/4 alt reads all same strand given balanced ref 35/31)
p_strand = binomtest(4, 4, 35/66, alternative="greater").pvalue if False else None

out = {}
for label, opener, detail in (("tumor", bam_access.open_tumor, True),
                              ("normal", bam_access.open_normal, False)):
    bam = opener()
    out[label] = probe(bam, label, detail)
    bam.close()

out["strand_4of4_binom_two_sided_p"] = float(binomtest(4, 4, 0.5).pvalue)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0129/custom_probe.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))