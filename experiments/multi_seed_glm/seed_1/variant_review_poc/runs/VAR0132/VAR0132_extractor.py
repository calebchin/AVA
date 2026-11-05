import sys, json, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr15", 57397684, "C", "T"
out = {}

def survey(handle, label):
    win = 60
    reads = [r for r in handle.fetch(chrom, pos-1-win, pos-1+win) if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    at_site, alt_b, ref_b, other = 0,0,0,0
    ref_enddist, ref_nm, ref_mapq, ref_bq = [], [], [], []
    noise = collections.Counter()   # substitutions observed in window across reads (excluding the site and its ref base)
    for r in reads:
        # base at site
        seq = r.query_sequence
        if r.reference_start <= pos-1 < r.reference_end:
            qpos = pos-1 - r.reference_start + r.query_alignment_start
            # account for indels: walk pairs
            qidx = None
            rp = r.reference_start
            for qpos_, qp in enumerate(r.get_aligned_pairs(matches_only=False)):
                if qp[1] is not None and qp[0] is not None:
                    if qp[1] == pos-1:
                        qidx = qp[0]; break
            if qidx is None: continue
            b = seq[qidx]
            at_site += 1
            if b == alt: alt_b += 1
            elif b == ref: ref_b += 1
            else: other += 1
            if b == ref:
                ref_enddist.append(min(pos-1 - r.reference_start, r.reference_end-1 - (pos-1)))
                if r.mapping_quality is not None: ref_mapq.append(r.mapping_quality)
                try: ref_bq.append(r.query_qualities[qidx])
                except Exception: pass
                nm = r.get_tag("NM") if r.has_tag("NM") else None
                if nm is not None: ref_nm.append(nm)
        # per-read mismatches elsewhere in +-30 window
        try:
            for qpos_, qp in enumerate(r.get_aligned_pairs(matches_only=True)):
                if qp[1] is None or pos-1-win > qp[1] or qp[1] > pos-1+win: continue
                if qp[1] == pos-1: continue
                b = seq[qp[0]]
                if b != "=":
                    pass
            # use comparison to reference via md? simpler: count NM total as proxy handled above
        except Exception:
            pass
    d = {"label": label, "reads_in_window": len(reads), "reads_spanning_site": at_site,
         "alt": alt_b, "ref": ref_b, "other": other,
         "ref_enddist_median": statistics.median(ref_enddist) if ref_enddist else None,
         "ref_enddist_mean": round(statistics.mean(ref_enddist),1) if ref_enddist else None,
         "ref_le30_enddist_frac": round(sum(1 for x in ref_enddist if x<=30)/len(ref_enddist),3) if ref_enddist else None,
         "ref_nm_median": statistics.median(ref_nm) if ref_nm else None,
         "ref_nm_mean": round(statistics.mean(ref_nm),2) if ref_nm else None,
         "ref_mapq_median": statistics.median(ref_mapq) if ref_mapq else None,
         "ref_bq_median": statistics.median(ref_bq) if ref_bq else None}
    return d

t = open_tumor(); n = open_normal()
out["tumor"] = survey(t, "tumor")
out["normal"] = survey(n, "normal")

# check alt read pairs: mate overlap / same-fragment support among the 10 alt reads
alts = []
for r in t.fetch(chrom, pos-1, pos):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    rp = r.reference_start
    for qpos_, qp in enumerate(r.get_aligned_pairs()):
        if qp[1] == pos-1 and qp[0] is not None:
            b = r.query_sequence[qp[0]]
            if b == alt:
                try: bq = r.query_qualities[qp[0]]
                except Exception: bq = None
                alts.append({"qname": r.query_name, "start": rp, "end": r.reference_end, "strand": "-" if r.is_reverse else "+", "bq": bq, "mapq": r.mapping_quality, "mate_start": r.next_reference_start, "proper": r.is_proper_pair, "nm": r.get_tag("NM") if r.has_tag("NM") else None})
starts = sorted(set(a["start"] for a in alts))
out["alt_reads"] = alts
out["alt_distinct_starts"] = len(starts)
out["alt_fwd"] = sum(1 for a in alts if a["strand"]=="+")
out["alt_rev"] = sum(1 for a in alts if a["strand"]=="-")
# mates: are mate read of each alt read also covering the site with alt? (independent molecule check)
mate_agree, mate_span, mate_disagree = 0,0,0
for a in alts:
    for r in t.fetch(chrom, pos-1, pos):
        if r.query_name == a["qname"] and (r.is_reverse == (a["strand"]=="-")): continue
        if r.query_name == a["qname"] or r.query_name == a["qname"]+"/mate": 
            pass
    # simpler: fetch all reads with same qname
mates = {}
for r in t.fetch(chrom, pos-1, pos):
    mates.setdefault(r.query_name, []).append(r)
for a in alts:
    for r in mates.get(a["qname"], []):
        if (r.is_reverse == (a["strand"]=="-")): continue  # same read; skip
        spans = r.reference_start <= pos-1 < r.reference_end
        if not spans: continue
        mate_span += 1
        qidx=None
        for qp in r.get_aligned_pairs():
            if qp[1]==pos-1 and qp[0] is not None: qidx=qp[0]
        b = r.query_sequence[qidx] if qidx is not None else None
        if b == alt: mate_agree += 1
        elif b == ref: mate_disagree += 1
out["mate_pairs_spanning_site"] = mate_span
out["mate_alt_agree"] = mate_agree
out["mate_ref_disagree"] = mate_disagree

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0132/evidence_extra.json","w") as f:
    json.dump(out, f, indent=2)
print(json.dumps({k:v for k,v in out.items() if k!="alt_reads"}, indent=2))
