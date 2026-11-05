import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 150918417, "A", "T"
POS0 = POS1 - 1

def gather(bam, label):
    out = {"alts": [], "ref_nm": [], "ref_bq_at": [], "other": [], "context_alt": [], "ref_bq_profile": []}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = aln.query_length or len(aln.query_sequence)
            rec = dict(base=base, bq=bq, nm=nm, qpos=qpos, qlen=qlen,
                       strand="-" if aln.is_reverse else "+",
                       mapq=int(aln.mapping_quality),
                       start=int(aln.reference_start),
                       name=aln.query_name,
                       mate_ref=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                       dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary)
            if base == ALT:
                # full mismatch list along the read
                mism = []
                # build ref-aligned walk using aligned pairs
                try:
                    for p, q, rb in aln.get_aligned_pairs(matches_only=False):
                        pass
                except Exception:
                    pass
                out["alts"].append(rec)
                out["context_alt"].append(aln.query_sequence[max(0,qpos-5):qpos+6])
            elif base == REF:
                out["ref_nm"].append(nm)
                out["ref_bq_at"].append(bq)
                out["ref_bq_profile"].append((min(qpos, qlen-1-qpos), bq))
            else:
                out["other"].append(rec)
    return out

bt = bam_access.open_tumor(); t = gather(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); n = gather(bn, "normal"); bn.close()

print("== TUMOR ALT reads ==")
for r in t["alts"]:
    print(r)
print("context around alt base per read:", t["context_alt"])
ref_nm = [x for x in t["ref_nm"] if x is not None]
print("ref NM n=%d median=%s mean=%.2f p90=%s max=%s" % (len(ref_nm), st.median(ref_nm), st.mean(ref_nm), sorted(ref_nm)[int(0.9*len(ref_nm))-1], max(ref_nm)))
print("ref BQ at site median=%s frac<30=%.3f frac<20=%.3f" % (st.median(t["ref_bq_at"]), sum(1 for b in t["ref_bq_at"] if b<30)/len(t["ref_bq_at"]), sum(1 for b in t["ref_bq_at"] if b<20)/len(t["ref_bq_at"])))
# BQ vs end-dist profile for ref reads: BQ of ref bases that are also within 30bp of end
prof = [bq for d,bq in t["ref_bq_profile"] if d <= 30]
print("ref bases within 30bp of end: n=%d medianBQ=%s frac<20=%.3f" % (len(prof), st.median(prof), sum(1 for b in prof if b<20)/len(prof)))
print("== other-base reads tumor ==")
for r in t["other"]:
    print(r)
print("== NORMAL: any alt? ==", len(n["alts"]))
ref_nm_n = [x for x in n["ref_nm"] if x is not None]
print("normal ref NM median=%s" % st.median(ref_nm_n))