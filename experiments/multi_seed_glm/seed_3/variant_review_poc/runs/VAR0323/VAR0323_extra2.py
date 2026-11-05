import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr11", 64774080  # 0-based
FLANK = 40

def load(bam):
    col = {}
    reads = {}
    for row in bam.pileup(CHROM, POS0-FLANK, POS0+FLANK+1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = row.reference_pos
        for pr in row.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            key = (aln.query_name, int(aln.reference_start), bool(aln.is_reverse))
            r = reads.setdefault(key, dict(is_rev=bool(aln.is_reverse), b={}))
            b = aln.query_sequence[pr.query_position].upper()
            r["b"][p] = b
            d = col.setdefault(p, {})
            d[b] = d.get(b, 0)+1
    return col, reads

out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    col, reads = load(bam); bam.close()
    # per-column counts for pos0-5..pos0+5
    window = {p-POS0: {b: c for b, c in sorted(d.items())} for p, d in sorted(col.items())
              if abs(p-POS0) <= 5}
    # consensus
    cons = {p: max(d.items(), key=lambda kv: kv[1])[0] for p, d in col.items()
            if sum(d.values()) >= 15 and max(d.values())/sum(d.values()) >= 0.80}
    # reads carrying C at 64774079 (pos0-1)
    p79 = POS0-1
    c79 = [r for r in reads.values() if r["b"].get(p79) == "C"]
    site_T = [r for r in reads.values() if r["b"].get(POS0) == "T"]
    both = [r for r in reads.values() if r["b"].get(p79) == "C" and r["b"].get(POS0) == "T"]
    # query-offset of the two relevant bases in each alt read (distance from read ends)
    det = []
    for r in site_T:
        det.append({str(p-POS0): r["b"][p] for p in sorted(r["b"]) if abs(p-POS0) <= 4})
    out[name] = dict(window=window,
                     consensus_dict={p-POS0: b for p, b in sorted(cons.items()) if abs(p-POS0) <= 5},
                     n_reads_C_at_79=len(c79), n_reads_T_at_site=len(site_T),
                     n_reads_both=len(both),
                     alt_read_haplotype_detail=det)
    bam.close()
print(json.dumps(out, indent=1))
