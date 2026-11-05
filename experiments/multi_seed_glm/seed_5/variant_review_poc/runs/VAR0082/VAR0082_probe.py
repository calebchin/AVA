import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

chrom, pos, ref, alt = "chr9", 32260558, "A", "C"
pos0 = pos - 1

def probe(handle, name):
    print("="*70)
    print(name)
    alt_reads, ref_reads = [], []
    for r in handle.fetch(chrom, pos0, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        seq = r.query_sequence
        qua = r.query_qualities
        if seq is None: continue
        # find offset of the site among aligned query bases
        a = r.get_aligned_pairs(matches_only=True)
        off = None
        for qpos, rpos in a:
            if rpos == pos0:
                off = qpos; break
        if off is None: continue
        base = seq[off]
        bq = qua[off] if qua is not None else None
        is_alt = base == alt
        # distance to read ends in QUERY space
        qlen = len(seq)
        d5 = off             # distance from 5' (query) start
        d3 = qlen - 1 - off  # distance from 3' end
        rec = dict(read=r.query_name, flag=r.flag, strand='+' if not r.is_reverse else '-',
                   is_r1=(r.is_read1), is_r2=(r.is_read2), qlen=qlen, base=base,
                   bq=bq, mapq=r.mapping_quality, d5=d5, d3=d3,
                   nm=r.get_tag('NM') if r.has_tag('NM') else None,
                   sc=r.query_alignment_end - r.query_alignment_start if False else (len(seq)-len(r.get_forward_sequence()) if r.get_forward_sequence() and len(r.get_forward_sequence())<len(seq) else 0),
                   start=r.reference_start, mate_start=(r.next_reference_start if r.next_reference_start>=0 else None))
        # context: 5 bases either side of site in query
        rec['ctx'] = seq[max(0,off-5):off].lower() + '[' + base + ']' + seq[off+1:off+6].lower()
        (alt_reads if is_alt else ref_reads).append(rec)
    for rec in alt_reads:
        print("ALT ", rec)
    import statistics
    if ref_reads:
        print("ref n=%d  strand +:%d -:%d" % (len(ref_reads), sum(1 for x in ref_reads if x['strand']=='+'), sum(1 for x in ref_reads if x['strand']=='-')))
        print("ref d5 min/med/max: %d/%d/%d  d3: %d/%d/%d" % (
            min(x['d5'] for x in ref_reads), statistics.median(x['d5'] for x in ref_reads), max(x['d5'] for x in ref_reads),
            min(x['d3'] for x in ref_reads), statistics.median(x['d3'] for x in ref_reads), max(x['d3'] for x in ref_reads)))
        print("ref qlen dist:", collections.Counter(x['qlen'] for x in ref_reads))
    if alt_reads:
        # mismatches per alt read via aligned pairs vs ref (approximate with NM already)
        print("alt distinct starts:", len(set(x['start'] for x in alt_reads)), sorted(x['start'] for x in alt_reads))
    return alt_reads, ref_reads

t_alt, t_ref = probe(open_tumor(), "TUMOR")
n_alt, n_ref = probe(open_normal(), "NORMAL")
