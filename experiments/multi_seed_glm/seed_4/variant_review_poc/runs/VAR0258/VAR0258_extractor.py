import sys, json
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = 'chr2', 205905834, 'C', 'G'
pos0 = pos - 1

# reference sequence
fh_t = open_tumor()
try:
    refseq = fh_t.get_reference_sequence()
except Exception:
    refseq = None

def analyze(fh):
    out = []
    for read in fh.fetch(chrom, pos0, pos0+1):
        if read.is_secondary or read.is_supplementary: continue
        aln = read.get_aligned_pairs(matches_only=True)
        base = None; bq = None
        for q, r in aln:
            if r == pos0:
                base = read.query_sequence[q]
                if read.query_qualities is not None:
                    bq = read.query_qualities[q]
        if base is None: continue
        mism = [(r, read.query_sequence[q]) for q, r in aln
                if refseq and r is not None and r < len(refseq) and read.query_sequence[q].upper() != refseq[r].upper()]
        out.append({'base': base, 'bq': bq, 'mapq': read.mapping_quality,
                    'start': read.reference_start, 'end': read.reference_end,
                    'strand': '-' if read.is_reverse else '+',
                    'qname': read.query_name,
                    'nm': read.get_tag('NM') if read.has_tag('NM') else None,
                    'mism': mism})
    return out

t = analyze(fh_t)
alt_t = [r for r in t if r['base'] == alt]
ref_t = [r for r in t if r['base'] == ref]
print("refseq len:", len(refseq) if refseq else None, "| base at pos0:", refseq[pos0] if refseq and pos0 < len(refseq) else '?')
print("\nALT reads:")
for r in alt_t:
    print(r['qname'], r['strand'], 'bq=%s mq=%s nm=%s start=%d' % (r['bq'], r['mapq'], r['nm'], r['start']), 'mism=', r['mism'])
print("\nREF reads (first 10):")
for r in ref_t[:10]:
    print(r['qname'], r['strand'], 'bq=%s mq=%s nm=%s start=%d' % (r['bq'], r['mapq'], r['nm'], r['start']), 'mism=', r['mism'])
print("\nTotal ref reads:", len(ref_t))
from collections import Counter
print("ref NM distribution:", Counter(r['nm'] for r in ref_t))
print("alt BQ values:", [r['bq'] for r in alt_t])
fh_t.close()
