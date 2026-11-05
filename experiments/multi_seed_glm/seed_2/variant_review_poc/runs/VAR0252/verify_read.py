import json, sys
d = json.load(open('locus_census.json'))
rows = d['rows']['tumor']
# find a ref read with high n_other_mism
big = [r for r in rows if r['base']=='C' and r['n_other_mism']>=30][:2]
print('candidates:', [(r['ref_start_1based'], r['qlen'], r['nm_tag'], r['n_other_mism'], r['strand']) for r in big])
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
start = big[0]['ref_start_1based'] - 1
bam = bam_access.open_tumor()
for aln in bam.fetch('chr5', start, start + 1):
    if aln.reference_start == start:
        try: md = aln.get_tag('MD')
        except KeyError: md = None
        print('cigar', aln.cigarstring, 'NM', aln.get_tag('NM') if aln.has_tag('NM') else None, 'MD', md)
        pairs = aln.get_aligned_pairs(matches_only=True)
        print('n pairs', len(pairs))
        mm = [(r+1, aln.query_sequence[q].upper(), aln.query_qualities[q]) for q, r in pairs if r is not None and aln.query_sequence[q].upper() != 'C' and aln.query_sequence[q].upper() != 'T']
        print('mismatches found:', mm[:15], '... total', len(mm))
        break
bam.close()
