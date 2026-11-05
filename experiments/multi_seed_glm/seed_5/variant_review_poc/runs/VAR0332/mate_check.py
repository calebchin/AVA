import sys, json
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor

P0 = 72568376 - 1
af = open_tumor()
alt_names = [
 'K00139:315:HKKFGBBXX:1:2214:15372:6397',
 'K00139:315:HKKFGBBXX:7:1119:9769:9140',
 'K00139:315:HKKFGBBXX:1:1117:27055:37919',
 'K00139:315:HKKFGBBXX:3:2104:19463:47975',
 'K00139:315:HKKFGBBXX:5:2219:3060:4024']
# find mate reads by scanning fragment region around locus + mates
res = []
seen = {}
for r in af.fetch('chr17', 72568200, 72568850):
    if r.query_name in alt_names:
        prev = seen.get(r.query_name)
        seen.setdefault(r.query_name, []).append(r)
for nm, reads in seen.items():
    for r in reads:
        qpos = {rp: qi for qi, rp in enumerate(r.get_reference_positions()) if rp is not None}
        qi = qpos.get(P0)
        info = {'name': nm, 'start': r.reference_start+1, 'strand': '-' if r.is_reverse else '+',
                'mapq': r.mapping_quality, 'cigar': r.cigarstring, 'covers_site': qi is not None}
        if qi is not None:
            info['base_at_site'] = r.query_sequence[qi].upper()
            info['bq_at_site'] = int(r.query_qualities[qi])
        res.append(info)
# also try af.mate() for each alt read
out = []
for r in af.fetch('chr17', P0, P0+1):
    if r.query_name in alt_names and r.is_read1:
        try:
            m = af.mate(r)
            qpos = {rp: qi for qi, rp in enumerate(m.get_reference_positions()) if rp is not None}
            qi = qpos.get(P0)
            d = {'name': r.query_name, 'mate_start': m.reference_start+1,
                 'mate_strand': '-' if m.is_reverse else '+', 'mate_mapq': m.mapping_quality,
                 'covers_site': qi is not None}
            if qi is not None:
                d['mate_base_at_site'] = m.query_sequence[qi].upper()
                d['mate_bq_at_site'] = int(m.query_qualities[qi])
            out.append(d)
        except Exception as e:
            out.append({'name': r.query_name, 'mate_error': str(e)})
af.close()
print(json.dumps({'frag_reads': res, 'mates': out}, indent=1))
