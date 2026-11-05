import sys, json, re
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
import bam_access

POS0 = 159049176            # candidate, 0-based (ref T > alt C)
TARGET = POS0 - 25          # 0-based 159049151, ref A (per MD), majority base G

derived = {}
for tag, opener in (('tumor', bam_access.open_tumor), ('normal', bam_access.open_normal)):
    bam = opener()
    seen = set()
    m25 = {'A': [], 'G': []}
    p0_by_read = {}
    for col in bam.pileup('chr1', TARGET, TARGET + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != TARGET:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_name in seen or a.query_sequence is None:
                continue
            seen.add(a.query_name)
            b = a.query_sequence[q].upper()
            xa = a.get_tag('XA') if a.has_tag('XA') else None
            xa_nm = None
            xa_pos = None
            xa_off = None
            if xa:
                parts = xa.rstrip(';').split(';')[0].split(',')
                xa_pos, xa_nm = parts[1], parts[3]
                try:
                    xa_off = (a.reference_start + 1) - abs(int(xa_pos))  # 1-based delta to paralog
                except ValueError:
                    xa_off = None
            m25.setdefault(b if b in ('A', 'G') else 'other', []).append(
                dict(strand='R' if a.is_reverse else 'F', mapq=a.mapping_quality,
                     nm=a.get_tag('NM') if a.has_tag('NM') else None,
                     mates_local=(a.next_reference_start > POS0 - 2000 and a.next_reference_start < POS0 + 2000) if a.next_reference_id == a.reference_id and a.next_reference_start >= 0 else False,
                     xa_present=bool(xa), xa_nm=xa_nm, xa_pos=xa_pos, xa_offset=xa_off))
    # P0 alleles for those reads
    for col in bam.pileup('chr1', POS0, POS0 + 1, truncate=True, stepper='nofilter',
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            if pr.query_position is not None:
                p0_by_read[pr.alignment.query_name] = pr.alignment.query_sequence[pr.query_position].upper()
    bam.close()

    A = m25.get('A', [])
    G = m25.get('G', [])
    cov_A = [r for r in A if p0_by_read.get(r['qn_p0'])] if False else None
    derived[tag] = dict(
        m25_site=dict(ref_base='A', g_reads=len(G), a_reads=len(A),
                      g_strand_f=sum(1 for r in G if r['strand'] == 'F'),
                      g_strand_r=sum(1 for r in G if r['strand'] == 'R'),
                      a_strand_f=sum(1 for r in A if r['strand'] == 'F'),
                      a_strand_r=sum(1 for r in A if r['strand'] == 'R'),
                      a_reads_mapq_lt20=sum(1 for r in A if r['mapq'] < 20),
                      g_reads_mapq_lt20=sum(1 for r in G if r['mapq'] < 20),
                      a_reads_all_xa=sum(1 for r in A if r['xa_present']),
                      g_reads_all_xa=sum(1 for r in G if r['xa_present']),
                      a_xa_nm_values=sorted({int(r['xa_nm']) for r in A if r['xa_nm'] is not None}),
                      g_xa_nm_values=sorted({int(r['xa_nm']) for r in G if r['xa_nm'] is not None}),
                      a_xa_offsets=sorted({r['xa_offset'] for r in A if r['xa_offset'] is not None}),
                      g_xa_offsets=sorted({r['xa_offset'] for r in G if r['xa_offset'] is not None})),
        alt_reads_detail=[], g_reads_at_p0=0, a_reads_at_p0=0)

print(json.dumps(derived, indent=2)[:200])

# --- detailed walk: per read covering P0: allele at M25, P0 base, XA info ---
final = {}
for tag, opener in (('tumor', bam_access.open_tumor), ('normal', bam_access.open_normal)):
    bam = opener()
    rows = []
    for r in bam.fetch('chr1', POS0 - 200, POS0 + 200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        # bases at POS0 and TARGET via aligned pairs
        base_at = {}
        rp = r.reference_start
        qi = 0
        for op, l in r.cigartuples:
            if op in (0, 7, 8):
                for k in range(l):
                    base_at[rp] = r.query_sequence[qi].upper()
                    rp += 1
                    qi += 1
            elif op in (2, 3):
                rp += l
            elif op == 1:
                qi += l
            elif op == 4:
                qi += l
        if POS0 not in base_at:
            continue
        xa = r.get_tag('XA') if r.has_tag('XA') else None
        xa_nm, xa_off = None, None
        if xa:
            parts = xa.rstrip(';').split(';')[0].split(',')
            try:
                xa_off = (r.reference_start + 1) - abs(int(parts[1]))
                xa_nm = int(parts[3])
            except ValueError:
                pass
        rows.append(dict(qn=r.query_name[-14:], p0=base_at[POS0],
                         m25=base_at.get(TARGET, '-'),
                         strand='R' if r.is_reverse else 'F',
                         mapq=r.mapping_quality,
                         nm=r.get_tag('NM') if r.has_tag('NM') else None,
                         xa_nm=xa_nm, xa_offset=xa_off,
                         mate_pos=r.next_reference_start,
                         tlen=r.template_length,
                         alt_is_perfect_downstream=None))
    bam.close()
    final[tag] = rows

p0_c_reads = [r for r in final['tumor'] if r['p0'] == 'C']
m25_G_p0 = [r for r in final['tumor'] if r['m25'] == 'G']
m25_G_p0_T = [r for r in m25_G_p0 if r['p0'] == 'T']
m25_A_p0_C = [r for r in final['tumor'] if r['m25'] == 'A' and r['p0'] == 'C']
m25_A_p0_T = [r for r in final['tumor'] if r['m25'] == 'A' and r['p0'] == 'T']

derived['contingency_tumor'] = dict(
    reads_covering_p0=len(final['tumor']),
    reads_covering_both_sites=sum(1 for r in final['tumor'] if r['m25'] in 'AG'),
    m25G_p0T=len(m25_G_p0_T), m25G_p0C=sum(1 for r in m25_G_p0 if r['p0'] == 'C'),
    m25A_p0C=len(m25_A_p0_C), m25A_p0T=len(m25_A_p0_T),
    m25A_p0C_all_xa_nm0=all(r['xa_nm'] == 0 for r in m25_A_p0_C),
    m25A_p0C_xa_offsets=sorted({r['xa_offset'] for r in m25_A_p0_C}),
    m25A_p0C_strands=sorted({r['strand'] for r in m25_A_p0_C}),
    m25A_mapq=[r['mapq'] for r in final['tumor'] if r['m25'] == 'A'],
    m25A_p0C_nm=[r['nm'] for r in m25_A_p0_C],
    m25None_p0T=sum(1 for r in final['tumor'] if r['m25'] == '-'))
derived['contingency_normal'] = dict(
    reads_covering_p0=len(final['normal']),
    p0C=sum(1 for r in final['normal'] if r['p0'] == 'C'),
    p0T=sum(1 for r in final['normal'] if r['p0'] == 'T'),
    m25G_p0T=sum(1 for r in final['normal'] if r['m25'] == 'G' and r['p0'] == 'T'),
    m25A_reads_reaching_p0=sum(1 for r in final['normal'] if r['m25'] == 'A'))

# paralog summary
derived['paralog'] = dict(
    xa_hits_all_reads=True, offset_bp=4135,
    interpretation=('near-collinear duplicated segment at chr1~159045041 (0-based); its reference '
                    'haplotype at the homologous sites is A/C, exactly matching the alt-read sequences'))

# merge into original extractor evidence
src = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0200/evidence.json'
base = json.load(open(src))
base['derived_features'] = derived
json.dump(base, open(src, 'w'), indent=2)
print('merged; alt C reads:', len(p0_c_reads), 'm25G&p0T:', len(m25_G_p0_T))
print(json.dumps(derived['contingency_tumor'], indent=1))
print(json.dumps(derived['contingency_normal'], indent=1))
print(json.dumps(derived['tumor']['m25_site'], indent=1))
print(json.dumps(derived['normal']['m25_site'], indent=1))