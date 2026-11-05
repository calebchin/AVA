import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

RANGE = (32260530, 32260570)   # 0-based window to view
def audit(bam, sample, out):
    out[sample] = []
    for a in bam.pileup('chr9', 32260557, 32260558, truncate=True, stepper='nofilter',
                        max_depth=1000000, min_base_quality=0):
        if a.reference_pos != 32260557: continue
        for pr in a.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if aln.is_secondary or aln.is_supplementary: continue
            seq = aln.query_sequence or ''
            base = seq[qpos].upper() if (qpos is not None and seq) else '?'
            row = dict(query_name=aln.query_name, strand=('-' if aln.is_reverse else '+'),
                       base=base, qpos=qpos, bq=(aln.query_qualities[qpos] if aln.query_qualities and qpos is not None else None),
                       mq=aln.mapping_quality, cigar=aln.cigarstring,
                       MD=aln.get_tag('MD') if aln.has_tag('MD') else None,
                       NM=aln.get_tag('NM') if aln.has_tag('NM') else None,
                       ref_start0=aln.reference_start, is_rev=aln.is_reverse)
            # observed read base per REF SLOT (query_position from pysam pileup includes SoftClips;
            # get_aligned_pairs query positions are in the same coordinate space as query_sequence index)
            obs = {}
            try:
                for qp, rp, rb in aln.get_aligned_pairs(with_seq=True):
                    if qp is not None and rp is not None and RANGE[0] <= rp < RANGE[1]:
                        rbU = rb.upper() if rb else None
                        obs[rp] = (seq[qp].upper(), rbU)
            except Exception:
                obs = None
            row['obs'] = obs
            row['softclip'] = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            row['clipseq'] = (seq[:aln.get_tag('') if False else 0]).upper() if False else None
            out[sample].append(row)
    bam.close()

res = {}
for nm, op in (('tumor', bam_access.open_tumor), ('normal', bam_access.open_normal)):
    b = op(); audit(b, nm, res)
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0082/audit2.json', 'w') as f:
    json.dump(res, f, indent=1, default=str)

def show(name, only=None):
    print('====', name)
    for row in res[name]:
        if only and (row['base'] in only) is False:
            continue
        obs = row['obs']
        if obs is None:
            print("OBS-FAIL", row['query_name']); continue
        ctx = ''.join((obs.get(r, ('-','-'))[0] if obs.get(r) else 'X') for r in range(*RANGE))
        ref = ''.join((obs[r][1] if (r in obs and obs[r][1]) else '.') for r in range(*RANGE))
        print(f"{row['base']} {row['strand']} q{row['qpos']} bq{row['bq']} mq{row['mq']} SC{row['softclip']} NM{row['NM']} cig{row['cigar'][:22]:22s} {row['query_name'][:24]}")
        print(f"      obs[{RANGE[0]}..{RANGE[1]-1}]  {ctx}")
        print(f"      mdref              {ref}")
show('tumor', only=('C', 'A'))
show('normal')