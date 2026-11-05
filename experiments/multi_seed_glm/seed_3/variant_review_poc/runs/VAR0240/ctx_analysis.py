import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import statistics, collections

CHROM, POS, REF, ALT = 'chr10', 130438461, 'A', 'G'
pos0 = POS - 1

for label, opener in (('TUMOR', open_tumor), ('NORMAL', open_normal)):
    aln = opener()
    ref_nms = []
    alt_mismatch_positions = collections.Counter()
    ref_mismatch_positions = collections.Counter()
    n_reads = 0
    for r in aln.fetch(CHROM, pos0 - 60, pos0 + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not r.query_sequence:
            continue
        n_reads += 1
        try:
            nm = r.get_tag('NM')
        except KeyError:
            nm = None
        quals = r.query_qualities
        seq = r.query_sequence
        # get pileup positions of this read
        pairs = r.get_aligned_pairs()
        # find query index at pos
        qi = None
        for p, q in pairs:
            if p == pos0 and q is not None:
                qi = q
                break
        base = seq[qi] if qi is not None else None
        bq = quals[qi] if qi is not None else None
        is_alt = (base == ALT)
        # mismatch positions across read (within +-60 window)
        pairs_by_q = [(p, q) for p, q in pairs if q is not None]
        for i, (p, q) in enumerate(pairs_by_q):
            # mismatch detection: compare read base to reference via md tag not easily; approximate with NM tag positions
            pass
        # simpler: get mismatches from md tag
        try:
            md = r.get_tag('MD')
        except KeyError:
            md = None
        mism = []
        if md is not None:
            import re
            idx = 0
            for tok in re.findall(r'\d+|[ACGT]|\^[ACGT]+', md):
                if tok.isdigit():
                    idx += int(tok)
                elif tok.startswith('^'):
                    idx += len(tok) - 1
                else:
                    for c in tok:
                        mism.append(idx)
                        idx += 1
        # convert read-mismatch idx to reference positions
        qpos_to_rpos = {q: p for p, q in pairs if p is not None and q is not None}
        if is_alt:
            for mi in mism:
                p = qpos_to_rpos.get(mi)
                if p is not None and abs(p - pos0) <= 100:
                    alt_mismatch_positions[p - pos0] += 1
        else:
            if nm is not None:
                ref_nms.append(nm)
            for mi in mism:
                p = qpos_to_rpos.get(mi)
                if p is not None and abs(p - pos0) <= 100:
                    ref_mismatch_positions[p - pos0] += 1
    print(f'--- {label} ---')
    print(f'reads={n_reads} ref_NM_median={statistics.median(ref_nms) if ref_nms else None} ref_NM_mean={round(statistics.mean(ref_nms),2) if ref_nms else None}')
    print(f'ref_NM>4: {sum(1 for n in ref_nms if n > 4)}/{len(ref_nms)}')
    print('alt-read mismatch positions (offset from pos, count):', dict(sorted(alt_mismatch_positions.items())))
    hot = [(o, c) for o, c in ref_mismatch_positions.most_common(5)]
    print('top ref-read mismatch offsets:', hot)
    print('total ref mismatch events in window:', sum(ref_mismatch_positions.values()))
    aln.close()
