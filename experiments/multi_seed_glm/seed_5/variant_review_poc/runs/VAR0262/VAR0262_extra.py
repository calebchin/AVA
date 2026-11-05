import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos0 = 32742922 - 1
window = 15

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    alt_rows = []
    fwd_ct = {k: 0 for k in range(pos0 - window, pos0 + window + 1)}
    fwd_depth = {k: 0 for k in fwd_ct}
    fwd_allT = {k: 0 for k in fwd_ct}   # any T on fwd read (context-independent)
    for read in fh.fetch("chr14", pos0 - window, pos0 + window + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_qcfail:
            continue
        qmap = {rp: i for i, rp in enumerate(read.get_reference_positions(full_length=True))}
        qp = qmap.get(pos0)
        if qp is not None and read.query_sequence[qp] == 'T':
            ds = qp
            de = read.query_length - 1 - qp
            alt_rows.append(dict(fwd=not read.is_reverse, ds=ds, de=de,
                                 bq=read.query_qualities[qp], start=read.reference_start,
                                 nm=read.get_tag('NM') if read.has_tag('NM') else None))
        if not read.is_reverse:
            for co, qp2 in qmap.items():
                if pos0 - window <= co <= pos0 + window:
                    fwd_depth[co] += 1
                    if read.query_sequence[qp2] == 'T':
                        fwd_allT[co] += 1
                        if co == pos0:
                            fwd_ct[co] += 1
    print("=====", name)
    for r in alt_rows:
        print("  alt read fwd=%s front_dist=%d back_dist=%d bq=%d start=%d nm=%s" %
              (r['fwd'], r['ds'], r['de'], r['bq'], r['start'], r['nm']))
    print("  offset  fwdT(fwddepth)")
    for co in sorted(fwd_ct):
        o = co - pos0
        print("   %+3d  %d/%d" % (o, fwd_allT[co], fwd_depth[co]))