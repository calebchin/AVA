import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr10", 115405496
for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    # pileup mismatch profile across +/-60bp window
    mism = collections.Counter()
    soft = 0
    for read in fh.fetch(chrom, pos-61, pos+60):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.get_tag('NM') if read.has_tag('NM') else 0: pass
        nm = read.get_tag('NM') if read.has_tag('NM') else 0
        mism[nm] += 1
        soft += read.query_alignment_length - (read.infer_read_length() or 0) if False else 0
    print(name, "NM dist (window 120bp):", dict(sorted(mism.items())))
    fh.close()

# non-reference bases across a 30bp window in tumor: is alt T enrichment localized or part of a noisy patch?
fh = open_tumor()
win = collections.defaultdict(collections.Counter)
for p in fh.pileup(chrom, pos-15, pos+15, stepper="nofilter", min_base_quality=0):
    r = p.reference_pos + 1
    for pr in p.pileups:
        if pr.alignment.is_del or pr.alignment.is_refskip: continue
        qpos = pr.query_position
        seq = pr.alignment.query_sequence
        b = seq[qpos] if qpos is not None else "?"
        win[r][b] += 1
for r in sorted(win):
    c = win[r]
    tot = sum(c.values())
    if r == pos:
        print(f"SITE {r}: {dict(c)} tot={tot}")
    else:
        nonref = tot - c.get('A' if False else '', 0)
refbase_hist = {}
fh.close()
# Print window summary
