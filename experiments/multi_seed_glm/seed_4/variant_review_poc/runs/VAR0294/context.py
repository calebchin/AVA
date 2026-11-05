import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 24192915 - 1
bt = bam_access.open_tumor()

# 1) local reference context from a clean ref read covering the site
for col in bt.pileup("chr22", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or pr.query_position is None:
            continue
        base = a.query_sequence[pr.query_position].upper()
        if base == "G" and (a.get_tag("NM") if a.has_tag("NM") else 0) == 0:
            q = pr.query_position
            lo, hi = max(0, q - 15), min(q + 15, len(a.query_sequence))
            ctx = a.get_forward_sequence()[lo:hi].upper()
            offs = lo - q   # signed offset of context[0] relative to site
            print(json.dumps(dict(qname=a.query_name[:28], context=ctx,
                                  ctx_start_offset=offs)))
            break
    else:
        continue
    break

# 2) the two alt reads with same start 24192876: compare their MDs and mate info (done above);
#    check their mates' alignment for discordance
recs = []
for col in bt.pileup("chr22", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or pr.query_position is None:
            continue
        if a.query_sequence[pr.query_position].upper() == "T":
            recs.append(a)

for a in recs:
    print(json.dumps(dict(qname=a.query_name[:28], qname_full=a.query_name,
                          mate_pos=int(a.next_reference_start), mate_rev=a.mate_is_reverse,
                          insize=a.template_length, start=int(a.reference_start), rev=a.is_reverse,
                          flag=a.flag, mapq=a.mapping_quality)))