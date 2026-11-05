#!/usr/bin/env python
"""Deep-dive 4: template lengths, mate coverage of site, and local error-rate context."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS - 1

out = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    tl = {"alt": [], "ref": []}
    mate_status = {"alt": Counter(), "ref": Counter()}
    # local error rate context: for each position in +-60, count non-consensus calls from MQ40+ reads
    cols = defaultdict(list)
    reads_seen = set()
    for r in bam.fetch(CHROM, POS0 - 60, POS0 + 61):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.reference_end is None:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        b = r.query_sequence
        if not b:
            continue
        rec = dict(base=(base_at := None), tl=abs(r.template_length) if r.template_length else None,
                   mate_rev=r.mate_is_reverse, mate_start=r.next_reference_start + 1,
                   mq=r.mapping_quality)
        # base at site
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0:
                rec["base"] = r.query_sequence[qp].upper()
                break
        if rec["base"] is None:
            continue
        grp = "alt" if rec["base"] == ALT else "ref"
        tl[grp].append(rec["tl"])
        mate_status[grp]["mate_rev" if rec["mate_rev"] else "mate_fwd"] += 1
        mate_status[grp]["mate_past_site" if rec["mate_start"] and rec["mate_start"] - 1 > POS0 else "other"] += 1
    # error-rate context near site: consensus per position from all covering reads in window
    win = defaultdict(list)
    for r in bam.fetch(CHROM, POS0 - 40, POS0 + 41):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.reference_end is None:
            continue
        if r.mapping_quality < 40:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is None or qp is None:
                continue
            if POS0 - 40 <= rp <= POS0 + 40:
                b = r.query_sequence[qp].upper()
                bq = r.query_qualities[qp] if r.query_qualities else None
                # only count as "error candidate" if base != consensus; record with strand
                win[rp].append((b, "-" if r.is_reverse else "+", bq))
    bam.close()
    errs_fwd, errs_rev, tot_fwd, tot_rev = Counter(), Counter(), Counter(), Counter()
    err_detail = defaultdict(list)
    for p, lst in win.items():
        c = Counter(x[0] for x in lst)
        cons, n = c.most_common(1)[0]
        for b, s, bq in lst:
            key = p - POS  # offset vs 1-based site, 1-based positions
            if key >= 0:
                key += 1  # convert: rp 0-based p == 1-based key p+1; rel to site 1-based POS
            if s == "+":
                tot_fwd[key] += 1
            else:
                tot_rev[key] += 1
            if b != cons:
                err_detail[key].append(dict(b=b, strand=s, bq=bq, n_cov=len(lst)))
                if s == "+":
                    errs_fwd[key] += 1
                else:
                    errs_rev[key] += 1
    def med(v):
        v = sorted(x for x in v if x)
        if not v:
            return None
        return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2
    out[sample] = dict(
        alt_tlen=sorted(tl["alt"]), ref_tlen=sorted(tl["ref"]),
        mate_status=dict(mate_status),
        err_fwd={k: round(errs_fwd[k] / tot_fwd[k], 3) for k in sorted(errs_fwd) if errs_fwd[k]},
        err_rev={k: round(errs_rev[k] / tot_rev[k], 3) for k in sorted(errs_rev) if errs_rev[k]},
        cov_fwd={k: tot_fwd[k] for k in sorted(tot_fwd)},
        cov_rev={k: tot_rev[k] for k in sorted(tot_rev)},
        err_detail={str(k): v for k, v in sorted(err_detail.items())},
    )
print(json.dumps(out, indent=1, default=str))