import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam

from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1  # 0-based

out = {}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    info = {}
    # sequence context +-15
    try:
        base = fh.fetch(CHROM, p0, p0 + 1)
        ctx = []
        for b in fh.fetch(CHROM, p0 - 20, p0 + 21):
            ctx.append(b)
    except Exception as e:
        info["context_err"] = str(e)
    # reference sequence via a fetch on the file's reference if available
    try:
        refseq = fh.get_reference_sequence()
        ctx_seq = refseq[p0 - 10:p0 + 11] if refseq else None
        base_ref = refseq[p0] if refseq else None
        info["ref_base_from_header"] = base_ref
        info["context_21bp"] = ctx_seq
    except Exception as e:
        info["refseq_err"] = str(e)

    # per-read pileup detail at and around locus
    ref_nm, alt_nm = [], []
    ref_mq, alt_mq = [], []
    other_bases = collections.Counter()
    # neighboring mismatch density: count non-ref bases in +-10bp across all reads
    neighbors = collections.Counter()
    for col in fh.pileup(CHROM, p0 - 10, p0 + 11, truncate=False, stepper="nofilter",
                         min_base_quality=0, fasta=None):
        qp = col.reference_pos
        for rd in col.pileups:
            if rd.is_del or rd.is_refskip:
                continue
            a = rd.alignment
            if a.is_secondary or a.is_supplementary or not a.is_proper_pair:
                pass
            bq = a.query_qualities[rd.query_position] if rd.query_position is not None else 0
            base_ = a.query_sequence[rd.query_position] if rd.query_position is not None else "N"
            if qp == p0:
                if base_ == REF:
                    ref_nm.append(a.get_tag("NM") if a.has_tag("NM") else None)
                    ref_mq.append(a.mapping_quality)
                elif base_ == ALT:
                    alt_nm.append(a.get_tag("NM") if a.has_tag("NM") else None)
                    alt_mq.append(a.mapping_quality)
                other_bases[base_] += 1
            else:
                refb = None
                try:
                    from bam_access import open_tumor as _t
                except Exception:
                    pass
                # don't have refseq per read easily; use context from ref if needed below
                neighbors[(qp, base_)] += 1
    info["ref_nm_dist"] = collections.Counter(ref_nm)
    info["alt_nm_dist"] = collections.Counter(alt_nm)
    info["ref_mq"] = sorted(ref_mq)
    info["alt_mq"] = sorted(alt_mq)
    info["other_bases"] = dict(other_bases)
    out[name] = info

print(json.dumps(out, default=str, indent=1))