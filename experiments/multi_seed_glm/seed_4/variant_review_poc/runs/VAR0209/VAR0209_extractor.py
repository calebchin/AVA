"""Custom follow-up view for VAR0209 (chr22:31051727 A>G).

Based on the shared extractor, modified to:
  1. report WHICH read end the alt base sits on (query start vs query end) and read length,
  2. dump the full record of every non-ref primary read at the site (tumor),
  3. show ref-vs-alt base quality at the same cycle position context,
  4. re-run the tumor pileup with min_base_quality=0 already in the shared script,
     so nothing else changed.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr22", 31051727
POS0 = POS - 1
REF, ALT = "A", "G"


def dump_reads(bam, label):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(sample=label)
            if qpos is None:
                rec["note"] = "deletion/skip at site"
            else:
                seq = aln.query_sequence
                base = seq[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                qlen = aln.query_length or len(seq)
                rec.update(base=base, bq=bq, qpos=qpos, qlen=qlen,
                           at_query_start=(qpos == 0), at_query_end=(qpos == qlen - 1),
                           mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                           ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                           cigar=aln.cigarstring,
                           dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                           supp=bool(aln.is_supplementary), qc=bool(aln.is_qcfail))
                try:
                    rec["nm"] = int(aln.get_tag("NM"))
                except KeyError:
                    rec["nm"] = None
                try:
                    rec["fwd_read_len"] = aln.infer_read_length()
                except Exception:
                    rec["fwd_read_len"] = None
            out.append(rec)
    return out


def main():
    bt = bam_access.open_tumor()
    tumor = dump_reads(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    normal = dump_reads(bn, "normal"); bn.close()

    nonref_t = [r for r in tumor if r.get("base") and r["base"] != REF]
    result = dict(
        tumor_total=len(tumor),
        tumor_nonref_records=nonref_t,
        tumor_cycle_position=[r.get("qpos") for r in nonref_t],
        normal_total=len(normal),
        normal_nonref=[r for r in normal if r.get("base") and r["base"] != REF],
    )
    print(json.dumps(result, indent=2))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_view.json"), "w") as fh:
        json.dump(result, fh, indent=2)


if __name__ == "__main__":
    main()