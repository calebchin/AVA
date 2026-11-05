import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM = "chr2"
POS = 7329172  # 1-based
ZP = POS - 1   # 0-based

def probe(label, handle):
    print("=" * 70)
    print(label)
    for p in handle.pileup(CHROM, ZP, POS + 1, stepper="samtools", min_base_quality=0):
        if p.reference_pos != ZP:
            continue
        print("depth(raw incl. dels):", p.nsegments)
        # per-read detailed dump for reads overlapping the site
        for rd in p.pileups:
            if rd.is_del or rd.is_refskip:
                print(f"  read {rd.alignment.query_name}: DEL/SKIP")
                continue
            base = rd.alignment.query_sequence[rd.query_position]
            bq = rd.alignment.query_qualities[rd.query_position]
            a = rd.alignment
            # position within read (0-based from left end of read as sequenced)
            qpos = rd.query_position
            readlen = a.infer_read_length() or a.query_length
            from_end = min(qpos, (a.query_length - 1) - qpos)
            flag = "ALT" if base in "T" and rd.alignment.query_sequence[rd.query_position] == "T" else (
                "altref" if base == "T" else "")
            print(f"  read {a.query_name:30s} base={base} BQ={bq:3d} MAPQ={a.mapping_quality:3d} "
                  f"strand={'F' if not a.is_reverse else 'R'} qpos={qpos}/{a.query_length} "
                  f"from_end={from_end} NM={a.get_tag('NM') if a.has_tag('NM') else '-'} "
                  f"start={a.reference_start} dup={a.is_duplicate} sec={a.is_secondary} supp={a.is_supplementary}")
            if base == "T":
                mp = []
                for pair in a.get_aligned_pairs(with_seq=True):
                    if pair[0] is not None and pair[1] is not None and pair[2] is not None:
                        q = a.query_sequence[pair[0]]
                        r = pair[2].upper()
                        if q.upper() != r:
                            mp.append((pair[1] + 1, pair[0], q, r))
                print("      mismatches (refpos,qpos,q,r):", mp[:20])

probe("TUMOR", open_tumor())
probe("NORMAL", open_normal())