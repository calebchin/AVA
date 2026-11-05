"""Probe 2 for VAR0329: pileup-based window scan tumor vs normal (retries)."""
import sys, collections, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 116128879
POS0 = POS - 1
HALF = 60
start, end = POS0 - HALF, POS0 + HALF + 1

def scan(sample, bam, tag):
    cols = {}
    for attempt in range(5):
        try:
            cols = {}
            for col in bam.pileup(CHROM, start, end, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if not (start <= col.reference_pos < end):
                    continue
                c = {"A":0,"C":0,"G":0,"T":0,"N":0,"O":0}
                tlen = []; lens = []
                for pr in col.pileups:
                    a = pr.alignment
                    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                        c["O"] += 1
                        continue
                    qpos = pr.query_position
                    if qpos is None:
                        c["N"] += 1
                        continue
                    seq = a.query_sequence
                    if seq is None:
                        continue
                    b = seq[qpos].upper()
                    c[b if b in c else "O"] += 1
                    if col.reference_pos == POS0:
                        tlen.append(abs(a.template_length or 0))
                        lens.append(a.query_length or len(seq))
                cols[col.reference_pos] = (c, tlen, lens)
            break
        except Exception as e:
            print(f"  [{tag}] retry {attempt+1}: {type(e).__name__}", file=sys.stderr)
            time.sleep(3)
            import traceback; traceback.print_exc()
    print(f"=== {tag} ===")
    for p in sorted(cols):
        c, tlen, lens = cols[p]
        tot = sum(v for k, v in c.items() if k not in ("N","O"))
        if p == POS0 or tot == 0 or (tot >= 4 and (max(c[k] for k in "ACGT") / tot if tot else 0) < 0.92):
            print(f"  chr3:{p+1} n={tot} {dict((k,v) for k,v in c.items() if v)}"
                  + (f"  tlen={collections.Counter(tlen)} lens={collections.Counter(lens)}" if p == POS0 else ""))
    return cols

tumor = open_tumor()
scan("tumor", tumor, "TUMOR +/-60bp")
tumor.close()

normal = open_normal()
scan("normal", normal, "NORMAL +/-60bp")
normal.close()
