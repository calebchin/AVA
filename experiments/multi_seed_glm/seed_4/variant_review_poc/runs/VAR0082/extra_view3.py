import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr9"
SITE = 32260558
POS0 = SITE - 1

def cigar_features(aln):
    # find gaps and record type/location (1-based ref pos) between read start and site end
    ops = aln.cigartuples or []
    rp = aln.reference_start  # 0-based
    qpos = 0
    feats = []
    for op, l in ops:
        if op in (0, 7, 8):
            rp += l; qpos += l
        elif op == 4:
            feats.append(("S", qpos, l))  # softclip at query pos
            qpos += l
        elif op == 1:
            feats.append(("I", rp + 1, l))
            qpos += l
        elif op == 2:
            feats.append(("D", rp + 1, l))
            rp += l
        else:
            break
    return feats

def run(tag, bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos])
            cf = cigar_features(aln)
            # alignment events strictly between read start and the SITE position
            between = [f for f in cf if f[0] in ("D", "I") and (aln.reference_start + 1) <= f[1] <= SITE]
            clips = [f for f in cf if f[0] == "S"]
            # displayed base at site +-1..3 via manual walk
            seg = {}
            rp = aln.reference_start; q = 0
            for op, l in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(l):
                        seg[rp] = aln.query_sequence[q].upper()
                        rp += 1; q += 1
                elif op == 1:
                    seg[("I", rp)] = aln.query_sequence[q:q + l].upper()
                    q += l
                elif op == 2:
                    rp += l
                elif op == 4:
                    q += l
                else:
                    break
            ctx = "".join(seg.get(p, "?") for p in range(SITE - 6, SITE + 6))
            rows.append((base, bq, "-" if aln.is_reverse else "+", aln.reference_start + 1,
                         between, clips, ctx))
    print(f"===== {tag} =====")
    for base, bq, s, st, bet, clips, ctx in rows:
        b = ";".join(f"{t}@{p}x{l}" for t, p, l in bet) or "none"
        c = ";".join(f"{t}{l}" for t, p, l in clips) or "none"
        print(f"{base} q{bq} {s} start={st} ins/del_start->site=[{b}] clips=[{c}] ctx={ctx}")
    print(f"counts: C={sum(1 for r in rows if r[0]=='C')} / n={len(rows)}")

for name, opener in [("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)]:
    bam = opener()
    run(name, bam)
    bam.close()
