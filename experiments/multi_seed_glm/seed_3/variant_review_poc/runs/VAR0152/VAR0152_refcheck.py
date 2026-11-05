#!/usr/bin/env python
"""Definitive per-read reference-vs-observed alignment for selected registers.
For each read: full cigar walk gives (ref0, raw base) for every aligned column;
observed forward base = raw, complemented if reverse. Compare against the read's
own get_reference_sequence() slice (reference orientation), position by position."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

COMP = str.maketrans("ACGTacgtN", "TGCAtgcba")  # placeholder, fixed below
COMP = str.maketrans("ACGTacgt", "TGCAtgca")

def show(aln, label):
    """Print reference and observed fwd bases over ref0 17903620..17903655."""
    refseq = aln.get_reference_sequence()          # aligned span, reference orientation
    obs = aln.get_forward_sequence()               # ref-orientation observed
    qual = aln.query_qualities
    # walk cigar: map ref0 -> read index in FORWARD orientation
    rp = aln.get_reference_positions(full_length=True)  # RAW-read-indexed
    n_raw = len(rp)
    # forward index k corresponds to raw index n_raw-1-k if reverse
    pairs = []
    for k, raw_i in enumerate(range(n_raw)):
        ref0 = rp[raw_i]
        if ref0 is None: continue
        if not 17903620 <= ref0 <= 17903655: continue
        fwd_i = raw_i if not aln.is_reverse else n_raw - 1 - raw_i
        obs_fwd = obs[fwd_i].upper() if 0 <= fwd_i < len(obs) else '?'
        rbase = refseq[fwd_i].upper() if 0 <= fwd_i < len(refseq) else '?'
        pairs.append((ref0 + 1, rbase, obs_fwd, qual[fwd_i]))
    print(f"{label}: strand={'F' if not aln.is_reverse else 'R'} cigar={aln.cigarstring} "
          f"span={aln.reference_start+1}-{aln.reference_end} name={aln.query_name}")
    for p, rb, ob, bq in pairs:
        mark = f"  <== DIFF" if rb != ob and rb in "ACGT" else ""
        print(f"   1-based {p}: ref={rb} obs={ob} bq={bq}{mark}")

def grab(bam, pred, label):
    for aln in bam.fetch("chr17", 17903600, 17903660):
        if pred(aln):
            show(aln, label)
            return

print("############ TUMOR ############")
bt = bam_access.open_tumor()
grab(bt, lambda a: a.reference_start == 17903612 and a.cigarstring == "73M", "R-reg 73M (MD=18T54)")
grab(bt, lambda a: a.reference_start == 17903600 and a.cigarstring == "1S52M", "F-reg 1S52M (MD=30T6T14) G-call")
grab(bt, lambda a: a.reference_start == 17903600 and a.cigarstring == "55M", "F-reg 55M (MD=30T6T8T8)")
bt.close()
print("############ NORMAL ############")
bn = bam_access.open_normal()
grab(bn, lambda a: a.reference_start == 17903612 and a.cigarstring == "73M", "R-reg 73M")
bn.close()
