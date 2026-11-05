"""Extra read-level features for VAR0101 (blind): forward-strand error profile in a
+/-60bp window around chr2:241193889, per-read NM of ref reads, and strand-specific
mismatch rates. Uses the shared bam_access helper (read-only)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 241193889
REF, ALT = "C", "T"
W = 60

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    try:
        bam = opener()
    except TypeError:
        bam = opener()
    it = bam.fetch("chr2", POS - W - 1, POS + W)
    # per-window-position counts of non-ref mismatches split by read strand and by alt base
    pos_err = collections.defaultdict(collections.Counter)   # win_pos -> Counter(base->count)
    pos_depth = collections.defaultdict(collections.Counter)  # win_pos -> Counter(('f','r') depth)
    site_alt_strands_at_windows = collections.Counter()
    for r in it:
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        s = "+" if not r.is_reverse else "-"
        seq = r.query_sequence
        qual = r.query_qualities
        for qp, refp in r.get_aligned_pairs(matches_only=True):
            if refp is None or qp is None:
                continue
            if not (POS - W <= refp + 1 <= POS + W):
                continue  # refp is 0-based; win in 1-based
            wp = refp + 1
            b = seq[qp]
            pos_depth[wp][s] += 1
            if b != "C" if wp == POS else False:
                pass
        # simpler: count mismatches relative to expected ref base; we only know ref at POS.
        # Instead tally all observed bases at window positions (context of surrounding variation).
    # second pass for observed base tallies
    it = bam.fetch("chr2", POS - W - 1, POS + W)
    obs = collections.defaultdict(collections.Counter)
    for r in it:
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        s = "+" if not r.is_reverse else "-"
        seq = r.query_sequence
        for qp, refp in r.get_aligned_pairs(matches_only=True):
            if refp is None or qp is None:
                continue
            wp = refp + 1
            if POS - W <= wp <= POS + W:
                obs[(wp, s)][seq[qp]] += 1
    # report, for each window position with >=10 total reads, non-majority bases by strand
    print("=== %s window mismatch profile (positions with any non-majority base, +/-60bp) ===" % name)
    rows = []
    for wp in range(POS - W, POS + W + 1):
        tot = sum(sum(c.values()) for s2, c in [(k[1], v) for k, v in obs.items() if k[0] == wp]) if obs else 0
        bystrand = {s2: c for (p, s2), c in obs.items() if p == wp}
        if not bystrand:
            continue
        n = sum(sum(c.values()) for c in bystrand.values())
        if n < 10:
            continue
        tot = collections.Counter()
        for c in bystrand.values():
            tot.update(c)
        maj, cnt = tot.most_common(1)[0]
        errs = {b: v for b, v in tot.items() if b != maj and v >= 1}
        if errs:
            fwd_err = {b: bystrand.get("+", collections.Counter())[b] for b in errs}
            rev_err = {b: bystrand.get("-", collections.Counter())[b] for b in errs}
            rows.append((wp, maj, n, errs, fwd_err, rev_err))
    for wp, maj, n, errs, fe, re in rows:
        marker = "  <-- CANDIDATE" if wp == POS else ""
        print("pos=%d major=%s n=%d errs=%s fwd=%s rev=%s%s" % (wp, maj, n, errs, fe, re, marker))
    bam.close()