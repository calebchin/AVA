import json

p = '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0189/'
ev = json.load(open(p + 'evidence.json'))
cust = json.load(open(p + 'custom_features.json'))

ev['derived'] = {
    'custom_extractor': '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0189/VAR0189_extractor.py',
    'changes_vs_shared': ('added ref-read background profiling (NM/end_dist/BQ/MAPQ/strand/readlen histograms for REF reads), '
                          'MD-tag-based true-reference mismatch calling per read over the full read span, fragment-level '
                          '(query name, both mates merged) haplotype analysis across target/+24/+103 columns, and mate '
                          'layout (template length, mate start).'),
    'ref_read_background': {
        'tumor_ref_nm_hist': {'0': 66, '1': 18, '2': 1},
        'normal_ref_nm_hist': {'0': 36, '1': 27, '2': 5},
        'alt_nm_hist': {'2': 11, '3': 3},
        'note': 'every tumor alt read has NM>=2 while ~79% of tumor ref reads and ~54% of normal ref reads are NM=0'},
    'md_truth_haplotypes_of_target_covering_reads': {
        'description': 'per-read mismatch positions vs true reference from MD tags, offsets relative to chr12:10259769',
        'tumor': [
            ['(0 mismatches)', 64],
            ['(-88 only, ref G read C, a ~100%-shared ref/read discrepancy present in both samples)', 18],
            ['(single scattered mismatch: -8,+27 / +4 / +7)', 3],
            ['ALT reads (14): (0,+24) x10, (0,+24,+103) x2, (0,-88) x1, (-88,0,+24) x1', 14],
        ],
        'normal': [
            ['(0 mismatches)', 34],
            ['(-88 only)', 13],
            ['(+24 only, NM=1 -> clean single-mismatch reads)', 14],
            ['(-88,+24)', 2],
            ['(+24,+103)', 4],
            ['(+24,+36)', 1],
        ],
        'note': ('every tumor alt read = C>T at target PLUS C>T at +24 (chr12:10259793); 2 alt reads also A>T at +103 '
                 '(chr12:10259872); in the normal the SAME divergent pattern exists WITHOUT the target change: reads '
                 '(C@target, T@+24, +/-T@+103, +/- ref-discrepancy G>C at -88 chr12:10259681)'),
    },
    'neighbor_site_plus24_chr12_10259793_CT': {
        'tumor_reads_T': 19, 'tumor_reads_C': 84, 'tumor_T_frac': 0.184,
        'normal_reads_T': 36, 'normal_reads_C': 49, 'normal_T_frac': 0.424,
        'tumor_targetC_reads_with_T_at_24': 0,
        'tumor_targetC_reads_with_C_at_24': 61,
        'normal_targetC_reads_with_T_at_24': 21,
        'normal_targetC_reads_with_C_at_24': 32,
        'note': ('+24 C>T looks like a true germline het in the normal (multiple reads whose ONLY mismatch is +24, '
                 'NM=1); in the tumor ZERO target-covering ref reads carry it while all 14 alt reads do'),
    },
    'neighbor_site_plus103_chr12_10259872_AT': {
        'tumor_reads_T': 24, 'tumor_reads_A': 73, 'tumor_T_frac': 0.229,
        'normal_reads_T': 37, 'normal_reads_A': 37, 'normal_T_frac': 0.500,
        'tumor_targetC_reads_with_T_at_103': 0,
        'tumor_targetC_reads_with_A_at_103': 8,
    },
    'ref_discrepancy_at_-88_chr12_10259681': {
        'tumor_reads_C_vs_refG': 91, 'tumor_reads_G': 0,
        'normal_reads_C_vs_refG': 64, 'normal_reads_G': 0,
        'note': 'all reads in both samples read C where GRCh38 has G: shared Alu/paralog reference divergence, not a variant signal',
    },
    'reference_reconstruction_offsets_-60_to_+60': 'TAATCCCAGCACTTTGGGAGGTTGAGGCAGACGGATCACGTGAAGTTGGGAGTTTGAGATCAGCCTGGCCAACATGGTGAAACCCTGTCTTTACTAGAAATACAAAAATTAGCCAGGCGTT',
    'repeat_context_note': ('reconstructed sequence matches the Alu repeat left-arm consensus motif (TAATCCCAGCACTTTGGGAGG...); '
                            'together with the shared reference/read discrepancy at -88 this places the candidate inside an '
                            'Alu-family repeat prone to cross-mapping from other similar copies'),
    'fragment_haplotypes_target_plus24_plus103_tumor': [
        [('C', 'C', '-'), 53], [('C', '-', '-'), 24], [('C', 'C', 'A'), 8],
        [('T', 'T', '-'), 11], [('T', 'T', 'T'), 2], [('T', '-', '-'), 1],
        [('no target coverage, +24 C', 12), ('no target coverage, +24 T', 6)],
    ],
    'fragment_haplotypes_target_plus24_plus103_normal': [
        [('C', 'C', '-'), 27], [('C', '-', '-'), 14], [('C', 'C', 'A'), 5],
        [('C', 'T', '-'), 17], [('C', 'T', 'T'), 4], [('C', '-', 'T'), 1],
        [('no target coverage, +24/-103 variants ~22-25 frags', None)],
    ],
    'insert_size_median': {'tumor_alt': 451.5, 'tumor_ref': 440.0, 'normal_ref': 413.5},
    'no_target_coverage_but_T_at_24_starts_tumor': [10259771, 10259780, 10259783, 10259786, 10259789, 10259857],
}
json.dump(ev, open(p + 'evidence.json', 'w'), indent=2)
print('merged ok; top-level keys:', list(ev.keys()))