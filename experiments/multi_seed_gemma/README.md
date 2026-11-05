# Multi-seed 340-variant run (5 independent seeds)

Each seed_N/ is fully self-contained and shares nothing with the others:
  orchestrator_prompt.txt        paste into the orchestrating agent (paths already filled in)
  review_run/sample340_blinded.csv   orchestrator-only locus list (row order shuffled with random.Random(N))
  variant_review_poc/            sub-agent workspace: venv/, scripts/, data/, runs/
Outputs per seed: variant_review_poc/runs/<variant_id>/ and review_run/run340_manifest.csv

BEFORE RUNNING: put tumor.bai and normal.bai in each seed's variant_review_poc/data/ (bam_access.py
looks for them there), or set TUMOR_BAM / NORMAL_BAM to local indexed BAM slices. The remote BAM URL
currently returns 404, so the extractor fails until one of these is provided.
Start each orchestrator with its working directory set to its own seed_N/ folder.
