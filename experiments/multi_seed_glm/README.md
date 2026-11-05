# Multi-seed 340-variant run, GLM 5.3 Flash via Claude Code (5 independent seeds)

Each seed_N/ is fully self-contained and shares nothing with the others:
  orchestrator_prompt.txt        paste into the orchestrating agent (paths already filled in)
  review_run/sample340_blinded.csv   orchestrator-only locus list (row order shuffled with random.Random(N))
  variant_review_poc/            sub-agent workspace: venv/, scripts/, data/, runs/
Outputs per seed: variant_review_poc/runs/<variant_id>/ and review_run/run340_manifest.csv

Start each orchestrator with its working directory set to its own seed_N/ folder.
Sub-agents use the session default model (GLM 5.3 Flash); no model/effort override is passed.
