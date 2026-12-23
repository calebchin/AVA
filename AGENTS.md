# AVA

I own the code and the decisions in this project. Propose and explain; do not decide for me. These rules override any plugin or skill that says otherwise.

## Code

- Keep files and functions few. Only add new files and functions if it is necessary to maintain modularity.
- Comments and docstrings are concise, follow PEP 8 and PEP 257, and describe a function's input and output in an imperative sentence ("Return the ..."), not "Input: ... Output: ..." labels. Design reasoning goes in `docs/`, never in comments.

## Diffs

- Keep each diff small enough to read in one sitting, and limited to one change.
- For large architecture changes such as a new module or new dependencies: describe it to me and ensure there is not a more effective way to solve the problem with the existing code. 

## Design decisions

- `docs/design.md` is the main design doc. Keep it simple: what AVA does, not the history of how we chose it.
- Track ideas and future work raised during conversations in `docs/ideas.md`.
- Each architecture decision gets an ADR at `docs/adr/NNNN-short-title.md` with status, context, decision and consequences, linked from `docs/design.md`.
- An ADR stays `Proposed` until I accept it. Do not build on a proposed ADR.

## Tests

Before writing tests for a new feature or version, walk me through the strategy: what is tested, what correct means, and what is not covered. Write them only after we agree it is the right evaluation.

## Checks

Formatting, linting, type checks and tests must pass locally and in CI. Do not suppress or loosen a check without my approval.

Use uv for dependencies and for running everything:

```sh
uv sync
uv run ruff format --check
uv run ruff check
uv run mypy
```

CI and tests are not set up yet. Update this section when they are.

## Before each commit

1. Stage the change and run the checks.
2. For changes that touch code (skip for docs-only Markdown changes), launch a fresh sub-agent (not a fork) to review the staged diff. Give it the diff, this file and `docs/design.md`, but not your reasoning. Ask for bugs, workarounds, and broken rules from this file.
3. Show me its findings, including any you disagree with. Commit only when I say so.
