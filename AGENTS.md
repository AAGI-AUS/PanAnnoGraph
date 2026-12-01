# AGENTS.md

Instructions for any AI agent (Claude, Codex, Copilot, etc.) working in this repo.

## Project in one paragraph

PanAnnoGraph works with a Minigraph-Cactus pangenome graph of rice in GFA 1.1 format
(`S`, `L`, `W` lines) plus a GFF3 annotation of one embedded genome. The pipeline
calls the variants each assembly carries inside every gene, classifies their effect on the protein, and labels how well supported
each high-impact call is (see `README.md` and `docs/CHECKPOINTS.md`).

## Start-of-session checklist

1. Read `docs/PROGRESS.md` (current state and next steps).
2. Read `docs/DECISIONS.md` so you do not reverse a past decision silently.
3. Check `git status` and `git log --oneline -10`.
4. Only then start work.

## End-of-session checklist

1. Update `docs/PROGRESS.md`: move finished items, add a dated session-log entry, refresh "Next steps".
2. Add an entry to `docs/DECISIONS.md` for any non-trivial choice.
3. Commit with a clear message. Do not leave the working tree dirty without saying so.

## Rules

- **Do not invent facts about the data.** If a file's contents, size, or format has not been
  inspected, say so and mark it `UNVERIFIED` in the docs. Inspect first (`head`, `grep`, etc.).
- **Never commit data files** (GFA, FASTA, GFF3 over ~1 MB, GAF, etc.). They are git-ignored.
  Small hand-made fixtures for tests go in `tests/fixtures/` and may be committed
  (use `git add -f` for fixtures that match an ignore pattern).
- **GFA is not GFA2.** We use GFA 1.1 (`S`, `L`, `P`, `W`). Do not introduce GFA2 line types
  (`E`, `O`, `F`, `G`) without a decision-log entry.
- **Sequence names must match** between GFA walks (`W` field 4 / `P` name) and GFF3 column 1.
  Any renaming step must be scripted and documented, never done by hand.
- **Coordinates:** GFF3 is 1-based, closed. GFA `W` start/end is 0-based, half-open.
  Convert explicitly and test the conversion.
- Prefer streaming parsers; full rice-scale graphs may not fit comfortably in memory.
- Keep functions small and tested. Add a test with every parser/coordinate function.
- Ask before adding heavy dependencies; record the choice in `docs/DECISIONS.md`.
- **No local details in the repository.** No absolute paths into a home directory or a mounted disk, no `~/` paths, no user or host
  names, no credentials, in code, scripts, docs or tests. Defaults are relative to the repository root; settings read from the
  environment carry a project prefix (`GENE_*`, `RICETEST_*`, `PAG_*`). `tests/test_portability.py` enforces this.

## Conventions

- Language: Python 3.10+ unless D-001 says otherwise.
- Style: `ruff` + `black` defaults; type hints on public functions.
- Tests: `pytest`, run with `pytest -q`.
- Commits: imperative mood, one logical change each (`Add W-line parser`).

## Where things live

See the layout table in `README.md`.

## Checkpoints

- Read `docs/CHECKPOINTS.md` at the start of a session; it lists the plan and what is done.
- When a checkpoint's "Done when" condition is met, run `scripts/checkpoint.sh cp-N "message"`,
  update the status table in `docs/CHECKPOINTS.md`, then `git push --follow-tags`.
- GrAnnoT is an external tool. Do not copy its code here until the licence is confirmed
  (see `docs/GRANNOT_ASSESSMENT.md`).
