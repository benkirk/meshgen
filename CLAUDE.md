# CLAUDE.md

Working rules for agent sessions in this repository.

## This repository is public

- It is at https://github.com/benkirk/meshgen. A push publishes every commit it carries, and can not be taken back. **Nothing private goes into any commit**: no code, mesh, number
  or note taken from a private repository or its run directories, unless the user has said that item may be
  published.
- Work that needs private inputs is done outside this repository. Its results come in only as the user allows.
- Local hand-offs (`docs/HANDOFF-*.md`, `docs/KICKOFF-*.txt`) are ignored by git and may point at private paths.
  Tracked files may not.
- Papers under copyright stay out of git (`docs/references/*.pdf` is ignored). Cite them; do not copy them.

## Git

- Base branch `main`. **Commit and push only when the user asks.** One step, one commit.
- **Stage explicit paths only, never `git commit -a` or `git add -A`.** Leave untracked files alone and name them
  in your report.
- Commits are made with the author's GitHub no-reply address (`git config user.email` in this repository), and their messages carry no
  session link (`Claude-Session:`). `Co-Authored-By:` lines stay.
- Checkouts are nested: `meshgen/main` is the main checkout and a worktree sits beside it as `meshgen/<topic>`
  (`git worktree add ../<topic>`), with its own build directory.

## Evidence

- A claim about accuracy, order of convergence, speed or memory comes with the measurement: the shapes, the
  mesh sequence, the command that produced it.
- Tests come from theory: exact fields, symmetry, conservation. A comparison between two meshes, or with another
  code, is a diagnostic, reported with each difference explained.
- Mark what a note rests on: measured, read in code, read in a paper, read in an abstract only, or inferred.
- A failed or inconclusive arm keeps its record and its data.
- A change of the code that should change no mesh is shown by `experiments/baseline.sh`, run before and after, and `experiments/same.sh` on the two.

## Docs

- The plan is in `docs/`. It opens with its done-state, and keeps a "Decisions on record" list and an
  append-only Amendments log. A decision is the user's; quote the user's words and date them.
- Each experiment directory has a `REPORT.md`: what was run, the command, the numbers, what they mean.
- Write plainly. Define a term before using it.
- At the end of a session, write `docs/HANDOFF-<topic>.md` and a paste-ready kickoff prompt (Read first, in
  order / Scope / Gate / Rules).

## Code

- The proof of concept's first stage is Python with NumPy and SciPy. The generator proper is C++ on libMesh,
  built on the same libMesh base image as the companion solver.
- The generator writes what the companion solver reads today: QUAD4, QUAD9 and HEX8 in Exodus II. It checks its
  own cells (no inverted or flat cell, each boundary side in one side set).
- One Exodus reader and one writer. Do not add a second.
