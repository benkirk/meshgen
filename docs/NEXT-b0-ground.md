# Next: step B0, the ground of the generator

A kickoff prompt, to paste into a new session at the top of a checkout.

```
You are starting stage B of a mesh generator: the generator itself, in C++ on libMesh. This session is step B0, the ground. Stage A,
the proof in Python, is done, and the user gave the final go on 2026-12-26.

Read first, in order:
  1. CLAUDE.md
  2. The newest local hand-off in docs/, if there is one. Hand-offs are not in git and may point at private paths.
  3. docs/PLAN.md: Decisions on record, The end in mind, stage B
  4. experiments/a1-exact-fields/REPORT.md, and python/meshgen/ with its tests

Put any open question of the hand-off to the user first: one at a time, in plain terms, with a recommendation.

Scope:
  - The C++ build on the same libMesh base image as the companion solver, with a test that runs.
  - One Exodus II reader and one writer, in one design, for QUAD4, QUAD9 and HEX8. Lift from the companion solver's helpers only
    what decision 4 lets be published.
  - A general fault check: every corner Jacobian positive; each boundary edge or face in exactly one side set.
  - Tests from theory: write, then read back exactly; a mesh with a known fault of each kind is caught.
  Not in B0: the field, the tracer, the spacing law, sliding. All are wanted in B1 and B2: design nothing here that shuts them out.

Gate: the build and its tests pass from a clean checkout by the commands in the README, and the solver's own reader opens a written
  mesh of an analytic shape. State the bars to the user before building.

Rules: CLAUDE.md's. No solver code comes across. Nothing private enters a commit, and what is staged is scanned before each one. Commit
  and push only when the user asks; one step, one commit; explicit paths. No solver run without the user's go. A failed arm keeps its
  record and its data. End each report by saying who is waiting on whom, and the session with a hand-off and a kickoff.

Start: source etc/config_env.sh, run python -m pytest test/py, then the first open question.
```
