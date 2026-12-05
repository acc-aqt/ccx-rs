# 0001. Releases follow epics

Status: accepted (spec #73)

## Context

ccx-rs had no releases, tags or changelog, and its benchmark results went stale between ad hoc reruns. The roadmap (#71) orders the epics but did not connect finishing one to a version, a fresh measurement or a record of what changed. [docs/releases.md](../releases.md) holds the how; this records why it is shaped the way it is, so it is not "simplified" back.

## Decisions

- **One minor release per finished epic, numbered in finish order.** Versions track real progress. Epics without dependencies on each other (A, B, C, F) can ship as soon as they are done instead of waiting for roadmap order. The roadmap sets priority, not version numbers.
- **An epic is done when all its tickets are merged.** Each epic issue's deck count ("only this N") is a keyword-level estimate; the roadmap's counts are cumulative in roadmap order, so they do not describe one epic. Making the estimate a release blocker would hold releases on a guess; the changelog reports the real count next to the estimate, and a shortfall becomes a follow-up ticket.
- **The tag goes on the measured release PR's head commit, not the merge commit.** The perf run takes 1–2 h, and other PRs can merge meanwhile. Tagging the head means the tag contains exactly the measured code. A rebase that pulls in solver changes means measuring again.
- **Performance is compared as ccx-rs/ccx time ratios.** Both solvers are timed in the same session, so the ratio cancels most of the machine and its load. Releases measured on different machines or days stay comparable; absolute times would not.
- **Performance regressions are reported, not blocking.** Some epics legitimately add overhead (the nonlinear core). A regression goes in the changelog and becomes an issue. Accuracy and agreement failures do block: no release misses a benchmark's known answer or disagrees with ccx 2.24.
- **Releases are local only, with no factory workflow.** GitHub runners are shared and noisy, so their timings are not valid. The run happens on an idle machine under `caffeinate`, with a human confirming the machine state and pushing the tag.
- **No binaries and no crates.io for now.** A release is a tag plus a GitHub release with the changelog entry as notes. Publishing artifacts is a separate decision, to be made in a new ADR.
- **Changelog entries are written at release time, never per PR.** The factory opens PRs in parallel; a per-PR changelog would make them conflict. Drafting from the diff of the keyword inventory and notes data between tags is also more accurate than PR titles.

## Consequences

- Each release costs a 1–2 h local perf run (patch releases skip it unless the fix touches solver code).
- 1.0 is left undefined until the maintainer decides what "done" means.
