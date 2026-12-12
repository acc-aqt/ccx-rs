# Release checklist

How to cut a ccx-rs release. Why it works this way: [ADR 0001](adr/0001-releases-follow-epics.md).

Releases run in a local session, an agent and a human together, on the maintainer's machine. GitHub runners cannot produce valid performance numbers, so there is no factory workflow for releases. Steps marked **Human** are for the human only: the agent stops there and hands over.

## Versions

- **Minor (0.X.0):** one per finished epic of the roadmap (#71), numbered in the order epics finish, not in roadmap order. An epic is finished when all of its tickets are merged. The estimated coverage in its epic issue is not a release blocker.
- **Patch (0.X.Y):** fixes to features already released.
- 1.0 is not defined yet.

## Release blockers

Terms as in [GLOSSARY.md](../GLOSSARY.md).

- **Accuracy and agreement block.** If a series fails accuracy without a waiver, or any deck or benchmark level fails the gate against ccx 2.24, there is no release. `bench/report.py --rerun` stops on a failing accuracy run but not on failing suite decks, so step 2 checks both by hand. Fix a failure in its own PR and start again.
- **Performance does not block.** A regression is reported in the changelog's Performance section and filed as an issue.

## Minor release

1. **Human:** confirm the machine is idle (no other workload) and plugged in.
2. Branch `release-vX.Y.Z` from an up-to-date `main` and re-measure everything (repo root, calculix-bench python):

   ```sh
   python3 bench/report.py --rerun all
   ```

   This builds the release binary, runs the accuracy, suite and perf harnesses (perf takes 1–2 h), rewrites `bench/results/*.csv` including `environment.csv`, and regenerates `bench/REPORT.md`, its section files `bench/REPORT-*.md` and `bench/plots/`. Commit all of them. The perf harness runs under `caffeinate`, but the machine must still be idle.

   Before going on, check both release blockers; either failure blocks the release:
   - accuracy and benchmark agreement: `bench/accuracy.py` printed no `FAIL` verdict (on one it exits non-zero and `report.py` stops);
   - suite agreement: `bench/results/suite.csv` has no row whose `status` is other than `pass` (`fail` means the gate ratio is above 1, `error` means ccx-rs exited non-zero).
3. Draft the release:
   - Add an entry at the top of `CHANGELOG.md` (format below).
   - Bump `version` in `Cargo.toml` to `X.Y.Z` and run `cargo build --release` so `Cargo.lock` follows.
   - Run `scripts/check.sh`. Its changelog test checks that the newest entry's version matches the crate version and that its Coverage matches coverage, which is also what the README shows. Coverage is checked only once the entry is dated: while it says `unreleased`, epic tickets change it.
   - Open a PR titled `Release vX.Y.Z`.
4. **Human:** review the draft and the numbers. If the PR has to be rebased and the rebase pulls in solver changes (anything under `src/`), go back to step 2: the tag and the numbers must describe the same code.
5. **Human:** tag the PR's head commit (not the merge commit) and publish:

   ```sh
   git tag vX.Y.Z <PR head sha>
   git push origin vX.Y.Z
   gh release create vX.Y.Z --title vX.Y.Z --notes-file <the changelog entry>
   ```

   A release is the tag plus the GitHub release, nothing more: no binaries, no crates.io.
6. Merge the PR. Fill in `vX.Y.Z` in the "Released in" column of #71's table (the first release adds that column). Close the epic with a comment linking the GitHub release.

## Patch release

Same steps, with these differences:

- The changelog heading links the epic whose released feature the patch fixes. Step 6 only merges the PR; the roadmap and the epic stay as they are.
- In step 2, skip the perf harness unless the fix touches solver code: `python3 bench/report.py --rerun accuracy,suite`. The Performance section (`bench/REPORT-performance.md`) then says the numbers are unchanged from the previous release.

## Changelog entry

`CHANGELOG.md` follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Entries are written at release time, never per PR. Every entry has the same heading and sections, in this order:

```markdown
## [X.Y.Z] - YYYY-MM-DD - [Epic: <title>](https://github.com/acc-aqt/ccx-rs/issues/<n>)

### Coverage
<coverage> of <total> CalculiX test decks pass the gate (was <old>; epic estimate: +<n>).

### Performance
ccx-rs/ccx 2.24 (<ccx solver>) wall-time ratio per size, at 1 and 10 threads, and the change since vX.Y.Z.

### Added
### Changed
### Fixed
```

How to draft each section (`vPREV` is the previous release tag):

- **Coverage:** `<coverage>` is coverage as `GLOSSARY.md` defines it: the `in-scope` count of `tests/suite/classification.txt` (which already leaves out excluded decks) minus the decks listed in `tests/suite/expected_failures.txt`. The README's migration-status section shows the same number. It must come first, before " of ": the changelog test reads it there. `<old>` is the previous entry's coverage. `<n>` is the epic's own estimate, the "only this N" from the `**Decks:**` line of the epic issue (not #71's counts, which are cumulative in roadmap order). If `<coverage> - <old>` falls short of it, file a follow-up ticket on the epic.
- **Performance:** for each sweep size and thread count (1, 10), divide the ccx-rs `median_s` by the ccx `median_s` from `bench/results/perf.csv`. Both come from the same session, so ratios stay comparable across machines and loads; absolute times stay in `bench/REPORT-performance.md`. Name the ccx solver next to the ratios, from the `ccx solver` row of `bench/results/environment.csv` (SPOOLES for the calculix-bench ccx): ccx's direct solvers differ a lot in speed, so a ratio without it reads as a claim against all of them. Give each ratio's change since the previous entry. Any ratio that got worse is a regression: say so here and file an issue.
- **Added:** keywords and element types that became Supported or Partial, from `git diff vPREV -- docs/ccx-inventory.toml`.
- **Changed:** behaviour differences from ccx 2.24 that were added or removed, from `git diff vPREV -- docs/ccx-notes.toml`.
- **Fixed:** merged PRs labelled or titled as fixes since `vPREV`, e.g. `gh pr list --state merged --search "merged:>YYYY-MM-DD fix"`.

Keep every section; write "None." under one that is empty.

The 0.1.0 entry is the exception to the heading: it is the first release and folds in epics A, C, D and E, which were all merged before the first tag. Its heading has no epic link (the entry links the four epics in its text), and its Coverage line has no old count or estimate.
