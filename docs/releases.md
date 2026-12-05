# Release checklist

How to cut a ccx-rs release. Why it works this way: [ADR 0001](adr/0001-releases-follow-epics.md).

Releases run in a local session, an agent and a human together, on the maintainer's machine. GitHub runners cannot produce valid performance numbers, so there is no factory workflow for releases. Steps marked **Human** are for the human only: the agent stops there and hands over.

## Versions

- **Minor (0.X.0):** one per finished epic of the roadmap (#71), numbered in the order epics finish, not in roadmap order. An epic is finished when all of its tickets are merged. Its deck estimate in the roadmap is not a gate.
- **Patch (0.X.Y):** fixes to features already released.
- 1.0 is not defined yet.

## Gates

- **Accuracy blocks.** If the accuracy or test-suite harness fails, there is no release. `bench/report.py --rerun` stops on a failing accuracy run; fix the failure in its own PR and start again.
- **Performance does not block.** A regression is reported in the changelog's Performance section and filed as an issue.

## Minor release

1. **Human:** confirm the machine is idle (no other workload) and plugged in.
2. Branch `release-vX.Y.Z` from an up-to-date `main` and re-measure everything (repo root, calculix-bench python):

   ```sh
   caffeinate -i python3 bench/report.py --rerun all
   ```

   This builds the release binary, runs the accuracy, suite and perf harnesses (perf takes 1–2 h), rewrites `bench/results/*.csv` including `environment.csv`, and regenerates `bench/REPORT.md` and `bench/plots/`. Commit all of them.
3. Draft the release:
   - Add an entry at the top of `CHANGELOG.md` (format below).
   - Bump `version` in `Cargo.toml` to `X.Y.Z` and run `cargo build --release` so `Cargo.lock` follows.
   - Run `scripts/check.sh`. Its changelog test checks that the newest entry's version matches the crate version and that its deck count matches the README.
   - Open a PR titled `Release vX.Y.Z`.
4. **Human:** review the draft and the numbers. If the PR has to be rebased and the rebase pulls in solver changes (anything under `src/`), go back to step 2: the tag and the numbers must describe the same code.
5. **Human:** tag the PR's head commit (not the merge commit) and publish:

   ```sh
   git tag vX.Y.Z <PR head sha>
   git push origin vX.Y.Z
   gh release create vX.Y.Z --title vX.Y.Z --notes-file <the changelog entry>
   ```

   A release is the tag plus the GitHub release, nothing more: no binaries, no crates.io.
6. Merge the PR. Add `vX.Y.Z` to the "Released in" column of #71. Close the epic with a comment linking the GitHub release.

## Patch release

Same steps, with these differences:

- The changelog heading links the epic whose released feature the patch fixes. Step 6 only merges the PR; the roadmap and the epic stay as they are.
- In step 2, skip the perf harness unless the fix touches solver code: `python3 bench/report.py --rerun accuracy,suite`. The Performance section then says the numbers are unchanged from the previous release.

## Changelog entry

`CHANGELOG.md` follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Entries are written at release time, never per PR. Every entry has the same heading and sections, in this order:

```markdown
## [X.Y.Z] - YYYY-MM-DD - [Epic: <title>](https://github.com/acc-aqt/ccx-rs/issues/<n>)

### Coverage
<old> → <new> of <total> CalculiX test decks in scope (roadmap estimate: <estimate>).

### Performance
ccx-rs/ccx wall-time ratio per size, at 1 and 10 threads, and the change since vX.Y.Z.

### Added
### Changed
### Fixed
```

How to draft each section (`vPREV` is the previous release tag):

- **Coverage:** the new count is the in-scope count in the README's migration-status section; the old count is the previous entry's. If the count falls short of the roadmap estimate, file a follow-up ticket on the epic.
- **Performance:** for each sweep size and thread count (1, 10), divide the ccx-rs `median_s` by the ccx `median_s` from `bench/results/perf.csv`. Both come from the same session, so ratios stay comparable across machines and loads; absolute times stay in `bench/REPORT.md`. Give each ratio's change since the previous entry. Any ratio that got worse is a regression: say so here and file an issue.
- **Added:** keywords and element types that became Supported or Partial, from `git diff vPREV -- docs/ccx-inventory.toml`.
- **Changed:** behaviour differences from ccx 2.24 that were added or removed, from `git diff vPREV -- docs/ccx-notes.toml`.
- **Fixed:** merged PRs labelled or titled as fixes since `vPREV`, e.g. `gh pr list --state merged --search "merged:>YYYY-MM-DD fix"`.

Keep every section; write "None." under one that is empty.
