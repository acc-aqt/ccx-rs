# AGENTS.md

## Agent skills

### Issue tracker

Issues are tracked in GitHub Issues on `acc-aqt/ccx-rs`, via the `gh` CLI. See `docs/agents/issue-tracker.md`.

### Triage labels

Default vocabulary: `needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`. See `docs/agents/triage-labels.md`.

### Domain docs

Single-context: one `GLOSSARY.md` and `docs/adr/` at the repo root. See `docs/agents/domain.md`.

## Lint and format

Run these after every change. CI runs these four commands (`.github/workflows/lint.yml`) and the tests `scripts/check.sh` runs (`.github/workflows/test.yml`).

```sh
cargo fmt --check
cargo clippy --all-targets -- -D warnings
uvx ruff@0.17.6 format --check
uvx ruff@0.17.6 check
```

To fix findings: `cargo fmt`, `uvx ruff@0.17.6 format`, `uvx ruff@0.17.6 check --fix`.

`scripts/check.sh` runs those four plus `cargo test --release` and the bench tests. To run it on every commit: `git config core.hooksPath scripts/git-hooks`.

## Software factory

Labels start agents in GitHub Actions (`.github/workflows/agent-*.yml`). Each workflow runs a Sandcastle script from `.sandcastle/agent-workflows/`; Node is used only for that.

| Label | On | What happens |
| --- | --- | --- |
| `agent:explore` | issue | Investigates the issue, then labels it `agent:implement` or `needs-a-human`. |
| `agent:implement` | issue | Builds the ticket, opens a draft PR and adds `agent:review`. |
| `agent:review` | PR | Reviews the diff, commits fixes, posts a verdict and marks the PR ready. A human merges. |
| `agent:implement-spec` | spec issue | Splits the spec into `agent:queued` tickets and builds them one at a time. |

While a run works, the item carries `agent:in-progress`. A failed run adds `agent:blocked` and comments how to retry: re-add the trigger label. Agents commit through `scripts/git-hooks/pre-commit`. The workflows need the secrets `CLAUDE_CODE_OAUTH_TOKEN` and `FACTORY_PAT`.

## Releases

Each finished epic is a minor release, cut in a local session (not by the factory) following the checklist in `docs/releases.md`. Its steps marked **Human** are for the human only. The reasons are in `docs/adr/0001-releases-follow-epics.md`.
