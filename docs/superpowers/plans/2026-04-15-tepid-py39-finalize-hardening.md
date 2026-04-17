# TEPID Python 3.9 Finalization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Finalize the existing Python 3.9 modernization work for TEPID without changing core TE discovery/refinement algorithms, while improving packaging consistency, script safety, CI/CD coverage, and end-to-end verification.

**Architecture:** Build on top of `integration/phase2-hardening` rather than restarting from `master`. Keep `tepid/tepid.py` algorithm thresholds and decision logic stable, focus changes on packaging, shell/Python helper scripts, tests, and workflows, and only touch core code if required by failing verification.

**Tech Stack:** Python 3.9+ packaging with setuptools/versioneer, NumPy 2.0.x, pybedtools, pysam, pytest, GitHub Actions, shell utilities.

---

### Task 1: Lock Plan And Baseline

**Files:**
- Create: `docs/superpowers/plans/2026-04-15-tepid-py39-finalize-hardening.md`
- Modify: none
- Test: baseline repo state only

- [ ] **Step 1: Verify execution branch and worktree**

Run: `git branch --show-current && git status --short --branch`
Expected: branch is `feature/py39-finalize-hardening`; worktree is clean except known planning files in the source checkout.

- [ ] **Step 2: Verify baseline tests in the isolated worktree**

Run: `python3 -m pytest tests -q`
Expected: current baseline passes before any edits.

- [ ] **Step 3: Record Python runtime availability**

Run: `python3 --version`
Expected: local interpreter is recorded; if `python3.9` is unavailable locally, rely on CI matrix for Python 3.9 proof.


### Task 2: Dependency, Packaging, And Docs Consistency

**Files:**
- Modify: `setup.py`
- Modify: `requirements.txt`
- Modify: `constraints/py39.txt`
- Modify: `constraints/py312.txt`
- Modify: `README.md`
- Optional Create: `pyproject.toml`
- Optional Create: `.github/dependabot.yml`
- Test: `tests/cli_test.py`

- [ ] **Step 1: Re-read current dependency declarations and note mismatches**

Run: `python3 -m pytest tests/cli_test.py -q`
Expected: current CLI tests still pass before packaging edits.

- [ ] **Step 2: Keep NumPy pinned to the newest Python 3.9-compatible line**

Update packaging metadata so all runtime declarations continue to agree on `numpy>=2.0.2,<2.1`.

- [ ] **Step 3: Resolve pandas as a gated decision**

Only add `pandas>=2.3.3,<3.0` if one of the following becomes true during verification:
`tepid` imports pandas directly, installed package execution fails without pandas, or a retained supported workflow demonstrably requires pandas.

- [ ] **Step 4: Keep docs aligned with actual supported install path**

Ensure `README.md` documents editable install, pytest invocation, CI/release expectations, Python version support, and required external tools consistently with the package metadata.

- [ ] **Step 5: Decide whether `pyproject.toml` is necessary**

If adding `pyproject.toml`, keep it minimal and compatible with setuptools + versioneer. Do not migrate build backend or package layout.

- [ ] **Step 6: Run packaging-focused regression checks**

Run: `python3 -m pytest tests/cli_test.py -q`
Expected: packaging/doc edits do not break CLI behavior tests.

- [ ] **Step 7: Commit the packaging/docs task**

Run: `git add setup.py requirements.txt constraints README.md pyproject.toml .github/dependabot.yml && git commit -m "build: align packaging and docs for py39 finalization"`
Expected: commit succeeds with only task-related files.


### Task 3: Helper Script Safety And Robustness

**Files:**
- Modify: `Scripts/merge_insertions.py`
- Modify: `Scripts/merge_deletions.py`
- Modify: `Scripts/flip_deletions.py`
- Modify: `Scripts/genotype.py`
- Modify: `Scripts/tepid-map`
- Modify: `Scripts/tepid-map-se`
- Test: `tests/scripts_test.py`
- Test: `tests/cli_test.py`

- [ ] **Step 1: Write or extend regression coverage before changing behavior-adjacent helpers**

Focus new tests on:
- preserving `_poly_te.bed` output for `merge_insertions.py`
- path-safe shell script argument handling where feasible
- any list-filtering fixes in `genotype.py`

- [ ] **Step 2: Remove `shell=True` from `Scripts/merge_insertions.py`**

Replace the awk shell pipeline with pure Python file transformation or argument-safe subprocess usage. Preserve output column order and file names exactly.

- [ ] **Step 3: Improve shell safety in `tepid-map` and `tepid-map-se`**

Quote variable expansions, avoid parsing filenames with `$(ls ...)`, and preserve CLI options, filenames, and generated outputs.

- [ ] **Step 4: Make small Python helper fixes only when semantics stay stable**

Allowed examples:
- use context managers consistently
- avoid mutating a list while iterating in `genotype.py`
- reduce `os.chdir()` churn if output semantics stay identical

- [ ] **Step 5: Run focused helper-script tests**

Run: `python3 -m pytest tests/scripts_test.py tests/cli_test.py -q`
Expected: helper-script regressions pass.

- [ ] **Step 6: Commit the helper-script task**

Run: `git add Scripts tests && git commit -m "fix: harden helper scripts without changing te logic"`
Expected: commit succeeds with helper/script/test files only.


### Task 4: Tests, CI/CD, And Security Coverage

**Files:**
- Modify: `tests/tepid_test.py`
- Modify: `tests/discover_se_test.py`
- Modify: `tests/refine_test.py`
- Modify: `tests/helpers.py`
- Modify: `.github/workflows/ci.yml`
- Modify: `.github/workflows/release.yml`
- Modify: `.github/scripts/smoke-discover-refine.sh`
- Create: `.github/dependabot.yml`
- Optional Create: `.github/workflows/security.yml`

- [ ] **Step 1: Add missing regression coverage before workflow changes**

Prioritize tests for:
- `--strict` branch execution
- `--mask` actual filtering effect
- external discordant BAM path for paired-end discover
- refine output contents, not just file existence

- [ ] **Step 2: Keep current CI proof points intact**

Preserve:
- editable install matrix
- `compileall`
- pytest suite
- wheel install smoke
- sdist install smoke

- [ ] **Step 3: Add minimum security automation**

Required additions:
- `pip-audit` against installed dependencies or constraints
- `shellcheck` for shell scripts in `Scripts/` and `.github/scripts/`
- Dependabot for `pip` and `github-actions`

- [ ] **Step 4: Keep release workflow compatible with current trusted publishing**

Do not remove OIDC publishing or artifact validation. Only tighten safety and verification.

- [ ] **Step 5: Run high-value regression subset locally**

Run: `python3 -m pytest tests/tepid_test.py tests/discover_se_test.py tests/refine_test.py -q`
Expected: core regression additions pass locally.

- [ ] **Step 6: Commit the test/workflow task**

Run: `git add tests .github && git commit -m "test: extend regression and security automation"`
Expected: commit succeeds with tests and workflow files only.


### Task 5: Conditional Core Runtime Fixes

**Files:**
- Modify only if required: `tepid/tepid.py`
- Modify only if required: `Scripts/tepid-discover`
- Modify only if required: `Scripts/tepid-refine`
- Test: whichever regression exposed the issue

- [ ] **Step 1: Only enter this task if a prior task or full verification fails**

Do not proactively refactor `tepid/tepid.py`.

- [ ] **Step 2: Limit fixes to non-behavioral compatibility or robustness issues**

Forbidden changes:
- insertion/deletion thresholds
- coverage window choice
- strict/non-strict formulas
- refine decision criteria
- output filename contracts

- [ ] **Step 3: Add or tighten the regression that demonstrates the failure**

Run the smallest failing test first and keep the change minimal.

- [ ] **Step 4: Re-run the exact failing regression, then nearby coverage**

Expected: failing regression is fixed without broad algorithm changes.

- [ ] **Step 5: Commit only if this task was entered**

Run: `git add tepid Scripts tests && git commit -m "fix: preserve runtime behavior under final hardening"`
Expected: commit exists only if a real runtime fix was necessary.


### Task 6: Unified Verification And Merge

**Files:**
- Modify: none unless verification reveals a real issue
- Merge target: `integration/phase2-hardening`

- [ ] **Step 1: Install editable package in the worktree**

Run: `python3 -m pip install -e '.[dev]'`
Expected: editable install succeeds locally.

- [ ] **Step 2: Run full local regression suite**

Run: `python3 -m compileall tepid Scripts tests && python3 -m pytest tests -q`
Expected: all tests pass.

- [ ] **Step 3: Build artifacts and validate install path**

Run: `python3 -m pip install build && python3 -m build`
Expected: wheel and sdist are created under `dist/`.

- [ ] **Step 4: Run installed-package smoke validation**

Run: `bash .github/scripts/smoke-discover-refine.sh --check-cli-help`
Expected: discover/refine smoke passes with generated outputs present.

- [ ] **Step 5: Make final pandas decision**

If all package installation and smoke validation pass without pandas, keep it out of direct dependencies. If validation proves it is needed, add `pandas>=2.3.3,<3.0` and rerun Task 2 verification.

- [ ] **Step 6: Review commit history and merge back to the integration branch**

Run: `git log --oneline --decorate --max-count=10`
Expected: task commits are clean and scoped.

- [ ] **Step 7: Merge work back into `integration/phase2-hardening` after verification**

Run from the source checkout:
`git merge --no-ff feature/py39-finalize-hardening`
Expected: merge succeeds only after local verification is green.
