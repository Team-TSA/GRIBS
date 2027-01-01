# Public release checklist

Checklist for publishing a GRIBS release. The current target is v0.9.0-alpha. The latest release recorded here
is v0.8.0-alpha (tag `v0.8.0-alpha`, commit 5a61b16; the first release after v0.7.0-alpha). The base of
the comparison is the tag of the release before the target (`v0.8.0-alpha`, 5a61b16); the list of intended differences
`docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` belongs to v0.8.0-alpha only. The notes on v0.8.0-alpha below are
the record of that release. Each step that runs tests, changes history or publishes anything
needs the maintainer's explicit approval.

## 1. Decisions recorded before preparation

- [ ] Scope of the release decided (v0.7.0-alpha: A-6 stage 1 (package split, Python
      interface), P5 and A-9, and A-6 stage 2 (opt-in energy mode, marked experimental);
      program file renamed to the v0.7.0-alpha name; `SCHEMA_VERSION` unchanged; G4a still
      a documented known limitation). Scope of v0.8.0-alpha: A-6 stage 2 completed;
      `PROGRAM_VERSION` 0.8.0-alpha; program file renamed to `GRIBS_v0.8.0-alpha.py`;
      `SCHEMA_VERSION` unchanged (0.5.0-alpha).
      The rename unit AUTO-20261218-01 stopped because `git mv` was not permitted for the loop implementer; the rename was done in AUTO-20261218-25 (`git mv` to `GRIBS_v0.8.0-alpha.py`).
      After AUTO-20261218-03 (commit 9cd0aab) the rename was to change only these: `git mv` of the program file, the program file name in `README.md`, the usage text in the program file itself, the first sentence of the [v0.8.0-alpha] section of `CHANGELOG.md`; the comment on line 11 of `tests/test_release_version_consistency.py` was already updated to the v0.8.0-alpha recorded values (0.8.0-alpha / 0.8.0a0 / 0.8.0-alpha) in commit bc7a9ed.
      For v0.8.0-alpha, of section 2, `CITATION.cff` (version 0.8.0-alpha, date-released 2026-12-17) was done and is checked by `tests/test_release_version_consistency.py`; the entry file was renamed to `GRIBS_v0.8.0-alpha.py` and the references that the rename changes were updated (`tests/test_entry_file_references.py`).
      G0 was run after the rename.
- [ ] Release name and title decided.

## 2. Release-preparation changes

- [ ] `PROGRAM_VERSION` updated; `SCHEMA_VERSION` changed only if the
      configuration schema changed (with a migration step). `PROGRAM_VERSION` is written into the golden outputs
      `summary.json`, `summary.txt` and `ballistics.png`, so a version change alters them in every golden case g1 to g8.
      When comparing golden outputs with the previous G0, normalize the version string on both sides first; in the
      v0.8.0-alpha trial run (r900) 24 `ballistics.png` files also differed in bytes, so name the png difference as
      intended only after confirming that it comes from the version text alone.
      Report 759 (runs/r903_auto_auto-20261216-03): changing only the version string alters line 3 of `summary.txt`,
      lines 4 (`program.version`) and 9 (`environment.program_version`) of `summary.json`, and the bytes of
      `ballistics.png` in all 8 cases g1 to g8; restoring only the version note to the previous version makes the png
      byte-identical again. At the time of v0.8.0-alpha, the unit golden comparison normalizer (`runs/r478_v062_release_candidate/tools/normalize_summary.py`)
      replaced only the strings 0.6.0-alpha, 0.6.1-alpha and 0.6.2-alpha, so a bump from 0.7.0-alpha onward reported
      those three lines and the png as unintended differences; judge a version-bump commit by the G0 rule in
      `gribs-a6-validation.md` §3.2 (three accepted kinds of difference, and png byte identity in a run with the version restored).
      Accepting these lines in the unit comparison required a way to pass the version lines to the comparison tool.
      The tracked golden reference outputs are only `results_golden_g1` to `results_golden_g6`; `cases/golden` g7 and g8 have no reference output directory.
      In those six, `summary.txt` line 3, `program.version` and `environment.program_version` of `summary.json` record 0.5.0-alpha (pinned by `tests/test_release_golden_version_lines.py`), which differs from `PROGRAM_VERSION`, so a version-bump commit does not rewrite them and the version-line difference appears in the outputs newly generated at bump time (report 759; report 766, commit a39e229).
      The units AUTO-20261216-17 and AUTO-20261216-20, which raise the version to 0.8.0-alpha, both stopped at the unit golden comparison, which judged the differences in `summary.txt` and `summary.json` of g1 to g8 as "intended differences: none"; naming the version lines (`summary.txt` line 3, `program.version`, `environment.program_version`, report 759 Q1) in the pre-registration did not pass them to the comparison.
      The G0 rule in `gribs-a6-validation.md` §3.2 requires `ballistics.png` to be byte-identical, and in report 759 Q3 the version string is drawn in the figure, so a run with only the version changed gave different png bytes in all of g1 to g8.
      The note written then was that a version-bump commit would not pass the unit verification until the comparison tool accepted a named list of intended differences and the handling of the png was decided, which needed a change on the development-loop harness side (the change made on 2026-12-18 is recorded below).
      The intended differences of the v0.8.0-alpha bump are listed one per row in `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` (columns case, file, line, kind, before, after, source).
      This file was prepared as the input for the harness comparison, for when it accepted a named list of intended differences.
      The rows of g1 to g6 match the lines of the tracked reference outputs character for character, including leading whitespace in `summary.json` (checked by `tests/test_release_intended_diffs_tsv.py`); the rows of g7 and g8 stay inferred because their reference outputs are not tracked.
      `tools/g0_intended_diffs_check.py --tsv <list> --base <dir> --new <dir> [--cases g1,g2]` compares the golden outputs of base and new against the list and returns exit code 1 for a difference that is not in the list or a listed difference that did not occur (0 when all match); when `--cases` is not given, a case whose `results_golden_gN` exists in neither base nor new (g7, g8) is printed as SKIP and is not counted in the exit code.
      The note written after the stops of AUTO-20261216-17 and -20 was that the golden comparison of a version-bump unit had to be made with this tool or a comparison tool that makes the same judgement.
      The G0 of AUTO-20261218-26 stopped at the golden comparison of g1 to g8 with violations=24 (3 rows each: `ballistics.png`, `summary.json`, `summary.txt`); report 797 (AUTO-20261218-27) shows that after normalizing the version string, no difference between v0.7.0-alpha (7854d6d) and main is left outside the version-only differences of report 759, so Q2 assigned 0 commits (the 5 trees tried in round 0, 71e226d, 48bc9a7, 573d3bc, 1b36fda and 183f582, gave 0 differing cases against the base).
      AUTO-20261218-28 therefore ended without a commit: `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv` is already on main (commits 8053dc7 and 0a8c9d0) and was not rebuilt.
      For the v0.8.0-alpha G0 rerun, the base to compare against was the commit 7854d6d of the `v0.7.0-alpha` tag.
      The note for that rerun was to normalize the version strings `0.7.0-alpha` and `0.8.0-alpha` on both sides, and to check `ballistics.png` by the figure rule of `gribs-a6-validation.md` §3.2 (byte-identical in a run with only the figure version set back); basis: report 797 Q1.
      The G0 of AUTO-20261218-31 also stopped: `out/golden_compare.txt` of its G0 golden comparison showed violations=24 (g1 to g8 x `ballistics.png`, `summary.json`, `summary.txt`), with "intended differences: none" on every row, while the G0 table and `gate_result.json` gave an empty violations list (pass), which did not match the comparison result.
      In report 797 (run r942) Q1, after normalizing both version strings `0.7.0-alpha` and `0.8.0-alpha` and the run directory, the summary differences were 0, and `ballistics.png` was byte-identical once the figure version was set back.
      The harness was changed on 2026-12-18 for the three points that were open before the next G0: (1) when the version differs from the previous tag, the harness compares byte by byte the golden outputs of the new tree with only the new version string set back to the previous version (version_bump, including `ballistics.png`) against the base, the previous tag (for v0.8.0-alpha: v0.7.0-alpha, 7854d6d), instead of checking against `docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv`; the TSV stays as a record; (2) the golden rows of the G0 table now carry the violations=N of the comparison tool, so the table and the comparison result match; (3) keeping the golden outputs of the base (7854d6d) as run evidence was not implemented and was left open at that date.
      Basis: report 797 (run r942) Q1, where with the version set back `ballistics.png` was byte-identical and the normalized summary differences were 0.
      The third G0 (AUTO-20261218-36, report 805, run r951) compared the golden outputs of new (version set back) and base (7854d6d) with violations=0; the comparison as is (without the set-back) gave violations=24 and is kept as a record only.
      The decision was approve; the tag `v0.8.0-alpha` points to 5a61b16 and the GitHub Release has been created.
      The G0 record is `docs/G0/G0_APPROVAL_5a61b16_2026-12-19.txt`.
- [ ] Program file renamed to `GRIBS_v<version>.py`; hard-coded references in
      tests and tools updated; historical text ("since v…") left unchanged.
- [ ] README: current release, file names, schema example, validation status,
      known limitations and supported Python versions are current.
- [ ] CHANGELOG: release section with date; earlier release sections unchanged.
- [ ] CITATION.cff: `version` and `date-released`.
- [ ] Golden inputs, golden values, recorded golden outputs and `verification/`
      are not changed by the preparation.

## 3. Verification of the release revision

- [ ] G0 reproduction on the exact release revision, outside the working
      checkout (export without `.git`): environment record, tracked tests,
      golden cases through the CLI, output comparison with the previous G0
      record (expected differences limited to the version strings and the
      figure), G1 probes. The maintainer decides the G0 approval.
- [ ] Python versions: the GitHub CI runs `--selftest` and `pytest -q` on
      Python 3.11, 3.12 and 3.13; Python 3.14 is checked locally (not in the
      CI matrix). Record skipped tests (for example ACL tests without
      `setfacl`) and the installed `cea` version for each run.
- [ ] Push the release branch and confirm that the GitHub CI passes on it before merging (golden residual metrics are checked against the verification thresholds; physical metrics against the frozen values).
- [ ] Long-running or stalled integrations: confirm that the integration safety limits (2,000,000 RHS evaluations, 300 s wall time, 10,000 table-limit restarts; exit 4 with E_INTEGRATION_BUDGET_EXCEEDED) are documented and not reached by the golden and example cases.
- [ ] Results from Python or dependency versions other than the G0 environment
      are reported as CI or reference results, not as G0 evidence.

## 4. Repository content and history

- [ ] Only tracked files are published: confirm with `git ls-files` that no
      unrelated working files are tracked.
- [ ] Review the Git history to be published for secrets and restricted
      material.
- [ ] Author information: confirm the author names and e-mail addresses that
      will be published
      (`git log --format='%an <%ae> | %cn <%ce>' main..HEAD | sort | uniq -c`).
      History is not rewritten for this.
- [ ] The internal technical manual and internal work records stay outside
      the public repository.
- [ ] Copyright ownership and the MIT License are confirmed.
- [ ] Default values are clearly identified as examples.

## 5. Backup, merge, tag and release

- [ ] Bundle of all local refs updated and verified by restoring it; external
      backup updated.
- [ ] Merge into `main` by fast-forward or an ordinary merge commit only (no
      squash, no rebase), so that the commit IDs referenced by the approval
      records stay reachable.
- [ ] CI passes on `main`.
- [ ] Annotated (or signed) tag `v<version>` on the G0-approved release
      commit.
- [ ] GitHub Release with the title and the release notes, stating the
      validation status and known limitations (physical validity not
      established; G4a not passed; G4b / G5 not complete; features not
      included).
- [ ] Recheck the public pages while signed out of GitHub.

## 6. Repository settings (once)

- [ ] Branch protection for `main` with required checks.
- [ ] Dependabot alerts, secret scanning, push protection and private
      vulnerability reporting where available.
