# AAGI Repository Guidelines Compliance

This document records how the PanAnnoGraph repository stands against the [AAGI-AUS Repository Guidelines](https://github.com/AAGI-AUS/Repositories-Guidelines)
and their [compliance checklist](https://github.com/AAGI-AUS/Repositories-Guidelines/blob/main/checklist.md). It was prepared on 2026-12-01 for version 0.12.1
and follows the layout of the compliance file of the sibling repository [AAGI-AUS/3dmol-viewer-ccdm](https://github.com/AAGI-AUS/3dmol-viewer-ccdm).

Legend: ✅ met &nbsp; ⚠️ partly met, with the gap stated &nbsp; ❌ not met &nbsp; 👤 needs a decision or an action by the maintainer on GitHub (it cannot be done from a file).

## Compliance Status: ⚠️ Essential files complete; open items listed below

### Essential Requirements

| Requirement | Status | File / Location |
|---|---|---|
| Repository name and description | ⚠️ | Name `PanAnnoGraph` (the earlier gene presence/absence pipeline is `PanAnnoGraph-genes-scaf`). The description in `pyproject.toml` is current; the GitHub "About" text is 👤. |
| LICENSE file | ✅ | `LICENSE` (BSD 3-Clause, Copyright (c) 2026 Kristina Gagalova; the same text as the sibling repository) |
| README.md | ✅ | `README.md`: description, installation, input files, usage, results, validation, limitations, contributing, license, citation, authors |

### README content (checklist section "Create an Informative README.md")

| Item | Status | Where |
|---|---|---|
| Description of the software and the AAGI project it is linked to | ⚠️ | The software is described; **the AAGI/GRDC project is not named** (the project is not stated anywhere in the repository). 👤 |
| Install instructions, including dependencies | ✅ | "Installation": Python >= 3.10 (standard library only), gfaidx (external program), how to get the rice data |
| Usage examples | ✅ | "Usage": index, every gene, one gene, tiers, a small graph; the commands were run on the rice graph. The clone-and-install path from a clean machine was not run end to end. |
| Licence | ✅ | "License" section and `LICENSE` |
| Contribution instructions | ✅ | "Contributing" section (there is no separate `CONTRIBUTING.md`, see below) |
| Citation and acknowledgement | ✅ | "Citation": GrAnnoT paper, the rice dataset, gfaidx, Minigraph-Cactus |
| Badges (optional) | ❌ | None |

### Licensing and sharing

| Item | Status | Details |
|---|---|---|
| Licence chosen with collaborators / the GRDC manager | 👤 | BSD 3-Clause was chosen to match the sibling repository. The checklist names MIT or GPLv3 as examples ("a licence such as"). Confirm with the collaborators. |
| Compatible with bundled dependencies | ✅ | No third-party Python code is bundled (`dependencies = []`). gfaidx (MIT) is used as an external program, not bundled. GrAnnoT (GPLv3) is used only as a reference: none of its code is in this repository. |
| Third-party data | ✅ | Two small rice test pieces in `tests/fixtures/rice_mini/` are cut from the GrAnnoT dataset (CC BY 4.0). Attribution: `tests/fixtures/rice_mini/NOTICE.md`. The terms of the dataset's own upstream sources (the Rice Genome Annotation Project annotation, the 12 genomes from Zhou et al. 2020) were **not** checked. |
| Third-party text | ✅ | `CODE_OF_CONDUCT.md` is the Contributor Covenant 2.0 (CC BY 4.0), attributed in the file. The logo is the author's own, reused from `PanAnnoGraph-genes-scaf`. |

### Optional files

| File | Status | Note |
|---|---|---|
| `.gitignore` | ✅ | Data, results, environments, and, as a precaution, `.env` and key files |
| `CONTRIBUTING.md` | ⚠️ | Not added; the README "Contributing" section covers the same ground |
| `CODE_OF_CONDUCT.md` | ✅ | Contributor Covenant 2.0, with a contact for reports (the sibling repository's copy has none) |
| `SECURITY.md` | ❌ | Not added. The tool is run locally, has no server and holds no credentials; a short policy could still be added. |
| `CHANGELOG.md` | ✅ | Keep a Changelog format, Semantic Versioning; every tagged checkpoint has an entry |
| `AUTHORS.md`, `INSTALL.md` | ❌ | Not added; authors and installation are in the README |

### Branches

| Item | Status | Details |
|---|---|---|
| `main` branch | ✅ | The only branch; checkpoints are tags (`cp-N`) and releases are tags (`vX.Y.Z`) |
| Branch protection, `dev` branch | 👤 | Not configured from a file |

### Ongoing compliance

| Item | Status | Details |
|---|---|---|
| Repository public | 👤 | Created private. The checklist asks for public unless access must be limited. |
| Title and description accurate | ✅ | Updated in `pyproject.toml` and the README |
| README information current; install and usage examples work | ⚠️ | Current at cp-12. Examples were run on the rice VM; not re-run on a fresh machine. |
| Disciplined versioning | ✅ | `0.N.0` is the tag `cp-N`; patch versions between checkpoints; `version` in `pyproject.toml`; entries in `CHANGELOG.md` |
| Open issues resolved, discussed or assigned | 👤 | Not checked |
| Contributors with elevated permissions still needed | 👤 | Not checked |
| Repository size, large files | ✅ | About 0.5 MB in 91 files; the largest file is `src/panannograph/cli.py` (about 34 KB); nothing near the 50 MB flag |
| Superfluous files | ✅ | `setup_repo.ps1`, a one-time scaffold script, was removed |
| Sensitive information (personal data, credentials, keys) | ✅ | The current tree was scanned: none found. An automated test now guards this (see below). The git history was **not** scanned. |

### Documentation standards (software)

| Standard | Status | Details |
|---|---|---|
| Scripts begin with a description, author and date | ✅ | Every file in `scripts/` has all three at the top. The author is the project lead (as in the sibling repository's `AUTHORS.md`); dates come from the first commit of each file. |
| Longer scripts (100 lines or more) commented | ⚠️ | Header descriptions and section comments are present; inline commenting was not measured. |
| Functions, classes and modules documented | ⚠️ | 13 of 14 modules have a docstring. **Only 43 of 131 public functions, methods and classes have one (33%).** The behaviour is documented in `docs/` (how to read each output, decision log, checkpoint plan), but not function by function. |
| Automated documentation generation | ❌ | None |
| Testing framework | ✅ | pytest; the test count is in the README. Includes a toy graph with hand-labelled truth, random graphs and chromosomes compared with independent re-computations, and a portability test. |
| Continuous integration | ❌ | None; tests are run by hand (`python -m pytest -q`) and by the checkpoint scripts. |
| Ancillary documentation for contributors | ✅ | `docs/` (decisions `D-001` onwards, checkpoint plan, notes on each output) and `AGENTS.md` |
| Datasets documented | ✅ | `data/README.md`, `docs/DATA_SOURCES.md`, `tests/fixtures/*/README.md`, `NOTICE.md` |

## Audit: local paths, hard-coded variables and credentials (2026-12-01)

Every tracked text file of the cp-12 tree was scanned (first by hand on a reconstruction of it, then by the automated test on the repository itself) for absolute paths into home directories or mounted disks, fixed files in the shared
temporary directory, Windows drive paths, `~/` paths, logins on hosts, e-mail addresses, IP addresses, secret-like words and project-specific
constants. `tests/test_portability.py` repeats the scan on every test run and fails if one of the first six kinds reappears.

**Found and fixed**

| Where | Finding | Fix |
|---|---|---|
| `setup_repo.ps1` | A path on a Windows machine in its header; a fixed repository name | File removed (one-time scaffold) |
| `docs/DECISIONS.md` | A decision entry named the login and host name of the test VM (found by `tests/test_portability.py` on the real repository, not by the first manual scan, which had read a reconstruction of it) | Login removed; the sentence is kept |
| `docs/GFAIDX.md` | Install and index examples used the author's home directory and a data disk of the VM | Generic placeholders (`$HOME/.local/bin`, `GFAIDX_TMP`) |
| `docs/GRANNOT_ASSESSMENT.md` | Environment and clone paths under the home directory | Relative paths |
| `docs/READING_VARIANTS.md` | An output example in the shared temporary directory | `results/` |
| `scripts/apply_cp5.sh` | Check output written to the shared temporary directory, under names that could collide | `results/verify_<gene>.txt` |
| `scripts/apply_cp11.sh`, `apply_cp11e.sh`, `apply_cp11f.sh`, `gene.sh` | A fixed directory put on `PATH` | Optional `GFAIDX_DIR`; gfaidx is otherwise expected on `PATH` |
| `README.md` (draft) | A cluster scratch directory in an example | Placeholder |
| `src/panannograph/cli.py` | The `--jobs` help named a machine | Removed |
| `scripts/rice_test.sh`, `apply_cp5.sh`, `apply_cp8.sh`, `apply_cp9.sh`, `apply_cp11.sh` | Overridable settings with generic names (`OUT`, `GFA`, `SAMPLE`, `INDEX`, ...) that can collide with a user's own variables; this caused a wrong-directory bug in `gene.sh` earlier | Project prefixes: `RICETEST_*`, `PAG_*` (`gene.sh` already used `GENE_*`) |
| `docs/PROGRESS.md`, `AGENTS.md` | Statements that were no longer true (no code written; goal not fixed; Python 3.11) | Updated |

**Accepted, not changed**

- Defaults that point at the rice dataset files, relative to the repository root and overridable on the command line or through a prefixed
  variable (`data/raw/rice/...`, `data/indexed/...`). The dataset URL and DOI in `data/download_data.py` are defaults with `--base-url` and `--doi`.
- `/dev/shm` as the default place for gfaidx's temporary pieces, used only if it exists and is writable, with `--tmpdir` to change it.
- `127.0.0.1` in the download test (a local mock server).
- The expected variant and protein counts of ten rice genes in `scripts/apply_cp11.sh`: regression values, by design.
- Internal tuning constants in `variants.py` (`MAX_SPLIT`, `SHOW`) and the ranked lists of consequence terms.
- The maintainer's e-mail address in the README and the Code of Conduct (a contact, on purpose).

**Not covered:** the git history (an earlier commit could contain something that was later deleted), and any file that exists only on a machine
I could not read. To check the history yourself: `git log --all -p | grep -n -i -E "password|secret|api[_-]?key|token" | head`.
If anything sensitive is found, the checklist asks you to report it to an AAGI senior software developer immediately.

## Files added or modified (version 0.12.1)

### New files
1. `LICENSE`: BSD 3-Clause
2. `CODE_OF_CONDUCT.md`: Contributor Covenant 2.0, with a contact for reports
3. `CHANGELOG.md`: version history from `0.0.1` (`cp-0`) to `0.12.1`
4. `AAGI_COMPLIANCE.md`: this file
5. `tests/test_portability.py`: guard against local paths, host names and credentials
6. `tests/fixtures/rice_mini/NOTICE.md`: attribution for the test data
7. `img/`: the logo and its folder note (the same files as in `PanAnnoGraph-genes-scaf`)

### Modified files
`README.md` (rewritten), `pyproject.toml`, `.gitignore`, `AGENTS.md`, `docs/PROGRESS.md`, `docs/GFAIDX.md`, `docs/READING_VARIANTS.md`,
`docs/GRANNOT_ASSESSMENT.md`, `docs/DECISIONS.md` (D-034), `src/panannograph/cli.py` (help text only), and the scripts listed above
(settings names, `PATH`, author and date lines).

### Removed
`setup_repo.ps1`

## Open items

For the maintainer (👤):
1. Set the repository's visibility, "About" description and branch protection on GitHub.
2. Name the AAGI/GRDC project in the README, and confirm the licence with the collaborators.
3. Review open issues and collaborator permissions.
4. Check the terms of the upstream data (Rice Genome Annotation Project annotation, Zhou et al. 2020 genomes) if the test pieces are to be redistributed widely.

For the code base:
1. Docstrings for the public functions and classes (33% covered).
2. Continuous integration (a test run on each push; the gfaidx tests need the gfaidx binary).
3. A `SECURITY.md` and a `CONTRIBUTING.md` if the repository is opened to outside contributors.
4. A clean-machine run of the installation instructions.

## Validation

```bash
# the files the checklist asks for are present
test -f LICENSE && test -f README.md && test -f CODE_OF_CONDUCT.md && test -f CHANGELOG.md && echo "files present"

# no local paths, host names or credentials in tracked files
python -m pytest tests/test_portability.py -q

# the licence is the one declared in pyproject.toml
head -1 LICENSE; grep -n "license" pyproject.toml
```

## References

- [AAGI-AUS Repository Guidelines](https://github.com/AAGI-AUS/Repositories-Guidelines) and its [checklist](https://github.com/AAGI-AUS/Repositories-Guidelines/blob/main/checklist.md)
- [Contributor Covenant](https://www.contributor-covenant.org/)
- [Keep a Changelog](https://keepachangelog.com/)
- [Semantic Versioning](https://semver.org/)
