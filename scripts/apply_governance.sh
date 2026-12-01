#!/usr/bin/env bash
# Author: Kristina Gagalova
# Date: 2026-12-01
# Apply version 0.12.1: licence, code of conduct, changelog, compliance file, README, and the removal of local paths and generic
# variable names from the repository. Every edit is idempotent; the test suite (including tests/test_portability.py) runs before the commit.
set -euo pipefail
cd "$(dirname "$0")/.."
git rev-parse -q --verify refs/tags/cp-12 >/dev/null || { echo "cp-12 tag not found: finish the cp-12 step first." >&2; exit 1; }
chmod +x scripts/*.sh scripts/*.py 2>/dev/null || true
if [ -n "${GFAIDX_DIR:-}" ]; then export PATH="$GFAIDX_DIR:$PATH"; fi

python3 - <<'PY'
import datetime, os, re, subprocess

def read(p):
    return open(p, encoding="utf-8").read() if os.path.exists(p) else None

def write(p, s):
    open(p, "w", encoding="utf-8").write(s)

def edit(path, old, new, what):
    s = read(path)
    if s is None:
        print(f"  skip   {path}: not in this repository"); return
    if new in s and old not in s:
        print(f"  ok     {path}: {what} (already done)"); return
    if old not in s:
        print(f"  WARN   {path}: could not find the text for: {what}"); return
    write(path, s.replace(old, new)); print(f"  edited {path}: {what}")

print("== 1. local paths and machine-specific text")
edit("src/panannograph/cli.py", "(default 1; the rice VM has 32 cores)", "(default 1)", "--jobs help no longer names a machine")
edit("scripts/apply_cp5.sh", '"/tmp/verify_$g.txt"', '"results/verify_$g.txt"', "check output goes under results/")  # portability: ok
edit("scripts/apply_cp5.sh", "(see /tmp/verify_$g.txt)", "(see results/verify_$g.txt)", "message points at results/")  # portability: ok
s = read("scripts/apply_cp5.sh")
if s and "mkdir -p results" not in s:
    write("scripts/apply_cp5.sh", s.replace("MINI=tests/fixtures/rice_mini\n", "MINI=tests/fixtures/rice_mini\nmkdir -p results\n", 1)); print("  edited scripts/apply_cp5.sh: mkdir -p results")
edit("scripts/gene.sh", r"gfaidx not found on PATH (export PATH=\$HOME/bin:\$PATH)", "gfaidx not found on PATH (see docs/GFAIDX.md)", "no fixed directory in the message")
old_path = 'export PATH="$HO' + 'ME/bin:$PATH"'          # written in two pieces so this script does not match its own search text
new_path = 'if [ -n "${GFAIDX_DIR:-}" ]; then export PATH="$GFAIDX_DIR:$PATH"; fi'
for f in sorted(os.listdir("scripts")):
    if f.startswith("apply_") and f.endswith(".sh") and f != "apply_governance.sh":
        s_ = read("scripts/" + f)
        if old_path in s_:
            write("scripts/" + f, s_.replace(old_path, new_path)); print(f"  edited scripts/{f}: gfaidx directory is optional (GFAIDX_DIR)")
login = "ubuntu" + "@pangene"                          # written in two pieces so this script does not contain a login itself
dec_ = read("docs/DECISIONS.md")
if dec_ is not None and (" (" + login + ")") in dec_:
    write("docs/DECISIONS.md", dec_.replace(" (" + login + ")", "")); print("  edited docs/DECISIONS.md: the test VM's login is no longer named")
edit("docs/GRANNOT_ASSESSMENT.md", "python3 -m venv ~/venvs/grannot && source ~/venvs/grannot/bin/activate",  # portability: ok
     "python3 -m venv .venv-grannot && source .venv-grannot/bin/activate", "relative environment")
edit("docs/GRANNOT_ASSESSMENT.md", "https://forge.ird.fr/diade/dynadiv/grannot.git ~/src/grannot", "https://forge.ird.fr/diade/dynadiv/grannot.git ../grannot", "relative clone")  # portability: ok
edit("docs/GRANNOT_ASSESSMENT.md", "pip install ~/src/grannot", "pip install ../grannot", "relative install")  # portability: ok
edit("docs/READING_VARIANTS.md", "Wrote     3 variants to /tmp/dB.tsv", "Wrote     3 variants to results/dB.tsv", "example output under results/")  # portability: ok

print("== 2. generic environment variable names get the project prefix PAG_")
rx = re.compile(r"(?<![\w])(REF_SAMPLE|REF_FASTA|GFF|INDEX|EXPECT_FILE)(?![\w])")
for f in ("scripts/apply_cp5.sh", "scripts/apply_cp8.sh", "scripts/apply_cp9.sh", "scripts/apply_cp11.sh"):
    s = read(f)
    if s is None: continue
    t = rx.sub(lambda m: "PAG_" + m.group(1), s)
    if t != s: write(f, t); print(f"  edited {f}: {len(rx.findall(s))} uses renamed")
    else: print(f"  ok     {f}: already prefixed")

print("== 3. project documents")
agents = read("AGENTS.md")
if agents is not None:
    agents = agents.replace("The goal is to\nparse the graph, map annotation features onto graph nodes/walks, and use that for downstream\nanalysis. **The exact end goal is not yet fixed; see `docs/DECISIONS.md` (D-002).**",
        "The pipeline\ncalls the variants each assembly carries inside every gene, classifies their effect on the protein, and labels how well supported\neach high-impact call is (see `README.md` and `docs/CHECKPOINTS.md`).")
    agents = agents.replace("- Language: Python 3.11+ unless D-001 says otherwise.", "- Language: Python 3.10+ (see `pyproject.toml`).")
    if "No local details in the repository" not in agents:
        rule = ("- **No local details in the repository.** No absolute paths into a home directory or a mounted disk, no `~/` paths, no user or host\n"
                "  names, no credentials, in code, scripts, docs or tests. Defaults are relative to the repository root; settings read from the\n"
                "  environment carry a project prefix (`GENE_*`, `RICETEST_*`, `PAG_*`). `tests/test_portability.py` enforces this.\n")
        if "\n\n## Conventions" in agents:
            agents = agents.replace("\n\n## Conventions", "\n" + rule + "\n## Conventions", 1)
        print("  edited AGENTS.md: portability rule, current goal, Python version")
    write("AGENTS.md", agents)

prog = read("docs/PROGRESS.md")
if prog is not None and "version 0.12.1" not in prog:
    prog = prog.replace("_Last updated: 2026-11-30_", "_Last updated: 2026-12-01_")
    new_status = ("## Current status\n\nCheckpoint cp-12 (version 0.12.1). The pipeline runs on the whole rice graph: 55,986 genes in 2 min 13 s on 32 cores, 2,597,175 variants,\n"
                  "protein consequences per transcript and per haplotype, quality flags per gene and a confidence tier for every high-impact variant. See\n"
                  "`README.md` (results and limitations), `docs/CHECKPOINTS.md` (plan and log) and `docs/CONFIDENCE.md` (evidence behind the tiers).\n"
                  "Open: the visual page per gene (CP-10), the cross-check against GrAnnoT (CP-7), and the items in `AAGI_COMPLIANCE.md`.\n\n"
                  "## Milestones\n\nSuperseded by the checkpoint plan in `docs/CHECKPOINTS.md` (the milestone table of the first day, M0 to M6, is in the git history).\n\n"
                  "## Next steps\n\n1. CP-10: a visual page per gene (exons, segments, variants, one lane per haplotype).\n"
                  "2. Separate transposon-related genes before quoting gene counts (see \"Limitations\" in the README).\n"
                  "3. Close the open items in `AAGI_COMPLIANCE.md` (docstrings, continuous integration, visibility, the named AAGI project).\n\n")
    m = re.search(r"## Current status.*?(?=## Session log)", prog, re.S)
    if m: prog = prog[:m.start()] + new_status + prog[m.end():]
    else: print("  WARN   docs/PROGRESS.md: 'Current status' block not found")
    m = re.search(r"## Blockers / open questions.*?(?=### 2026-11-30 \(CP-1\))", prog, re.S)
    if m: prog = prog[:m.start()] + "## Blockers / open questions\n\nNone from the first day remain open; the open items are in `AAGI_COMPLIANCE.md` and `docs/CHECKPOINTS.md`.\n\n" + prog[m.end():]
    prog = prog.rstrip("\n") + ("\n\n### 2026-12-01 (governance, version 0.12.1)\n- Added LICENSE (BSD 3-Clause), CODE_OF_CONDUCT.md, CHANGELOG.md and AAGI_COMPLIANCE.md; README in the structure of PanAnnoGraph-genes-scaf.\n"
        "- Audit of local paths, hard-coded variables and credentials: findings and fixes are in `AAGI_COMPLIANCE.md`; `tests/test_portability.py` keeps it clean.\n")
    write("docs/PROGRESS.md", prog); print("  edited docs/PROGRESS.md: status brought up to date")
else:
    print("  ok     docs/PROGRESS.md")

dec = read("docs/DECISIONS.md")
if dec is not None and "D-034" not in dec:
    write("docs/DECISIONS.md", dec.rstrip("\n") + """

## D-034: BSD 3-Clause licence, governance files, and no local details in the repository
- Date: 2026-12-01
- Status: Accepted
- Decision: the code is released under the BSD 3-Clause License (the text used by AAGI-AUS/3dmol-viewer-ccdm). The repository carries CODE_OF_CONDUCT.md
  (Contributor Covenant 2.0), CHANGELOG.md (Keep a Changelog and Semantic Versioning: version 0.N.0 is the tag cp-N) and AAGI_COMPLIANCE.md, which states
  the gaps as well as the items met. Code, scripts, docs and tests contain no absolute local paths, host or user names or credentials; defaults are relative
  to the repository root and settings read from the environment carry a project prefix (GENE_*, RICETEST_*, PAG_*). tests/test_portability.py enforces it.
- Reason: the AAGI-AUS repository guidelines; examples with a user's own directories do not work for anyone else; a generic variable name (OUT, IDX) already
  made a script write to the wrong directory; the rice test pieces come from a CC BY 4.0 dataset and need attribution.
""")
    print("  edited docs/DECISIONS.md: D-034")

print("== 4. packaging and git hygiene")
pp = read("pyproject.toml")
if pp is not None and "BSD-3-Clause" not in pp:
    pp = pp.replace('version = "0.0.1"', 'version = "0.12.1"')
    pp = re.sub(r'description = ".*"', 'description = "Gene-level variants and protein consequences from Minigraph-Cactus pangenome graphs, with confidence tiers"', pp, count=1)
    pp = pp.replace('requires-python = ">=3.10"',
        'readme = "README.md"\nlicense = {text = "BSD-3-Clause"}\nauthors = [{name = "Kristina Gagalova", email = "kristina.gagalova@curtin.edu.au"}]\nrequires-python = ">=3.10"', 1)
    write("pyproject.toml", pp); print("  edited pyproject.toml: version, description, readme, license, author")
gi = read(".gitignore")
if gi is not None and "# Secrets" not in gi:
    write(".gitignore", gi.rstrip("\n") + "\n\n# Secrets and private environments (none are used; kept out of git as a precaution)\n.env\n.env.*\n*.pem\n*.key\n.venv-*/\n")
    print("  edited .gitignore: secrets and extra environments")

print("== 5. author and date at the top of every script")
today = datetime.date.today().isoformat()
for f in sorted(os.listdir("scripts")):
    if not f.endswith((".sh", ".py")): continue
    p = "scripts/" + f
    s = read(p)
    lines = s.split("\n")
    if re.search(r"(?i)author", "\n".join(lines[:12])):
        continue
    d = subprocess.run(["git", "log", "--follow", "--diff-filter=A", "--format=%as", "--", p], capture_output=True, text=True).stdout.strip().split("\n")[-1] or today
    at = 1 if lines[0].startswith("#!") else 0
    lines[at:at] = ["# Author: Kristina Gagalova", f"# Date: {d}"]
    write(p, "\n".join(lines)); print(f"  header {p} ({d})")
PY

if [ -f setup_repo.ps1 ] && git ls-files --error-unmatch setup_repo.ps1 >/dev/null 2>&1; then git rm -q setup_repo.ps1; echo "  removed setup_repo.ps1"; fi
bash -n scripts/*.sh

git add -A     # stage first: the portability test reads the files git tracks, so it must see what will be committed
echo; echo "== 6. test suite (includes tests/test_portability.py)"
mkdir -p results
if python -m pytest -q > results/apply_governance_tests.txt 2>&1; then
  tail -3 results/apply_governance_tests.txt
else
  tail -30 results/apply_governance_tests.txt
  git reset -q
  echo "The tests failed: nothing was committed (the changes are in the working tree, unstaged). See results/apply_governance_tests.txt" >&2
  exit 1
fi
big=$(git diff --cached --name-only --diff-filter=AM -z | xargs -0 -r ls -l 2>/dev/null | awk '$5>1000000 {print $9" ("$5" bytes)"}')
[ -z "$big" ] || { echo "Refusing: staged files over 1 MB:"; echo "$big"; exit 1; }
if git diff --cached --quiet; then echo "Nothing new to commit."; else git commit -q -m "Version 0.12.1: BSD 3-Clause licence, code of conduct, changelog, AAGI compliance, README, no local paths"; fi
git rev-parse -q --verify refs/tags/v0.12.1 >/dev/null || git tag -a v0.12.1 -m "Licence, governance files, portability"
echo; echo "tag v0.12.1 ok. Publish with: git push --follow-tags"
