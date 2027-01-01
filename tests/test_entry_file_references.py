"""The entry file's name after the rename (RELEASE_CHECKLIST.md section 2).

The entry file is GRIBS_v<PROGRAM_VERSION>.py. The old name (v0.8.0-alpha) is kept only in past records
(CHANGELOG.md, the v0.8.0-alpha notes of RELEASE_CHECKLIST.md); no other tracked text file spells it. Behaviour is
not changed.
The names are assembled below so that this file does not contain the old name."""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from gribs._version import PROGRAM_VERSION  # noqa: E402

OLD_NAME = "GRIBS_v" + "0.8.0-alpha"
NEW_ENTRY = "GRIBS_v" + "0.9.0-alpha" + ".py"

# Kept as past records (the old name is the historical fact there):
KEEP_AS_RECORD = {
    "CHANGELOG.md",             # the [v0.8.0-alpha] rename sentence
    "RELEASE_CHECKLIST.md",     # the notes on the v0.8.0-alpha release
}
# Lines of RELEASE_CHECKLIST.md that spell the old name, all in the v0.8.0-alpha notes.
CHECKLIST_RECORD_LINES = 3

_SKIP_DIRS = {".git", ".venv", "__pycache__", ".pytest_cache", "node_modules"}


def _tracked_files():
    r = subprocess.run(["git", "-C", str(ROOT), "ls-files", "-z"], capture_output=True, timeout=60)
    if r.returncode == 0 and r.stdout:
        return sorted(p for p in r.stdout.decode("utf-8").split("\0") if p)
    # No git metadata (e.g. an exported copy): every file under the root except tool directories.
    return sorted(p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
                  if p.is_file() and not (set(p.relative_to(ROOT).parts) & _SKIP_DIRS))


def _files_with_old_name():
    found = set()
    for rel in _tracked_files():
        p = ROOT / rel
        if not p.is_file():
            continue
        try:
            text = p.read_bytes().decode("utf-8")
        except UnicodeDecodeError:
            continue
        if OLD_NAME in text:
            found.add(rel)
    return found


def test_old_entry_name_remains_only_in_past_records():
    assert _files_with_old_name() == KEEP_AS_RECORD


def test_old_entry_name_absent_from_live_files():
    found = _files_with_old_name()
    for rel in ["README.md", "CONTRIBUTING.md", NEW_ENTRY]:
        assert rel not in found
    for rel in found:
        assert not rel.startswith(("tests/", "tools/", ".github/")), rel
    checklist = (ROOT / "RELEASE_CHECKLIST.md").read_text(encoding="utf-8").splitlines()
    assert sum(OLD_NAME in line for line in checklist) == CHECKLIST_RECORD_LINES


def test_new_entry_file_exists_and_old_does_not():
    assert (ROOT / NEW_ENTRY).is_file()
    assert not (ROOT / (OLD_NAME + ".py")).exists()


def test_entry_file_name_matches_program_version():
    assert NEW_ENTRY == f"GRIBS_v{PROGRAM_VERSION}.py"
