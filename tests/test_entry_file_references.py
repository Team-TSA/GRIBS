"""Tracked text files that spell the entry file's old name (RELEASE_CHECKLIST.md section 2, rename preparation).

The set of files is recorded so that the rename of the entry file (git mv to the v0.8.0-alpha name) updates every
reference that must change, and so that a new direct reference to the old name is noticed. Behaviour is not changed.
The old name is assembled below so that this file does not contain it."""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OLD_NAME = "GRIBS_v" + "0.7.0-alpha"

# Updated in the rename unit (they refer to the entry file as it is now):
UPDATE_IN_RENAME = {
    "GRIBS_v" + "0.7.0-alpha.py",  # the entry file itself (usage text; the file is renamed by git mv)
    "README.md",                   # run instructions
    "RELEASE_CHECKLIST.md",        # section 2 rename procedure (wording is revised with the rename)
}

# Kept as past records (the old name is the historical fact there):
KEEP_AS_RECORD = {
    "CHANGELOG.md",                                         # past version sections (and the [v0.8.0-alpha] first sentence, updated in the rename)
    "docs/G0/G0_REPRODUCTION_bc310dc_2026-11-20.txt",       # G0 record of 2026-11-20
}

RECORDED = UPDATE_IN_RENAME | KEEP_AS_RECORD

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


def test_tracked_files_with_old_entry_name_match_record():
    assert _files_with_old_name() == RECORDED


def test_record_is_partitioned():
    assert not (UPDATE_IN_RENAME & KEEP_AS_RECORD)
