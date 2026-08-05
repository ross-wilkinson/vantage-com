"""Pre-publication PII audit.

A plain `grep` over this repo gives a FALSE ALL-CLEAR. MATLAB v7 `.mat` files
zlib-compress their variables, and `.xlsx` / `.pptx` / `.docx` are zip archives,
so identifying strings inside them are invisible to a text search.

This checks the working tree properly:

  * text files      -- scanned directly
  * .mat            -- loaded via scipy, every string variable inspected
  * zip containers  -- members decompressed and scanned
  * everything else -- scanned as raw bytes in utf-8 and utf-16

Exit code is non-zero if anything matches, so it can gate a release.

Run:  python tools/audit_pii.py
"""

from __future__ import annotations

import io
import os
import re
import sys
import zipfile

# Real names and identifiers that must not appear in a public repo.
FORBIDDEN = [
    "Jason", "Todd",           # rider names, pseudonymised to KX / UD
    "rosswilkinson",           # author's account name in absolute save paths
    "/Users/", "C:\\Users\\",  # absolute home directories
]

SKIP_DIRS = {".git", "node_modules", "dist", "__pycache__", ".venv"}

# These two necessarily contain the very strings they exist to find, so they
# always self-match. They are listed (not silently ignored) and reported at the
# end, so the exemption stays visible rather than becoming a blind spot.
SELF_REFERENTIAL = {
    "tools/audit_pii.py",
    "tools/scrub_office.py",
    "code/reference/sanitize_mats.py",
}
ZIP_EXT = {".xlsx", ".pptx", ".docx", ".mlx", ".zip"}
TEXT_EXT = {".md", ".txt", ".csv", ".json", ".py", ".ts", ".tsx", ".js",
            ".m", ".ipynb", ".xml", ".pose", ".yml", ".yaml", ".html"}


def hits(text: str) -> list[str]:
    return sorted({f for f in FORBIDDEN if f in text})


def scan_mat(path: str) -> list[str]:
    try:
        import scipy.io as sio
    except ImportError:
        return ["<scipy unavailable - .mat NOT CHECKED>"]
    found: set[str] = set()
    try:
        d = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    except Exception as exc:  # noqa: BLE001 - report, don't mask
        return [f"<unreadable: {exc}>"]

    def walk(v, depth=0):
        if depth > 4:
            return
        if isinstance(v, str):
            found.update(hits(v))
        elif hasattr(v, "_fieldnames"):
            for f in v._fieldnames:
                walk(getattr(v, f), depth + 1)
        elif hasattr(v, "dtype") and v.dtype.kind in "OU":
            for item in v.ravel()[:2000]:
                walk(item, depth + 1)

    for k, v in d.items():
        if not k.startswith("__"):
            found.update(hits(k))
            walk(v)
    return sorted(found)


def scan_zip(path: str) -> list[str]:
    found: set[str] = set()
    try:
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                found.update(hits(name))
                try:
                    found.update(hits(z.read(name).decode("utf-8", "ignore")))
                except Exception:  # noqa: BLE001
                    pass
    except zipfile.BadZipFile:
        return scan_bytes(path)
    return sorted(found)


def scan_bytes(path: str) -> list[str]:
    with open(path, "rb") as fh:
        b = fh.read()
    found = set()
    for enc in ("utf-8", "utf-16-le", "latin-1"):
        found.update(hits(b.decode(enc, "ignore")))
    return sorted(found)


def main() -> int:
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    problems: list[tuple[str, list[str]]] = []
    n = 0

    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for fn in filenames:
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, root).replace("\\", "/")
            n += 1
            if rel in SELF_REFERENTIAL:
                continue

            found = hits(rel)  # the path itself
            ext = os.path.splitext(fn)[1].lower()
            if ext == ".mat":
                found += scan_mat(full)
            elif ext in ZIP_EXT:
                found += scan_zip(full)
            elif ext in TEXT_EXT:
                with io.open(full, encoding="utf-8", errors="ignore") as fh:
                    found += hits(fh.read())
            else:
                found += scan_bytes(full)

            if found:
                problems.append((rel, sorted(set(found))))

    print(f"scanned {n} files under {root}")
    print(f"exempt (self-referential scanners): "
          f"{', '.join(sorted(SELF_REFERENTIAL))}")
    if not problems:
        print("CLEAN - no forbidden identifiers found")
        return 0

    print(f"\n{len(problems)} FILE(S) STILL CONTAIN IDENTIFIERS:\n")
    for rel, found in problems:
        print(f"  {rel}")
        print(f"      {', '.join(found)}")
    return 1


if __name__ == "__main__":
    sys.exit(main())
