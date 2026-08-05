"""Scrub identifying metadata from Office Open XML files (.xlsx/.pptx/.docx).

These are zip archives, so their contents are invisible to grep. Three places
leak identity and all three are handled here:

  * `docProps/core.xml`  -- dc:creator / cp:lastModifiedBy hold the real author
  * `xl/workbook.xml`    -- x15ac:absPath records the absolute folder the file
                            was last saved from, including the OS username
  * sheet names, shared strings, defined names -- may embed subject names

Run:  python tools/scrub_office.py
"""

from __future__ import annotations

import os
import re
import shutil
import sys
import tempfile
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXTS = {".xlsx", ".pptx", ".docx"}
SKIP_DIRS = {".git", "node_modules", "dist", "__pycache__", ".venv"}

# Applied in order. Full names and usernames first, so the later generic
# first-name substitutions cannot leave a surname stranded ("UD Carver").
REPLACEMENTS = [
    ("Todd Carver", "Redacted"),
    ("tcarver", "redacted"),
    ("rosswilkinson", "redacted"),
    ("Jason", "KX"), ("jason", "kx"),
    ("Todd", "UD"), ("todd", "ud"),
]

# Strips the whole element: the absolute save path is of no use to anyone.
ABSPATH = re.compile(r"<x15ac:absPath[^>]*/>")
CREATOR = re.compile(r"(<dc:creator>)[^<]*(</dc:creator>)")
LASTMOD = re.compile(r"(<cp:lastModifiedBy>)[^<]*(</cp:lastModifiedBy>)")


def scrub_xml(text: str) -> str:
    text = ABSPATH.sub("", text)
    text = CREATOR.sub(r"\1\2", text)
    text = LASTMOD.sub(r"\1\2", text)
    for old, new in REPLACEMENTS:
        text = text.replace(old, new)
    return text


def scrub(path: str) -> int:
    """Rewrite in place. Returns number of members changed."""
    changed = 0
    tmp = tempfile.mktemp(suffix=".zip")
    with zipfile.ZipFile(path) as zin, \
            zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename.endswith((".xml", ".rels")):
                try:
                    text = data.decode("utf-8")
                except UnicodeDecodeError:
                    pass
                else:
                    new = scrub_xml(text)
                    if new != text:
                        data = new.encode("utf-8")
                        changed += 1
            # Preserve each member's original compression choice.
            info = zipfile.ZipInfo(item.filename, date_time=item.date_time)
            info.compress_type = item.compress_type
            info.external_attr = item.external_attr
            zout.writestr(info, data)

    if changed:
        shutil.move(tmp, path)
    else:
        os.remove(tmp)
    return changed


def main() -> int:
    total = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS]
        for fn in filenames:
            if os.path.splitext(fn)[1].lower() not in EXTS:
                continue
            full = os.path.join(dirpath, fn)
            n = scrub(full)
            rel = os.path.relpath(full, ROOT).replace("\\", "/")
            if n:
                total += 1
                print(f"scrubbed {n} member(s)  {rel}")
                # Confirm the archive still opens and is structurally intact.
                with zipfile.ZipFile(full) as z:
                    bad = z.testzip()
                    if bad:
                        raise SystemExit(f"ABORT: {rel} corrupt at {bad}")
            else:
                print(f"clean               {rel}")
    print(f"\n{total} file(s) modified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
