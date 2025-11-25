#!/usr/bin/env python3
# encoding: utf-8

"""Bulk-update BOSIM copyright headers safely.

- Only touches files that contain the old BOSIM header pattern.
- Preserves shebang (#!/usr/bin/env python) if present.
- Replaces entire header block with a unified new header.

Run from repo root:

    python3 tools/update_headers.py

"""

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

NEW_HEADER_PY = """#/***************************************************************************************************
#* File Name:        {file_name} 
#*                   
#* File Developer:   Xuanqi Chen (HKUST) 
#*                   
#* Software:         BOSIM Basic Optical Switch Integration Model 
#* Software Version: 3.0 
#* Author:           Xuanqi Chen (HKUST),  Jiang Xu (HKUST(GZ)) 
#*                   
#* Past Members:     Xianqing Zhang (HKUST(GZ)), Yuxiang Fu (HKUST), Yi-Shing Chang (Intel), Jiang Xu (HKUST(GZ)) , Jun Feng (HKUST), Jiaxu Zhang (HKUST), Shixi Chen (HKUST)
#*                   
#* Website:          https://personal.hkust-gz.edu.cn/jiangxu/BOSIM.html
#*                   
#* The copyright information of this software can be found in the file COPYRIGHT. 
#*
#**************************************************************************************************/
# encoding: utf-8
"""

OLD_MARKER = "The copyright information of this software can be found in the file COPYRIGHT."
OLD_HEADER_START = "/*"  # or "#/*" in Python

# Extensions / specific files we want to process
PY_FILES = {
    "headerutils.py",
    "addHeaderBOSIM.py",
    "BEE_Model.py",
    "BOE_Model.py",
    "BOSIM.py",
    "Global_dict.py",
    "Global_Var.py",
    "measure.py",
    "schematic.py",
    "release.py",
}

PY_DIR_FILES = {
    "lib_E": [
        "diode_spice.py",
        "MOS_Model.py",
        "mos-carrier.py",
        "PN_Model.py",
        "PIN_Model.py",
        "pin-injection.py",
        "pnschematic.py",
        "plot3De.py",
    ],
    "lib_M": [
        "Material_Model.py",
        "O_Material_Model.py",
    ],
    "lib_O": [
        "Coupler_Model.py",
        "MMI_Model.py",
        "MR_Model.py",
        "MZI_Model.py",
        "PhaseShifter_Model.py",
        "Waveguide_Model.py",
        "plot3Do.py",
    ],
}


def find_header_block(lines):
    """Return (start_idx, end_idx_exclusive) for existing BOSIM header block.

    We look for a block starting with a line containing "/*" or "#/*" and
    ending with a line containing "*/" or "*/"-like, within first ~40 lines.
    """
    start = None
    end = None
    for i, line in enumerate(lines[:40]):
        if start is None and ("/*" in line or "#/*" in line):
            start = i
        if start is not None and ("*/" in line):
            end = i
            break
    if start is not None and end is not None:
        return start, end + 1
    return None, None


def update_python_header(path: Path) -> bool:
    text = path.read_text(encoding="utf-8", errors="ignore")
    if OLD_MARKER not in text:
        return False

    lines = text.splitlines(keepends=True)

    # Preserve shebang if present
    shebang = ""
    start_idx = 0
    if lines and lines[0].startswith("#!"):
        shebang = lines[0]
        start_idx = 1

    h_start, h_end = find_header_block(lines[start_idx:])
    if h_start is None:
        return False

    h_start += start_idx
    h_end += start_idx

    new_header = NEW_HEADER_PY.format(file_name=path.name)
    new_lines = []
    if shebang:
        new_lines.append(shebang)
    new_lines.append(new_header + "\n")
    new_lines.extend(lines[h_end:])

    backup = path.with_suffix(path.suffix + ".bak_orig_header")
    if not backup.exists():
        backup.write_text(text, encoding="utf-8")

    path.write_text("".join(new_lines), encoding="utf-8")
    return True


def main():
    updated = []

    # Top-level Python files
    for name in PY_FILES:
        p = REPO_ROOT / name
        if p.exists() and update_python_header(p):
            updated.append(str(p.relative_to(REPO_ROOT)))

    # Python files in subdirs
    for d, files in PY_DIR_FILES.items():
        for name in files:
            p = REPO_ROOT / d / name
            if p.exists() and update_python_header(p):
                updated.append(str(p.relative_to(REPO_ROOT)))

    print("Updated headers in:")
    for u in updated:
        print("  ", u)

    if not updated:
        print("No files updated (pattern not found).")


if __name__ == "__main__":
    main()
