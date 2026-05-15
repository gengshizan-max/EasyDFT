"""OS-aware file writing helpers.

EasyDFT supports producing output files for either Windows or Linux targets:
- Line endings (CRLF on Windows, LF on Linux) — many DFT tools are tolerant
  but submission scripts and notebooks aren't.
- Submission script flavour (.bat vs .sh).
- README example commands.
"""

from __future__ import annotations

import platform
from pathlib import Path


VALID_OS_TARGETS = ("windows", "linux")


def detect_host_os() -> str:
    sysname = platform.system().lower()
    if sysname == "windows":
        return "windows"
    return "linux"  # treat macOS like linux for file-format purposes


def normalize_os_target(os_target: str | None) -> str:
    if os_target is None:
        return detect_host_os()
    target = os_target.lower()
    if target not in VALID_OS_TARGETS:
        raise ValueError(
            f"Invalid --os value '{os_target}'. Must be one of: {VALID_OS_TARGETS}"
        )
    return target


def newline_for(os_target: str) -> str:
    return "\r\n" if os_target == "windows" else "\n"


def write_text(path: Path, content: str, os_target: str) -> None:
    """Write text to a file using the line-ending convention for the target OS.

    We open with newline='' to disable Python's universal-newline translation,
    then write content that already uses the target newline. This guarantees
    the file on disk has exactly the requested line endings, regardless of
    which OS we're running on.
    """
    nl = newline_for(os_target)
    normalized = content.replace("\r\n", "\n").replace("\n", nl)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(normalized)


def submit_script_name(os_target: str) -> str:
    return "submit.bat" if os_target == "windows" else "submit.sh"
