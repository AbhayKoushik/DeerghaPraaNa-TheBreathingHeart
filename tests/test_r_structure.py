"""Static contract tests for the public R analysis tree."""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R_FILES = sorted([*ROOT.glob("R/*.R"), *ROOT.glob("analysis/*.R")])
FUNCTION_RE = re.compile(
    r"^(?:`([^`]+)`|([A-Za-z.][A-Za-z0-9._]*))\s*<-\s*function\s*\(",
    re.MULTILINE,
)


def test_no_private_absolute_paths() -> None:
    forbidden = ("/Volumes/", "/Users/", "~/Documents/", "C:\\Users\\")
    for path in R_FILES:
        text = path.read_text(encoding="utf-8")
        assert not any(token in text for token in forbidden), path


def test_unique_top_level_function_names() -> None:
    locations: dict[str, list[str]] = defaultdict(list)
    for path in R_FILES:
        text = path.read_text(encoding="utf-8")
        for match in FUNCTION_RE.finditer(text):
            name = match.group(1) or match.group(2)
            locations[name].append(str(path.relative_to(ROOT)))
    duplicates = {name: paths for name, paths in locations.items() if len(paths) > 1}
    assert not duplicates, duplicates


def test_output_documentation_is_retained() -> None:
    assert (ROOT / "outputs" / "README.md").is_file()
    assert (ROOT / "manuscript" / "figures" / "README.md").is_file()
    assert (ROOT / "manuscript" / "tables" / "README.md").is_file()
