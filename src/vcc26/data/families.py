"""Optional gene-family map. An unlabeled file does not become a family block."""

from __future__ import annotations

import csv
import urllib.request
from collections import Counter
from pathlib import Path

from vcc26.data.limits import assert_download_allowed
from vcc26.errors import DataError

_LICENSE_MARKERS = (
    "cc0",
    "creative commons",
    "public domain",
    "no restrictions are imposed",
)
HGNC_COMPLETE_URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
)
HGNC_POLICY = (
    "No restrictions are imposed on access to, or use of, the data provided by the HGNC, "
    "which are provided to enhance knowledge and encourage progress in the scientific community."
)


def load_family_map(path: Path | None) -> tuple[dict[str, str], str]:
    """Return symbol to family, plus a status string.

    The file must be a TSV with ``symbol`` and ``gene_group`` columns and a
    leading comment that states a public license. Otherwise the map is empty.
    """

    if path is None or not path.is_file():
        return {}, "unavailable_no_file"
    text = path.read_text(encoding="utf-8")
    header_blob = "\n".join(text.splitlines()[:30]).casefold()
    if not any(marker in header_blob for marker in _LICENSE_MARKERS):
        return {}, "blocked_license_not_stated"
    lines = [line for line in text.splitlines() if line and not line.startswith("#")]
    if not lines:
        raise DataError("family file has no table")
    reader = csv.DictReader(lines, delimiter="\t")
    names = reader.fieldnames or ()
    if "symbol" not in names or "gene_group" not in names:
        raise DataError("family file needs symbol and gene_group columns")
    mapping: dict[str, str] = {}
    for row in reader:
        symbol = (row.get("symbol") or "").strip()
        group = (row.get("gene_group") or "").strip().strip('"')
        if not symbol or not group:
            continue
        mapping.setdefault(symbol, group.split("|")[0].strip())
    if not mapping:
        return {}, "unavailable_no_groups"
    return mapping, "clear"


def download_hgnc_groups(dest: Path, *, confirmed_large: bool = False) -> Path:
    """Download the HGNC complete set and record the public-use policy in a header."""

    request = urllib.request.Request(HGNC_COMPLETE_URL, headers={"User-Agent": "vcc26-c04"})
    with urllib.request.urlopen(request, timeout=120) as handle:
        payload = handle.read()
    assert_download_allowed(len(payload), confirmed=confirmed_large, label="HGNC complete set")
    dest.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "# license: " + HGNC_POLICY + "\n"
        "# source: https://www.genenames.org/download/statistics-and-files/\n"
        "# file: " + HGNC_COMPLETE_URL + "\n"
    )
    dest.write_text(header + payload.decode("utf-8"), encoding="utf-8")
    return dest


def select_blocked_family(
    mapping: dict[str, str],
    training_targets: set[str],
    *,
    minimum: int = 3,
    maximum: int = 40,
) -> tuple[str | None, frozenset[str]]:
    """Pick one family without looking at response values.

    Eligible families have between ``minimum`` and ``maximum`` training targets.
    The alphabetically first name is frozen so the choice is not a search over fit.
    """

    if not mapping:
        return None, frozenset()
    counts: Counter[str] = Counter()
    members: dict[str, set[str]] = {}
    for target in training_targets:
        family = mapping.get(target)
        if not family:
            continue
        counts[family] += 1
        members.setdefault(family, set()).add(target)
    eligible = sorted(name for name, count in counts.items() if minimum <= count <= maximum)
    if not eligible:
        return None, frozenset()
    chosen = eligible[0]
    return chosen, frozenset(members[chosen])
