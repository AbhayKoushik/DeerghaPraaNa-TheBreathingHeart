#!/usr/bin/env python3
"""Download and verify the registered DeerghaPraaNa analysis dataset.

The canonical immutable release is:

    DOI: 10.17605/OSF.IO/T4UAW
    OSF registration: t4uaw

Files are downloaded through the public OSF API into data/processed/.
Only Python's standard library is required.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tempfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict


REGISTRATION_ID = "t4uaw"
DOI = "10.17605/OSF.IO/T4UAW"

API_URL = (
    "https://api.osf.io/v2/registrations/"
    f"{REGISTRATION_ID}/files/osfstorage/"
)

EXPECTED_FILES = {
    "README.md",
    "release_metadata.json",
    "checksums.sha256",
    "manifest.csv",
    "data_dictionary.csv",
    "exclusions.csv",
    "metadata_subject_level_processed.csv",
    "metadata_day_long_processed.csv",
    "DASS_score.csv",
    "DeerghaPraaNa_phase_hrv_resp_summary.csv",
}

LEGACY_MISSPELLED_FILE = (
    "DeerghaPraaNa_phase_hrv_resp_summmary.csv"
)


def request_json(url: str) -> dict:
    """Retrieve JSON from a public OSF API endpoint."""

    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/vnd.api+json",
            "User-Agent": (
                "DeerghaPraaNa-reproducibility-downloader/1.0"
            ),
        },
    )

    try:
        with urllib.request.urlopen(
            request,
            timeout=60,
        ) as response:
            return json.load(response)
    except urllib.error.HTTPError as error:
        raise RuntimeError(
            "OSF API request failed with HTTP "
            f"{error.code}: {url}"
        ) from error
    except urllib.error.URLError as error:
        raise RuntimeError(
            f"Could not connect to OSF: {error.reason}"
        ) from error


def discover_registered_files() -> Dict[str, str]:
    """Recursively discover files in the immutable OSF registration."""

    root_url = (
        "https://api.osf.io/v2/"
        f"registrations/{REGISTRATION_ID}/"
        "files/osfstorage/"
    )

    discovered: Dict[str, str] = {}

    def normalise_link(link: object) -> str | None:
        if isinstance(link, str):
            return link

        if isinstance(link, dict):
            href = link.get("href")

            if isinstance(href, str):
                return href

        return None

    def iter_items(url: str):
        next_url: str | None = url

        while next_url is not None:
            payload = request_json(next_url)

            for item in payload.get("data", []):
                yield item

            next_url = normalise_link(
                payload.get(
                    "links",
                    {},
                ).get("next")
            )

    def child_files_url(item: dict) -> str | None:
        return normalise_link(
            item.get(
                "relationships",
                {},
            )
            .get(
                "files",
                {},
            )
            .get(
                "links",
                {},
            )
            .get("related")
        )

    def walk(url: str) -> None:
        for item in iter_items(url):
            attributes = item.get(
                "attributes",
                {},
            )

            name = attributes.get("name")
            kind = attributes.get("kind")

            if kind == "folder":
                child_url = child_files_url(item)

                if child_url is None:
                    raise RuntimeError(
                        "Registered OSF folder has no "
                        f"child-files URL: {name!r}"
                    )

                walk(child_url)
                continue

            if kind != "file":
                continue

            if not isinstance(name, str) or not name:
                raise RuntimeError(
                    "Registered OSF file has no valid name."
                )

            download_url = normalise_link(
                item.get(
                    "links",
                    {},
                ).get("download")
            )

            if download_url is None:
                raise RuntimeError(
                    "Registered OSF file has no "
                    f"download URL: {name}"
                )

            if name in discovered:
                raise RuntimeError(
                    "Duplicate filename encountered in "
                    f"registered file tree: {name}"
                )

            discovered[name] = download_url

    walk(root_url)

    return discovered

def download_file(
    url: str,
    destination: Path,
) -> None:
    """Download one file atomically."""

    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": (
                "DeerghaPraaNa-reproducibility-downloader/1.0"
            ),
        },
    )

    try:
        with urllib.request.urlopen(
            request,
            timeout=120,
        ) as response:
            with destination.open("wb") as output:
                shutil.copyfileobj(
                    response,
                    output,
                )
    except urllib.error.HTTPError as error:
        raise RuntimeError(
            "OSF file download failed with HTTP "
            f"{error.code}: {destination.name}"
        ) from error
    except urllib.error.URLError as error:
        raise RuntimeError(
            "Could not download "
            f"{destination.name}: {error.reason}"
        ) from error


def sha256_file(path: Path) -> str:
    """Calculate a file's SHA-256 checksum."""

    digest = hashlib.sha256()

    with path.open("rb") as file_handle:
        for block in iter(
            lambda: file_handle.read(
                1024 * 1024
            ),
            b"",
        ):
            digest.update(block)

    return digest.hexdigest()


def read_checksums(path: Path) -> Dict[str, str]:
    """Parse the release checksums file."""

    checksums: Dict[str, str] = {}

    for line_number, line in enumerate(
        path.read_text(
            encoding="utf-8"
        ).splitlines(),
        start=1,
    ):
        line = line.strip()

        if not line:
            continue

        parts = line.split(
            None,
            1,
        )

        if len(parts) != 2:
            raise RuntimeError(
                "Malformed checksums.sha256 line "
                f"{line_number}: {line!r}"
            )

        checksum, filename = parts

        filename = filename.lstrip("*")

        checksums[filename] = checksum

    return checksums


def verify_release(directory: Path) -> None:
    """Verify release files against checksums.sha256."""

    checksum_file = (
        directory
        / "checksums.sha256"
    )

    if not checksum_file.exists():
        raise RuntimeError(
            "Downloaded release has no checksums.sha256."
        )

    expected_checksums = read_checksums(
        checksum_file
    )

    expected_checksum_files = (
        EXPECTED_FILES
        - {"checksums.sha256"}
    )

    missing_checksum_entries = (
        expected_checksum_files
        - set(expected_checksums)
    )

    unexpected_checksum_entries = (
        set(expected_checksums)
        - expected_checksum_files
    )

    if missing_checksum_entries:
        raise RuntimeError(
            "Missing checksum entries: "
            + ", ".join(
                sorted(
                    missing_checksum_entries
                )
            )
        )

    if unexpected_checksum_entries:
        raise RuntimeError(
            "Unexpected checksum entries: "
            + ", ".join(
                sorted(
                    unexpected_checksum_entries
                )
            )
        )

    failures = []

    for filename, expected in sorted(
        expected_checksums.items()
    ):
        path = directory / filename

        if not path.exists():
            failures.append(
                f"{filename}: missing"
            )
            continue

        observed = sha256_file(path)

        if observed.lower() != expected.lower():
            failures.append(
                f"{filename}: checksum mismatch"
            )
        else:
            print(
                f"{filename}: OK"
            )

    if failures:
        raise RuntimeError(
            "Release verification failed:\n  "
            + "\n  ".join(failures)
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Download the immutable DeerghaPraaNa "
            "analysis dataset from OSF."
        )
    )

    parser.add_argument(
        "--destination",
        type=Path,
        default=Path(
            "data",
            "processed",
        ),
        help=(
            "Download destination "
            "(default: data/processed)."
        ),
    )

    args = parser.parse_args()

    destination = (
        args.destination
        .expanduser()
        .resolve()
    )

    print(
        "DeerghaPraaNa analysis-data release"
    )

    print(
        f"DOI: {DOI}"
    )

    print(
        f"OSF registration: {REGISTRATION_ID}"
    )

    print(
        f"Destination: {destination}"
    )

    print(
        "\nDiscovering registered files..."
    )

    registered_files = (
        discover_registered_files()
    )

    registered_names = set(
        registered_files
    )

    missing_files = (
        EXPECTED_FILES
        - registered_names
    )

    if missing_files:
        raise RuntimeError(
            "The OSF registration is missing "
            "required files:\n  "
            + "\n  ".join(
                sorted(missing_files)
            )
        )

    unexpected_files = (
        registered_names
        - EXPECTED_FILES
    )

    if unexpected_files:
        print(
            "\nAdditional registered files "
            "will not be downloaded:"
        )

        for filename in sorted(
            unexpected_files
        ):
            print(
                f"  {filename}"
            )

    destination.mkdir(
        parents=True,
        exist_ok=True,
    )

    with tempfile.TemporaryDirectory(
        prefix="deerghapraana_osf_"
    ) as temporary_directory:
        temporary_path = Path(
            temporary_directory
        )

        print(
            "\nDownloading registered release..."
        )

        for filename in sorted(
            EXPECTED_FILES
        ):
            print(
                f"  {filename}"
            )

            download_file(
                registered_files[filename],
                temporary_path / filename,
            )

        print(
            "\nVerifying SHA-256 checksums..."
        )

        verify_release(
            temporary_path
        )

        print(
            "\nInstalling verified files..."
        )

        for filename in sorted(
            EXPECTED_FILES
        ):
            source = (
                temporary_path
                / filename
            )

            target = (
                destination
                / filename
            )

            temporary_target = (
                destination
                / f".{filename}.tmp"
            )

            shutil.copy2(
                source,
                temporary_target,
            )

            temporary_target.replace(
                target
            )

    legacy_path = (
        destination
        / LEGACY_MISSPELLED_FILE
    )

    if legacy_path.exists():
        legacy_path.unlink()

        print(
            "\nRemoved legacy misspelled file:"
        )

        print(
            f"  {legacy_path}"
        )

    print(
        "\n===== OSF DOWNLOAD PASSED ====="
    )

    print(
        f"Installed {len(EXPECTED_FILES)} files."
    )

    print(
        f"Destination: {destination}"
    )

    print(
        "All registered checksums passed."
    )


if __name__ == "__main__":
    main()
