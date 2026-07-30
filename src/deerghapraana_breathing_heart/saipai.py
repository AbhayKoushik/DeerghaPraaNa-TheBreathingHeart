"""Browser adapter for the historical SAI/PAI web-service workflow.

The physiological calculations are performed by https://www.saipai-hrv.com/.
This module only uploads phasewise corrected R-event files, records downloads,
and validates the returned text files. It sends no participant identifiers
beyond the pseudonymous filenames supplied by the caller.
"""

from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np
from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.support import expected_conditions as EC
from selenium.webdriver.support.ui import WebDriverWait

SAIPAI_URL = "https://www.saipai-hrv.com/"


def sha256_file(path):
    """Return the SHA-256 digest of a local file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_driver(download_dir, profile_dir):
    """Create a Chrome driver with an explicit profile and download folder."""
    download_dir = Path(download_dir).expanduser().resolve()
    profile_dir = Path(profile_dir).expanduser().resolve()
    download_dir.mkdir(parents=True, exist_ok=True)
    profile_dir.mkdir(parents=True, exist_ok=True)

    options = webdriver.ChromeOptions()
    options.add_experimental_option(
        "prefs",
        {
            "download.default_directory": str(download_dir),
            "download.prompt_for_download": False,
            "download.directory_upgrade": True,
            "safebrowsing.enabled": True,
        },
    )
    options.add_argument(f"--user-data-dir={profile_dir}")
    options.add_argument("--no-first-run")
    options.add_argument("--no-default-browser-check")

    driver = webdriver.Chrome(options=options)
    driver.maximize_window()
    return driver


def wait_for_new_file(download_dir, files_before, timeout=120):
    """Wait until Chrome finishes downloading a new file."""
    download_dir = Path(download_dir)
    deadline = time.time() + timeout

    while time.time() < deadline:
        current = {path.name for path in download_dir.iterdir() if path.is_file()}
        candidates = current - set(files_before)
        finished = [
            name
            for name in candidates
            if not name.endswith((".crdownload", ".part"))
        ]
        if finished:
            return sorted(finished)
        time.sleep(1)

    raise TimeoutError("No completed download was detected.")


def _select_form_controls(driver, stage):
    """Return the upload and submit controls for one website stage."""
    file_inputs = driver.find_elements(By.CSS_SELECTOR, "input[type='file']")
    submit_buttons = driver.find_elements(By.CSS_SELECTOR, "input[type='submit']")
    if len(file_inputs) < 2 or len(submit_buttons) < 2:
        raise RuntimeError("The SAI/PAI page structure differs from the recorded workflow.")

    if stage == "ppa":
        return file_inputs[1], submit_buttons[1]
    if stage == "saipai":
        return file_inputs[0], submit_buttons[0]
    raise ValueError("stage must be 'ppa' or 'saipai'")


def process_one_file(
    driver,
    input_path,
    download_dir,
    stage="ppa",
    timeout=120,
):
    """Upload one text file and return the downloaded output path."""
    input_path = Path(input_path).expanduser().resolve()
    download_dir = Path(download_dir).expanduser().resolve()
    if not input_path.is_file():
        raise FileNotFoundError(input_path)

    driver.get(SAIPAI_URL)
    wait = WebDriverWait(driver, 30)
    time.sleep(2)

    file_input, submit = _select_form_controls(driver, stage)
    driver.execute_script(
        "arguments[0].scrollIntoView({block:'center'});",
        file_input,
    )
    file_input.send_keys(str(input_path))

    files_before = {
        path.name for path in download_dir.iterdir() if path.is_file()
    }
    old_handles = list(driver.window_handles)
    old_url = driver.current_url

    driver.execute_script(
        "arguments[0].scrollIntoView({block:'center'});",
        submit,
    )
    try:
        submit.click()
    except Exception:
        driver.execute_script("arguments[0].click();", submit)

    wait.until(
        lambda browser: (
            len(browser.window_handles) > len(old_handles)
            or browser.current_url != old_url
        )
    )

    opened_new_tab = len(driver.window_handles) > len(old_handles)
    if opened_new_tab:
        new_handle = next(
            handle
            for handle in driver.window_handles
            if handle not in old_handles
        )
        driver.switch_to.window(new_handle)

    wait.until(
        lambda browser: (
            "appspot.com/upload" in browser.current_url
            or browser.find_elements(By.ID, "proceed-button")
        )
    )
    proceed = wait.until(
        EC.presence_of_element_located((By.ID, "proceed-button"))
    )
    driver.execute_script(
        "arguments[0].scrollIntoView({block:'center'});",
        proceed,
    )
    try:
        proceed.click()
    except Exception:
        driver.execute_script("arguments[0].click();", proceed)

    time.sleep(1)
    failure_text = (
        "I am sorry. The operation could not be completed successfully."
    )
    if failure_text in driver.page_source:
        if opened_new_tab:
            driver.close()
            driver.switch_to.window(old_handles[0])
        raise RuntimeError(f"Web service could not process {input_path.name}")

    new_files = wait_for_new_file(
        download_dir,
        files_before,
        timeout=timeout,
    )
    downloaded = max(
        (download_dir / name for name in new_files),
        key=lambda path: path.stat().st_mtime,
    )

    if opened_new_tab:
        driver.close()
        driver.switch_to.window(old_handles[0])

    return downloaded


def validate_numeric_output(path, expected_columns=3):
    """Validate a numeric SAI/PAI output table and return its shape."""
    path = Path(path)
    values = np.loadtxt(path, ndmin=2)
    if values.ndim != 2 or values.shape[1] != expected_columns:
        raise ValueError(
            f"{path.name}: expected {expected_columns} columns, "
            f"found shape {values.shape}"
        )
    if not np.isfinite(values).all():
        raise ValueError(f"{path.name}: non-finite values found")
    return values.shape


def validate_phase_pair(pp_input, ppa_output, saipai_output):
    """Validate row counts for one phase across the two website stages."""
    pp_values = np.loadtxt(pp_input, ndmin=1)
    ppa_shape = validate_numeric_output(ppa_output, expected_columns=3)
    saipai_shape = validate_numeric_output(saipai_output, expected_columns=3)

    expected_rows = max(int(np.size(pp_values)) - 2, 0)
    if ppa_shape[0] != expected_rows:
        raise ValueError(
            f"{Path(ppa_output).name}: expected {expected_rows} rows, "
            f"found {ppa_shape[0]}"
        )
    if saipai_shape[0] != expected_rows:
        raise ValueError(
            f"{Path(saipai_output).name}: expected {expected_rows} rows, "
            f"found {saipai_shape[0]}"
        )

    return {
        "input_rows": int(np.size(pp_values)),
        "expected_output_rows": expected_rows,
        "ppa_shape": list(ppa_shape),
        "saipai_shape": list(saipai_shape),
    }


def write_provenance_record(
    record_path,
    pp_input,
    ppa_output,
    saipai_output,
    validation,
):
    """Write checksums and validation results for one processed phase."""
    record = {
        "service": SAIPAI_URL,
        "pp_input": {
            "name": Path(pp_input).name,
            "sha256": sha256_file(pp_input),
        },
        "ppa_output": {
            "name": Path(ppa_output).name,
            "sha256": sha256_file(ppa_output),
        },
        "saipai_output": {
            "name": Path(saipai_output).name,
            "sha256": sha256_file(saipai_output),
        },
        "validation": validation,
    }
    record_path = Path(record_path)
    record_path.parent.mkdir(parents=True, exist_ok=True)
    record_path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return record_path
