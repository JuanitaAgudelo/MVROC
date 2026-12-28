#!/usr/bin/env python3
"""Download the pipeline outputs archive from Google Drive and unpack it.

The archive is mvroc_pipeline_outputs.tar.gz in the shared folder
mvroc-pipeline-data. After the download, the script extracts it into
pipeline/, which restores outputs/.

This command is disabled on the master copy of the repository. That copy
contains pipeline/.lock_master, which is not published on GitHub.

Run from pipeline/ (or via make):

    cd pipeline
    python3 .bin/get_pipeline_outputs.py
    make get_outputs
"""

from __future__ import annotations

import os
import subprocess
import sys

PIPELINE_DATA_FOLDER_ID = "1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW"
ARCHIVE = "mvroc_pipeline_outputs.tar.gz"
LOCK_MASTER = ".lock_master"
DRIVE_PATH = ARCHIVE


def pipeline_dir():
    """pipeline/ directory (parent of .bin/)."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def refuse_master_copy():
    """Stop when this checkout is the master repository."""
    repo_lock = os.path.join(os.path.dirname(pipeline_dir()), LOCK_MASTER)
    if os.path.isfile(LOCK_MASTER) or os.path.isfile(repo_lock):
        raise SystemExit(
            "make get_outputs does not run on the master copy of the repository.\n"
            "That copy contains .lock_master. Use the local outputs, or make backup."
        )


def local_ready(path):
    """True if path exists as a non-empty regular file."""
    if not os.path.lexists(path):
        return False
    try:
        return os.path.isfile(path) and os.path.getsize(path) > 0
    except OSError:
        return False


def list_folder_files(folder_id):
    """Return {relative_path: file_id} for files under the Drive folder."""
    import gdown

    entries = gdown.download_folder(
        id=folder_id,
        quiet=True,
        skip_download=True,
        use_cookies=True,
        remaining_ok=True,
    )
    mapping = {}
    for entry in entries or []:
        rel = (getattr(entry, "path", "") or "").replace("\\", "/").lstrip("./")
        file_id = getattr(entry, "id", None)
        if not rel or not file_id:
            continue
        mapping[rel] = file_id
        mapping[os.path.basename(rel)] = file_id
    return mapping


def download_archive():
    """Download the outputs archive when it is not already local."""
    if local_ready(ARCHIVE):
        print(f"skip (already local): {ARCHIVE}")
        return
    try:
        import gdown
    except ImportError:
        raise SystemExit("gdown is not installed. Run: make install")

    print(f"Listing Google Drive folder {PIPELINE_DATA_FOLDER_ID} ...")
    try:
        listing = list_folder_files(PIPELINE_DATA_FOLDER_ID)
    except Exception as exc:
        raise SystemExit(
            f"Could not list Drive folder: {exc}\n"
            "Share mvroc-pipeline-data publicly (or with link) and retry."
        )
    file_id = listing.get(DRIVE_PATH) or listing.get(ARCHIVE)
    if not file_id:
        raise SystemExit(
            f"Missing on Drive: {ARCHIVE}\n"
            "The master copy must run make backup after the archive is packed."
        )
    print(f"download: {ARCHIVE}  (id={file_id})")
    url = f"https://drive.google.com/uc?id={file_id}"
    out = gdown.download(url=url, output=ARCHIVE, quiet=False, resume=True)
    if out is None or not local_ready(ARCHIVE):
        raise SystemExit(f"gdown failed for {ARCHIVE}")
    print(f"  wrote {ARCHIVE} ({os.path.getsize(ARCHIVE):,} bytes)")


def unpack_archive():
    """Extract the archive into pipeline/, restoring outputs/."""
    tar = __import__("shutil").which("tar")
    if tar is None:
        raise SystemExit("tar is required to unpack pipeline outputs.")
    print(f"Unpacking {ARCHIVE} into {os.getcwd()}")
    completed = subprocess.run([tar, "-xzf", ARCHIVE], check=False)
    if completed.returncode != 0:
        raise SystemExit(f"tar failed with status {completed.returncode}")
    if not os.path.isdir("outputs"):
        raise SystemExit("The archive did not restore outputs/.")
    print("Outputs restored under outputs/")


def main():
    os.chdir(pipeline_dir())
    refuse_master_copy()
    download_archive()
    unpack_archive()
    print("Done.")


if __name__ == "__main__":
    main()
