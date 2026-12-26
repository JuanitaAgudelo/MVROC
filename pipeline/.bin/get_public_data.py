#!/usr/bin/env python3
"""Download public raw inputs into pipeline/inputs/.

Fetches:

* obs_sbn_X05_full.parquet (Asteroid Institute / B612 public bucket)
* mpcorb_extended.dat.gz (Minor Planet Center)
* ssoBFT-latest_Asteroid.parquet (SsODNet, latest asteroid table)
* SPICE kernels from Google Drive mvroc-pipeline-data/inputs/kernels/

Skips any destination that already exists locally as a non-empty file
(or as a symlink that resolves to a non-empty file).

Run from pipeline/ (or via make):

    cd pipeline
    python3 .bin/get_public_data.py
    make get_public_data
"""

from __future__ import annotations

import os
import urllib.request

# https://drive.google.com/drive/folders/1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW?usp=drive_link
PIPELINE_DATA_FOLDER_ID = "1gddbkDYiGWRI4pVhKPfR5AGp5dNpTrBW"

FILES = [
    {
        "local": "inputs/obs_sbn_X05_full.parquet",
        "url": (
            "https://storage.googleapis.com/asteroid-institute-public/"
            "production/rubin/mpc/obs_sbn/full/parquet/"
            "obs_sbn_X05_full.parquet"
        ),
    },
    {
        "local": "inputs/mpcorb_extended.dat.gz",
        "url": (
            "https://minorplanetcenter.net/Extended_Files/"
            "mpcorb_extended.dat.gz"
        ),
    },
    {
        "local": "inputs/ssoBFT-latest_Asteroid.parquet",
        "url": "https://ssp.imcce.fr/data/ssoBFT-latest_Asteroid.parquet",
    },
]

# Drive layout mirrors pipeline/: mvroc-pipeline-data/inputs/kernels/
KERNELS = [
    {
        "drive_path": "inputs/kernels/naif0012.tls",
        "local": "inputs/kernels/naif0012.tls",
    },
    {
        "drive_path": "inputs/kernels/gm_de440.tpc",
        "local": "inputs/kernels/gm_de440.tpc",
    },
    {
        "drive_path": "inputs/kernels/de440s.bsp",
        "local": "inputs/kernels/de440s.bsp",
    },
]


def _pipeline_dir():
    """pipeline/ directory (parent of .bin/)."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _local_ready(path):
    """True if path exists and points to a non-empty regular file."""
    if not os.path.lexists(path):
        return False
    try:
        return os.path.isfile(path) and os.path.getsize(path) > 0
    except OSError:
        return False


def _download(url, dest):
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    print(f"download: {dest}")
    print(f"  from {url}")
    tmp = dest + ".part"
    try:
        urllib.request.urlretrieve(url, tmp)
        os.replace(tmp, dest)
    except Exception:
        if os.path.isfile(tmp):
            os.remove(tmp)
        raise
    if not _local_ready(dest):
        raise RuntimeError(f"download failed: {url} -> {dest}")
    print(f"  wrote {dest} ({os.path.getsize(dest):,} bytes)")


def _normalize_drive_path(path):
    return path.replace("\\", "/").lstrip("./")


def _list_folder_files(folder_id):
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
        rel = _normalize_drive_path(getattr(entry, "path", "") or "")
        file_id = getattr(entry, "id", None)
        if not rel or not file_id:
            continue
        mapping[rel] = file_id
        mapping[os.path.basename(rel)] = file_id
        parts = rel.split("/")
        if len(parts) > 1:
            mapping["/".join(parts[1:])] = file_id
    return mapping


def _download_drive_file(file_id, dest):
    import gdown

    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    url = f"https://drive.google.com/uc?id={file_id}"
    out = gdown.download(url=url, output=dest, quiet=False, resume=True)
    if out is None or not _local_ready(dest):
        raise RuntimeError(f"gdown failed for id={file_id} -> {dest}")
    return dest


def _download_kernels(pipe):
    """Download missing SPICE kernels from Google Drive into inputs/kernels/."""
    pending = []
    for item in KERNELS:
        dest = os.path.join(pipe, item["local"])
        if _local_ready(dest):
            print(f"skip (already local): {item['local']}")
            continue
        pending.append(item)

    if not pending:
        return 0

    try:
        import gdown  # noqa: F401
    except ImportError:
        print("gdown is not installed. Run: make install  (from pipeline/)")
        return 1

    print(f"Listing Google Drive folder {PIPELINE_DATA_FOLDER_ID} ...")
    try:
        listing = _list_folder_files(PIPELINE_DATA_FOLDER_ID)
    except Exception as exc:
        print(f"Could not list Drive folder: {exc}")
        print(
            "Share mvroc-pipeline-data publicly (or with link) and retry."
        )
        return 1
    if not listing:
        print(
            "Drive folder listing was empty. "
            "Files may still be uploading, or the folder is not shared."
        )
        return 1

    errors = 0
    for item in pending:
        dest = os.path.join(pipe, item["local"])
        drive_path = _normalize_drive_path(item["drive_path"])
        file_id = listing.get(drive_path) or listing.get(
            os.path.basename(drive_path)
        )
        if not file_id:
            print(f"missing on Drive: {drive_path}")
            errors += 1
            continue
        print(f"download: {item['local']}  (id={file_id})")
        try:
            _download_drive_file(file_id, dest)
            print(f"  wrote {item['local']} ({os.path.getsize(dest):,} bytes)")
        except Exception as exc:
            print(f"  ERROR: {exc}")
            errors += 1
    return errors


def main():
    pipe = _pipeline_dir()
    os.chdir(pipe)

    errors = 0
    for item in FILES:
        dest = os.path.join(pipe, item["local"])
        if _local_ready(dest):
            print(f"skip (already local): {item['local']}")
            continue
        try:
            _download(item["url"], dest)
        except Exception as exc:
            print(f"  ERROR: {exc}")
            errors += 1

    errors += _download_kernels(pipe)

    if errors:
        raise SystemExit(1)
    print("Done.")


if __name__ == "__main__":
    main()
