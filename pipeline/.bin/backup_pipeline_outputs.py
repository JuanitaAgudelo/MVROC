#!/usr/bin/env python3
"""Pack pipeline/outputs and copy the archive to the Google Drive mirror.

Writes mvroc_pipeline_outputs.tar.gz and copies it with rsync only when
the archive differs from the copy already on Drive. After the Drive copy
matches the local archive, the local archive is deleted.

Run from pipeline/ (or via make):

    cd pipeline
    python3 .bin/backup_pipeline_outputs.py
    make backup

Before running:
* The direct link pipeline/gdrive-repo must point at the Google Drive folder.
* If mvroc_pipeline_outputs.tar.gz is already on Drive, that file must be
  downloaded locally so rsync can compare it with the new archive.
The script stops after the warning until the user confirms that check.
"""

from __future__ import annotations

import os
import shutil
import subprocess

SOURCE = "outputs"
ARCHIVE = "mvroc_pipeline_outputs.tar.gz"
DRIVE_LINK = "gdrive-repo"
DRIVE_ROOT = "gdrive-repo/mvroc-pipeline-data"
DEST = f"{DRIVE_ROOT}/{ARCHIVE}"


def pipeline_dir():
    """pipeline/ directory (parent of .bin/)."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def warn():
    """Tell the user what must already be true before the copy."""
    print("Backup of pipeline outputs to Google Drive")
    print()
    print("The direct link to the Google Drive directory must exist:")
    print("  pipeline/gdrive-repo -> the local Google Drive folder")
    print("  and that folder must contain mvroc-pipeline-data/")
    print()
    print("The archive already stored in Google Drive must be downloaded locally:")
    print(f"  {DEST}")
    print("If Drive is streaming that file online only, download it before")
    print("this backup. Otherwise rsync cannot compare it with the new archive.")
    print()


def wait_for_download_check():
    """Pause until the user confirms that the Drive archive is local."""
    print(f"Check that {ARCHIVE} has been downloaded locally,")
    print("if that file is already in Google Drive.")
    try:
        answer = input("Press Enter to continue, or type q to stop: ").strip().lower()
    except EOFError:
        raise SystemExit("Backup stopped: the download check was not confirmed.")
    if answer in {"q", "quit", "n", "no"}:
        raise SystemExit("Backup stopped before the copy.")


def require_drive_link():
    """Stop when the Drive link or its pipeline-data folder is missing."""
    if not os.path.lexists(DRIVE_LINK):
        raise SystemExit(
            "Missing Google Drive link: pipeline/gdrive-repo\n"
            "Create that link to the local Google Drive folder and run again."
        )
    if not os.path.isdir(DRIVE_LINK):
        raise SystemExit(
            "pipeline/gdrive-repo exists but does not point at a directory."
        )
    if not os.path.isdir(DRIVE_ROOT):
        raise SystemExit(
            "Missing Google Drive directory: pipeline/gdrive-repo/mvroc-pipeline-data"
        )


def require_local_archive(path):
    """Stop when the Drive archive exists but cannot be read locally."""
    if not os.path.lexists(path):
        return
    try:
        with open(path, "rb") as handle:
            handle.read(1)
    except OSError:
        raise SystemExit(
            f"The Google Drive archive is not available locally: {path}\n"
            "Download that file and run again."
        )


def pack_outputs():
    """Write the compressed archive of outputs/."""
    tar = shutil.which("tar")
    if tar is None:
        raise SystemExit("tar is required to pack pipeline outputs.")
    print(f"Packing {SOURCE}/ -> {ARCHIVE}")
    env = os.environ.copy()
    env["COPYFILE_DISABLE"] = "1"
    command = [
        tar,
        "-czf",
        ARCHIVE,
        "--exclude",
        ".DS_Store",
        SOURCE,
    ]
    completed = subprocess.run(command, check=False, env=env)
    if completed.returncode != 0:
        raise SystemExit(f"tar failed with status {completed.returncode}")
    print(f"  wrote {ARCHIVE} ({os.path.getsize(ARCHIVE):,} bytes)")


def copy_archive():
    """Copy the archive to Drive when it differs from the stored file."""
    rsync = shutil.which("rsync")
    if rsync is None:
        raise SystemExit("rsync is required to copy the archive.")
    print(f"Copying {ARCHIVE} -> {DEST}")
    completed = subprocess.run([rsync, "-a", ARCHIVE, DEST], check=False)
    if completed.returncode != 0:
        raise SystemExit(f"rsync failed with status {completed.returncode}")
    print(f"Backup written to {DEST}")


def remove_local_archive():
    """Delete the local archive after the Drive copy matches it.

    The local file is kept when the Drive copy is missing or has a
    different size.
    """
    if not os.path.isfile(DEST):
        raise SystemExit(
            f"Drive archive missing after the copy: {DEST}\n"
            f"The local archive was kept: {ARCHIVE}"
        )
    local_size = os.path.getsize(ARCHIVE)
    try:
        drive_size = os.path.getsize(DEST)
    except OSError:
        raise SystemExit(
            f"The Google Drive archive is not available locally: {DEST}\n"
            f"The local archive was kept: {ARCHIVE}"
        )
    if drive_size != local_size:
        raise SystemExit(
            f"Drive archive size {drive_size:,} differs from local "
            f"{local_size:,}. The local archive was kept."
        )
    os.remove(ARCHIVE)
    print(f"Removed local archive {ARCHIVE}")


def main():
    os.chdir(pipeline_dir())
    warn()
    wait_for_download_check()

    if not os.path.isdir(SOURCE):
        raise SystemExit(f"Missing pipeline outputs: {SOURCE}")
    require_drive_link()
    require_local_archive(DEST)
    pack_outputs()
    copy_archive()
    remove_local_archive()


if __name__ == "__main__":
    main()
