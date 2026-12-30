#!/usr/bin/env python3
"""Download and update the raw inputs of the pipeline.

Stage: get_data
Upstream: public data, no pipeline stage. Rubin (X05) observations from the
Asteroid Institute public bucket (gs://asteroid-institute-public, B612
rubin-mpc-downloads) and MPCORB extended from the Minor Planet Center.
Downstream: crossmatches, orbits, states, mois (inputs/obs_sbn_X05_full.parquet
and inputs/mpcorb_extended.dat.gz)

Usage (always from the pipeline/ directory):

    python get_data.py all                             # check only, nothing downloaded
    python get_data.py all full_download=true          # download the full Rubin file if it changed
    python get_data.py all incremental_download=true   # download only the changed partitions

By default the stage only compares the local inputs with the remote ones,
from metadata. With full_download=true the whole Rubin export is downloaded
when its size or MD5 differ from the local copy. With
incremental_download=true the local copy is updated from the daily
partitions. Both also update MPCORB when it changed. Every run also prints
what changed in the remote data since the last run (remote_record.json).

No web scraping: the stage reads the index.json manifest and the export
metadata of the bucket, the Google Cloud Storage JSON API (size and MD5 of
every file) and HTTP HEAD headers of the fixed MPC file URL.

Incremental download: the Rubin observations are updated from the daily
partitions of the export.
A partition holds the rows that entered the MPC database on one day
(created_at, UTC), and the export rewrites it whenever its rows change
(new rows, deletions, re-identifications). The metadata of the partitions
(files, size, MD5, time written) is kept in a manifest. On every run the
remote metadata is compared with the manifest, only new or changed
partitions are downloaded to a staging folder, merged into the local copy
by id (upsert + delete), validated and deleted. Partition files are never
kept. The first run (no manifest) downloads only the partitions written
after the newest created_at / updated_at of the local copy.

inputs/obs_sbn_X05_full.parquet stays a copy of the remote export, duplicates
included. inputs/obs_sbn_X05_dedup.parquet is the same table
without duplicated detections (same obstime, position and band).
"""

import base64
import hashlib
import json
import os
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timezone

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

import mvroc_common as mv

# ---------------------------------------------------------------------------
# get_data constants
# ---------------------------------------------------------------------------
OUT_DIR = "outputs/get_data"
LOG_FILE = f"{OUT_DIR}/get_data.log"
MANIFEST_JSON = f"{OUT_DIR}/rubin_partitions.json"  # metadata of the merged partitions
MPCORB_SOURCE_JSON = f"{OUT_DIR}/mpcorb_source.json"  # ETag and size of the local MPCORB
REMOTE_RECORD_JSON = f"{OUT_DIR}/remote_record.json"  # remote metadata seen by the last run
STAGING_DIR = f"{OUT_DIR}/partitions_staging"  # changed partitions, deleted after the merge
DEDUP_PARQUET = f"{mv.INPUTS}/obs_sbn_X05_dedup.parquet"
RUBIN_BASE = "gs://asteroid-institute-public/production/rubin/mpc/obs_sbn"
MPCORB_URL = "https://minorplanetcenter.net/Extended_Files/mpcorb_extended.dat.gz"
USER_AGENT = "mvroc-get-data"
TIMEOUT = 120  # seconds per request
HEAD_TIMEOUT = 30  # seconds per HEAD request (headers only)
CHUNK = 8 * 1024 * 1024  # bytes per read
N_WORKERS = 8  # parallel partition downloads
N_TRIES = 3  # attempts per download or HEAD request
BATCH = 500_000  # rows per batch when streaming parquet files
DUP_TIME = "10ms"  # duplicate key: obstime rounded to 10 ms
DUP_DEG = 1e-4  # duplicate key: ra and dec rounded to 1e-4 deg (0.36 arcsec)

# ---------------------------------------------------------------------------
# HTTP and file helpers
# ---------------------------------------------------------------------------
def gs_to_https(uri):
    """Public HTTPS URL of a gs:// object.

    Parameters
    ----------
    uri : str
        Object URI, gs://<bucket>/<name>.

    Returns
    -------
    str
        https://storage.googleapis.com/<bucket>/<name>.

    Examples
    --------
    >>> gs_to_https("gs://asteroid-institute-public/production/rubin/mpc/obs_sbn/index.json")
    'https://storage.googleapis.com/asteroid-institute-public/production/rubin/mpc/obs_sbn/index.json'
    """
    return uri.replace("gs://", "https://storage.googleapis.com/", 1)

def http_request(url, method="GET", timeout=TIMEOUT):
    """Open an HTTP request with the stage User-Agent and timeout.

    Parameters
    ----------
    url : str
        Address to open.
    method : str
        HTTP method, GET or HEAD.
    timeout : float
        Seconds to wait for the server.

    Returns
    -------
    http.client.HTTPResponse
        Open response; use it in a with block.

    Examples
    --------
    >>> with http_request(MPCORB_URL, method="HEAD") as resp:
    ...     resp.status
    200
    """
    req = urllib.request.Request(url, method=method, headers={"User-Agent": USER_AGENT})
    return urllib.request.urlopen(req, timeout=timeout)

def http_json(url):
    """GET a JSON document.

    Parameters
    ----------
    url : str
        Address of the JSON document.

    Returns
    -------
    dict or list
        Parsed JSON.

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> index["telescope"]
    'X05'
    """
    with http_request(url) as resp:
        return json.load(resp)

def human(nbytes):
    """Human-readable size.

    Parameters
    ----------
    nbytes : int or float
        Size in bytes.

    Returns
    -------
    str
        Size in B, KB, MB or GB (powers of 1024).

    Examples
    --------
    >>> human(1086080612)
    '1.0 GB'
    >>> human(512)
    '512 B'
    """
    for unit in ("B", "KB", "MB", "GB"):
        if abs(nbytes) < 1024 or unit == "GB":
            return f"{nbytes:,.1f} {unit}" if unit != "B" else f"{nbytes} B"
        nbytes /= 1024

def md5_b64(path):
    """MD5 of a local file, base64 encoded as in the GCS JSON API.

    Parameters
    ----------
    path : str
        Local file.

    Returns
    -------
    str
        Base64 MD5 digest.

    Examples
    --------
    >>> with open("outputs/get_data/md5_example.txt", "wb") as f:
    ...     _ = f.write(b"MVROC")
    >>> md5_b64("outputs/get_data/md5_example.txt")
    'fwHvj05zAMWv+iorIFLf5w=='
    """
    digest = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(CHUNK), b""):
            digest.update(block)
    return base64.b64encode(digest.digest()).decode()

def fetch(url, dest, size=None, md5=None, report=False):
    """Stream url to dest through dest.tmp; check size and MD5 before renaming.

    Network errors are retried N_TRIES times. A failed download never leaves
    a partial file at dest.

    Parameters
    ----------
    url : str
        HTTPS address of the file.
    dest : str
        Local destination.
    size : int, optional
        Expected size in bytes.
    md5 : str, optional
        Expected base64 MD5 (GCS JSON API md5Hash).
    report : bool
        Print the progress every 10 % (large files).

    Returns
    -------
    int
        Number of bytes written.

    Examples
    --------
    >>> fetch(gs_to_https(f"{RUBIN_BASE}/index.json"), "outputs/get_data/index_example.json") > 0
    True
    """
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    tmp = dest + ".tmp"
    for attempt in range(1, N_TRIES + 1):
        digest, done, next_report, t0 = hashlib.md5(), 0, 0.1, time.time()
        try:
            with http_request(url) as resp, open(tmp, "wb") as out:
                total = size or int(resp.headers.get("Content-Length", 0))
                for block in iter(lambda: resp.read(CHUNK), b""):
                    out.write(block)
                    digest.update(block)
                    done += len(block)
                    if report and total and done / total >= next_report:
                        rate = done / max(time.time() - t0, 1e-6)
                        print(f"  {done / total:6.1%}  {human(done)} of {human(total)}  ({human(rate)}/s)")
                        next_report += 0.1
            if size is not None and done != size:
                raise IOError(f"size mismatch: got {done}, expected {size}")
            if md5 is not None and base64.b64encode(digest.digest()).decode() != md5:
                raise IOError("MD5 mismatch")
            os.replace(tmp, dest)
            return done
        except Exception:
            if os.path.exists(tmp):
                os.remove(tmp)
            if attempt == N_TRIES:
                raise
            time.sleep(5 * attempt)

# ---------------------------------------------------------------------------
# Rubin export: remote metadata and manifest
# ---------------------------------------------------------------------------
def gcs_object(uri):
    """Size, MD5 and update time of one gs:// object (GCS JSON API).

    Parameters
    ----------
    uri : str
        Object URI, gs://<bucket>/<name>.

    Returns
    -------
    dict
        size (int), md5 (base64 str or None for composite objects),
        updated (ISO time).

    Examples
    --------
    >>> obj = gcs_object(f"{RUBIN_BASE}/full/parquet/obs_sbn_X05_full.parquet")
    >>> sorted(obj)
    ['md5', 'size', 'updated']
    """
    bucket, name = uri[len("gs://"):].split("/", 1)
    url = (f"https://storage.googleapis.com/storage/v1/b/{bucket}/o/"
           f"{urllib.parse.quote(name, safe='')}?fields=size,md5Hash,updated")
    obj = http_json(url)
    return {"size": int(obj["size"]), "md5": obj.get("md5Hash"), "updated": obj["updated"]}

def gcs_list(bucket, prefix):
    """Every object under a prefix, from the paged GCS JSON API listing.

    Parameters
    ----------
    bucket : str
        Bucket name.
    prefix : str
        Name prefix, e.g. production/rubin/mpc/obs_sbn/daily/.

    Returns
    -------
    list of dict
        name, size, md5Hash and updated of each object (1000 per request).

    Examples
    --------
    >>> items = gcs_list("asteroid-institute-public", "production/rubin/mpc/obs_sbn/daily/")
    >>> sorted(items[0])
    ['md5Hash', 'name', 'size', 'updated']
    """
    items, token = [], None
    while True:
        url = (f"https://storage.googleapis.com/storage/v1/b/{bucket}/o?prefix={urllib.parse.quote(prefix)}"
               "&fields=nextPageToken,items(name,size,md5Hash,updated)")
        if token:
            url += f"&pageToken={urllib.parse.quote(token, safe='')}"
        page = http_json(url)
        items += page.get("items", [])
        token = page.get("nextPageToken")
        if not token:
            return items

def remote_partitions(index):
    """Partitions of index.json with size, MD5 and time written of each parquet file.

    Parameters
    ----------
    index : dict
        index.json of the export.

    Returns
    -------
    dict
        date (YYYY-MM-DD) -> num_observations, earliest_obstime,
        latest_obstime, generation and files (uri, size, md5, updated).

    Examples
    --------
    >>> remote = remote_partitions(http_json(gs_to_https(f"{RUBIN_BASE}/index.json")))
    >>> sorted(remote["2026-12-24"]["files"][0])
    ['md5', 'size', 'updated', 'uri']
    """
    bucket, prefix = RUBIN_BASE[len("gs://"):].split("/", 1)
    objects = {f"gs://{bucket}/{o['name']}": o for o in gcs_list(bucket, prefix + "/daily/")}
    parts = {}
    for p in index["partitions"]:
        files = []
        for uri in p["parquet_files"]:
            if uri not in objects:
                raise SystemExit(f"{uri} is in index.json but not in the bucket: "
                                 "the export is being written, run again later")
            o = objects[uri]
            files.append({"uri": uri, "size": int(o["size"]), "md5": o.get("md5Hash"), "updated": o["updated"]})
        parts[p["date"]] = {
            "num_observations": p["num_observations"],
            "earliest_obstime": p["earliest_obstime"],
            "latest_obstime": p["latest_obstime"],
            "generation": p["parquet_prefix"].rstrip("/").rsplit("/", 1)[-1],
            "files": files,
        }
    return parts

def day_counts(path):
    """Rows per created_at day of an observation parquet (one column read).

    Parameters
    ----------
    path : str
        Observation parquet, e.g. inputs/obs_sbn_X05_full.parquet.

    Returns
    -------
    Series
        Number of rows indexed by day (YYYY-MM-DD).

    Examples
    --------
    >>> int(day_counts("inputs/obs_sbn_X05_full.parquet").sum()) > 0
    True
    """
    days = pc.cast(pq.read_table(path, columns=["created_at"])["created_at"], pa.date32()).combine_chunks()
    counts = pc.value_counts(days)
    return pd.Series(counts.field("counts").to_numpy(),
                     index=[d.isoformat() for d in counts.field("values").to_pylist()])

def data_time(path):
    """Time of the data of a local copy: newest created_at or updated_at (UTC).

    Parameters
    ----------
    path : str
        Observation parquet.

    Returns
    -------
    Timestamp
        Time zone aware (UTC).

    Examples
    --------
    >>> data_time("inputs/obs_sbn_X05_full.parquet").tz
    datetime.timezone.utc
    """
    t = pq.read_table(path, columns=["created_at", "updated_at"])
    return pd.Timestamp(max(pc.max(t["created_at"]).as_py(), pc.max(t["updated_at"]).as_py()), tz="UTC")

def load_manifest():
    """Manifest of the last merge, or None if missing or not describing the local copy.

    Returns
    -------
    dict or None
        Content of outputs/get_data/rubin_partitions.json when its merged_rows
        equals the rows of inputs/obs_sbn_X05_full.parquet.

    Examples
    --------
    >>> manifest = load_manifest()
    >>> manifest is None or "partitions" in manifest
    True
    """
    if not os.path.isfile(MANIFEST_JSON):
        return None
    with open(MANIFEST_JSON) as f:
        manifest = json.load(f)
    if pq.ParquetFile(mv.OBSERVATIONS_PARQUET).metadata.num_rows != manifest["merged_rows"]:
        print(f"  {MANIFEST_JSON} does not describe {mv.OBSERVATIONS_PARQUET}: ignored")
        return None
    return manifest

def save_manifest(index, remote, rows):
    """Write the manifest of the partitions now merged in the local copy.

    Parameters
    ----------
    index : dict
        index.json used for the merge.
    remote : dict
        Output of remote_partitions(index).
    rows : int
        Rows of inputs/obs_sbn_X05_full.parquet after the merge.

    Returns
    -------
    None

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> save_manifest(index, remote_partitions(index), pq.ParquetFile(mv.OBSERVATIONS_PARQUET).metadata.num_rows)
    """
    manifest = {
        "synced_at": datetime.now(timezone.utc).isoformat(),
        "index_last_updated": index["last_updated"],
        "merged_file": mv.OBSERVATIONS_PARQUET,
        "merged_rows": rows,
        "partitions": dict(sorted(remote.items())),
    }
    tmp = MANIFEST_JSON + ".tmp"
    with open(tmp, "w") as f:
        json.dump(manifest, f, indent=1)
    os.replace(tmp, MANIFEST_JSON)

def diff_partitions(remote, manifest, base):
    """Status of every partition, from metadata only.

    Parameters
    ----------
    remote : dict
        Output of remote_partitions.
    manifest : dict or None
        Output of load_manifest.
    base : str
        Local copy, used only without manifest.

    Returns
    -------
    Series
        Status indexed by day. With a manifest: new, changed (files, size or
        MD5 differ), unchanged or removed. Without (first run): written after
        base (file written after data_time(base)), count differs (rows of the
        day differ from num_observations), unchanged or removed.

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> status = diff_partitions(remote_partitions(index), load_manifest(), mv.OBSERVATIONS_PARQUET)
    >>> len(status) >= len(index["partitions"])
    True
    """
    status = {}
    if manifest:
        key = lambda e: sorted((f["uri"], f["size"], f["md5"]) for f in e["files"])
        old = manifest["partitions"]
        for day, e in remote.items():
            status[day] = "new" if day not in old else "changed" if key(e) != key(old[day]) else "unchanged"
        days_before = list(old)
    else:
        cutoff, counts = data_time(base), day_counts(base)
        print(f"  no manifest: data time of {base} is {cutoff:%Y-%m-%d %H:%M:%S} UTC")
        for day, e in remote.items():
            written = max(pd.Timestamp(f["updated"]) for f in e["files"])
            status[day] = ("written after base" if written > cutoff else
                           "count differs" if counts.get(day, 0) != e["num_observations"] else "unchanged")
        days_before = list(counts.index)
    for day in days_before:
        if day not in remote:
            status[day] = "removed"
    return pd.Series(status, name="status").sort_index()

# ---------------------------------------------------------------------------
# Rubin export: download, merge, validation and duplicates
# ---------------------------------------------------------------------------
def partition_path(day, uri):
    """Staging path of one partition file.

    Parameters
    ----------
    day : str
        Partition date, YYYY-MM-DD.
    uri : str
        gs:// URI of the file.

    Returns
    -------
    str
        outputs/get_data/partitions_staging/<day>/<file name>.

    Examples
    --------
    >>> partition_path("2026-12-24", "gs://b/daily/2026-12-24/parquet_generations/x/obs_sbn_X05_2026-12-24_000000000000.parquet")
    'outputs/get_data/partitions_staging/2026-12-24/obs_sbn_X05_2026-12-24_000000000000.parquet'
    """
    return f"{STAGING_DIR}/{day}/{os.path.basename(uri)}"

def fetch_partitions(remote, days):
    """Download the files of the given partition days to the staging folder.

    Parameters
    ----------
    remote : dict
        Output of remote_partitions.
    days : sequence of str
        Partition dates to download.

    Returns
    -------
    int
        Bytes downloaded (each file checked against its size and MD5).

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> fetch_partitions(remote_partitions(index), ["2026-12-24"]) > 0
    True
    """
    jobs = [(d, f) for d in days for f in remote[d]["files"]]
    done = 0
    with ThreadPoolExecutor(N_WORKERS) as pool:
        futures = [pool.submit(fetch, gs_to_https(f["uri"]), partition_path(d, f["uri"]), f["size"], f["md5"])
                   for d, f in jobs]
        for future in as_completed(futures):
            done += future.result()
    return done

def merge_partitions(base_path, out_path, remote, days):
    """Replace the rows of `days` in base_path by their partitions (upsert + delete by id).

    Rows of the other days are copied from base_path. A day in `days` that is
    not in `remote` (removed partition) loses all its rows. The tables are
    streamed in batches: the full table does not fit in memory.

    Parameters
    ----------
    base_path : str
        Local copy of the export.
    out_path : str
        Parquet to write (may be base_path + ".tmp").
    remote : dict
        Output of remote_partitions.
    days : iterable of str
        Days to replace, with their partition files in the staging folder.

    Returns
    -------
    dict
        base rows, partition rows, inserted, updated (updated_at changed),
        replaced unchanged, deleted, kept from base, merged rows.

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> remote = remote_partitions(index)
    >>> _ = fetch_partitions(remote, ["2026-12-24"])
    >>> stats = merge_partitions(mv.OBSERVATIONS_PARQUET, "outputs/get_data/merge_example.parquet", remote, ["2026-12-24"])
    >>> stats["merged rows"] == stats["kept from base"] + stats["partition rows"]
    True
    """
    days = set(days)
    files = [partition_path(d, f["uri"]) for d in sorted(days) if d in remote for f in remote[d]["files"]]
    schema = pq.read_schema(files[0] if files else base_path)
    keep_days = pa.array([date.fromisoformat(d) for d in remote if d not in days], pa.date32())

    # --> Counts: compare (id, updated_at) of the partitions with the local copy.
    new = (pa.concat_tables([pq.read_table(f, columns=["id", "updated_at"]) for f in files]) if files
           else pa.table({"id": pa.array([], pa.int64()), "updated_at": pa.array([], schema.field("updated_at").type)}))
    base = pq.read_table(base_path, columns=["id", "updated_at"])
    both = new.join(base, "id", join_type="inner", right_suffix="_base")
    n_updated = pc.sum(pc.not_equal(both["updated_at"], both["updated_at_base"])).as_py() or 0
    stats = {"base rows": base.num_rows, "partition rows": new.num_rows,
             "inserted": new.num_rows - both.num_rows, "updated": n_updated,
             "replaced unchanged": both.num_rows - n_updated, "deleted": 0, "kept from base": 0}
    new_ids = new["id"].combine_chunks()
    del base, both, new

    # --> Stream: rows of unchanged days from the base, then the partitions.
    with pq.ParquetWriter(out_path, schema) as writer:
        for batch in pq.ParquetFile(base_path).iter_batches(batch_size=BATCH):
            in_new = pc.is_in(batch["id"], value_set=new_ids)
            day = pc.cast(batch["created_at"], pa.date32())
            keep = pc.and_(pc.invert(in_new), pc.is_in(day, value_set=keep_days))
            stats["deleted"] += pc.sum(pc.invert(pc.or_(keep, in_new))).as_py() or 0
            kept = pa.Table.from_batches([batch]).filter(keep)
            stats["kept from base"] += kept.num_rows
            writer.write_table(kept.cast(schema))
        for f in files:
            for batch in pq.ParquetFile(f).iter_batches(batch_size=BATCH):
                writer.write_table(pa.Table.from_batches([batch]).cast(schema))
    stats["merged rows"] = pq.ParquetFile(out_path).metadata.num_rows
    return stats

def validate_counts(path, remote):
    """Check a merged copy: unique ids and rows of every day equal to num_observations.

    Parameters
    ----------
    path : str
        Merged observation parquet.
    remote : dict
        Output of remote_partitions.

    Returns
    -------
    dict
        rows, expected rows, unique ids, days with wrong count, ok.

    Examples
    --------
    >>> index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    >>> sorted(validate_counts(mv.OBSERVATIONS_PARQUET, remote_partitions(index)))
    ['days with wrong count', 'expected rows', 'ok', 'rows', 'unique ids']
    """
    ids = pq.read_table(path, columns=["id"])["id"]
    local = day_counts(path)
    expected = pd.Series({d: e["num_observations"] for d, e in remote.items()})
    days = local.index.union(expected.index)
    bad = local.reindex(days, fill_value=0) != expected.reindex(days, fill_value=0)
    result = {"rows": len(ids), "expected rows": int(expected.sum()),
              "unique ids": pc.count_distinct(ids).as_py() == len(ids), "days with wrong count": int(bad.sum())}
    result["ok"] = result["unique ids"] and result["rows"] == result["expected rows"] and not bad.any()
    return result

def key_columns(table):
    """Columns of the duplicate key of an observation table.

    Parameters
    ----------
    table : pyarrow.Table
        With obstime, ra and dec (text in the export) and band.

    Returns
    -------
    DataFrame
        obstime (datetime), ra and dec (float), band.

    Examples
    --------
    >>> t = pa.table({"obstime": pa.array([datetime(2025, 7, 20, 8, 37, 7)]), "ra": ["302.1495066"],
    ...               "dec": ["-17.8180941"], "band": ["Lg"]})
    >>> key_columns(t)["ra"].iloc[0]
    np.float64(302.1495066)
    """
    return pd.DataFrame({"obstime": table["obstime"].to_pandas(),
                         "ra": pc.cast(table["ra"], pa.float64()).to_numpy(),
                         "dec": pc.cast(table["dec"], pa.float64()).to_numpy(),
                         "band": table["band"].to_pandas()})

def duplicate_hash(df):
    """Hash of a detection: obstime (DUP_TIME), ra and dec (DUP_DEG) and band.

    Parameters
    ----------
    df : DataFrame
        Columns obstime, ra, dec (float or text) and band.

    Returns
    -------
    ndarray of uint64
        Equal for detections with the same rounded time, position and band.

    Examples
    --------
    >>> df = pd.DataFrame({"obstime": pd.to_datetime(["2025-07-20 08:37:07.814", "2025-07-20 08:37:07.812"]),
    ...                    "ra": [302.1495066, 302.14951], "dec": [-17.8180941, -17.81809], "band": ["Lg", "Lg"]})
    >>> h = duplicate_hash(df)
    >>> bool(h[0] == h[1])
    True
    """
    key = pd.DataFrame({
        "t": df["obstime"].dt.round(DUP_TIME).astype("int64").to_numpy(),
        "ra": np.round(df["ra"].astype(float).to_numpy() / DUP_DEG).astype("int64"),
        "dec": np.round(df["dec"].astype(float).to_numpy() / DUP_DEG).astype("int64"),
        "band": df["band"].fillna("").astype(str).to_numpy(),
    })
    return pd.util.hash_pandas_object(key, index=False).to_numpy()

def write_dedup(src, dst):
    """Write dst = src without duplicated detections, with a dup_hash column.

    In each group of equal duplicate_hash the kept row is the one with a
    designation (permid or provid), then the latest created_at, then the
    highest id.

    Parameters
    ----------
    src : str
        Observation parquet with duplicates (exact copy of the export).
    dst : str
        Deduplicated parquet to write.

    Returns
    -------
    dict
        rows, duplicate groups, rows in groups, dropped, rows written.

    Examples
    --------
    >>> stats = write_dedup(mv.OBSERVATIONS_PARQUET, "outputs/get_data/dedup_example.parquet")
    >>> stats["rows written"] == stats["rows"] - stats["dropped"]
    True
    """
    t = pq.read_table(src, columns=["id", "obstime", "ra", "dec", "band", "permid", "provid", "created_at"])
    k = key_columns(t).assign(
        id=t["id"].to_numpy(),
        created_at=t["created_at"].to_pandas(),
        named=pc.or_(pc.is_valid(t["permid"]), pc.is_valid(t["provid"])).to_numpy(zero_copy_only=False),
    )
    del t
    k["dup_hash"] = duplicate_hash(k)
    k = k.sort_values(["named", "created_at", "id"], ascending=False)
    dup = k["dup_hash"].duplicated(keep=False)
    drop_ids = pa.array(k.loc[k["dup_hash"].duplicated(keep="first"), "id"].to_numpy())
    stats = {"rows": len(k), "duplicate groups": int(k.loc[dup, "dup_hash"].nunique()),
             "rows in groups": int(dup.sum()), "dropped": len(drop_ids)}
    del k
    schema = pq.read_schema(src).append(pa.field("dup_hash", pa.uint64()))
    tmp = dst + ".tmp"
    with pq.ParquetWriter(tmp, schema) as writer:
        for batch in pq.ParquetFile(src).iter_batches(batch_size=BATCH):
            t = pa.Table.from_batches([batch])
            t = t.filter(pc.invert(pc.is_in(t["id"], value_set=drop_ids)))
            writer.write_table(t.append_column("dup_hash", pa.array(duplicate_hash(key_columns(t)), pa.uint64())))
    os.replace(tmp, dst)
    stats["rows written"] = pq.ParquetFile(dst).metadata.num_rows
    return stats

# ---------------------------------------------------------------------------
# Science: update one input
# ---------------------------------------------------------------------------
def full_export(index):
    """URI, size, MD5 and time written of the full parquet export.

    Parameters
    ----------
    index : dict
        index.json of the export.

    Returns
    -------
    dict
        uri, size, md5 and updated.

    Examples
    --------
    >>> sorted(full_export(http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))))
    ['md5', 'size', 'updated', 'uri']
    """
    uri = next(u for u in index["full_parquet_files"] if not u.endswith(".json"))
    return {"uri": uri, **gcs_object(uri)}

def mvroc_rubin_full(download=False):
    """Bring inputs/obs_sbn_X05_full.parquet up to date with the full export.

    The size and MD5 of the local copy are compared with the metadata of the
    remote file. With download True the whole file is downloaded when they
    differ or there is no local copy. A copy updated with incremental_download
    has the same rows but another MD5, so it counts as outdated.

    Parameters
    ----------
    download : bool
        True downloads the full file if it changed; False only compares.

    Returns
    -------
    dict
        Same keys as mvroc_rubin_update; status, merge and check are None.

    Examples
    --------
    >>> result = mvroc_rubin_full(download=False)
    >>> sorted(result)
    ['check', 'dedup', 'full', 'merge', 'remote', 'status']
    """
    # --> Remote metadata: index.json, partition files and full export.
    index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    print(f"  index.json last updated {index['last_updated']}, {len(index['partitions'])} partitions")
    full = full_export(index)
    result = {"remote": remote_partitions(index), "full": full, "status": None,
              "merge": None, "check": None, "dedup": None}
    print(f"  remote full file: {human(full['size'])}, written {full['updated'][:19]} UTC")

    # --> Compare with the local copy (MD5 only when the size is the same).
    path = mv.OBSERVATIONS_PARQUET
    if not os.path.isfile(path):
        status = "no local copy on this machine"
    elif os.path.getsize(path) == full["size"] and md5_b64(path) == full["md5"]:
        status = "up to date"
    else:
        status = "outdated"
    print(f"  {path}: {status}")
    if not download:
        if status != "up to date":
            print("  check only: nothing downloaded (run with full_download=true)")
        return result

    # --> Download the full file (size and MD5 checked).
    if status != "up to date":
        fetch(gs_to_https(full["uri"]), path, full["size"], full["md5"], report=True)
        if os.path.isfile(MANIFEST_JSON):
            os.remove(MANIFEST_JSON)  # it described the replaced copy
        rows = pq.ParquetFile(path).metadata.num_rows
        expected = sum(p["num_observations"] for p in index["partitions"])
        print(f"  wrote {path}: {rows:,} rows (index.json: {expected:,})")

    # --> Deduplicated copy, rewritten when the copy changed or it is missing.
    if status != "up to date" or not os.path.isfile(DEDUP_PARQUET):
        dedup = write_dedup(path, DEDUP_PARQUET)
        print("  duplicates: " + ", ".join(f"{k} {v:,}" for k, v in dedup.items()))
        print(f"  wrote {DEDUP_PARQUET}")
        result["dedup"] = dedup
    return result

def mvroc_rubin_update(download=False):
    """Bring inputs/obs_sbn_X05_full.parquet up to date with the daily partitions.

    Without a local copy, the full export is downloaded first. With download
    False only the partition status is printed.

    Parameters
    ----------
    download : bool
        True downloads and rewrites the inputs; False only compares.

    Returns
    -------
    dict
        remote (output of remote_partitions), full (output of full_export),
        status (Series of partition
        status), merge, check and dedup counts (None when nothing was merged).

    Examples
    --------
    >>> result = mvroc_rubin_update(download=False)
    >>> sorted(result)
    ['check', 'dedup', 'full', 'merge', 'remote', 'status']
    """
    result = {"remote": None, "full": None, "status": None, "merge": None, "check": None, "dedup": None}

    # --> Remote metadata: index.json and one listing of the partition files.
    index = http_json(gs_to_https(f"{RUBIN_BASE}/index.json"))
    print(f"  index.json last updated {index['last_updated']}, {len(index['partitions'])} partitions")
    remote = remote_partitions(index)
    result.update(remote=remote, full=full_export(index))

    # --> No local copy: download the full export (size and MD5 checked).
    if not os.path.isfile(mv.OBSERVATIONS_PARQUET):
        obj = result["full"]
        print(f"  {mv.OBSERVATIONS_PARQUET}: no local copy on this machine (full export: {human(obj['size'])})")
        if not download:
            print("  check only: nothing downloaded (run with incremental_download=true)")
            return result
        fetch(gs_to_https(obj["uri"]), mv.OBSERVATIONS_PARQUET, obj["size"], obj["md5"], report=True)

    # --> Partition status from metadata (manifest, or data time of the local copy).
    manifest = load_manifest()
    if manifest:
        print(f"  manifest: synced {manifest['synced_at'][:19]} (index {manifest['index_last_updated'][:19]})")
    status = diff_partitions(remote, manifest, mv.OBSERVATIONS_PARQUET)
    result["status"] = status
    todo = status[status != "unchanged"]
    size = sum(f["size"] for d in todo.index if d in remote for f in remote[d]["files"])
    print("  partitions: " + ", ".join(f"{k} {v}" for k, v in status.value_counts().items()))
    if not todo.empty:
        print(f"  to update: {', '.join(todo.index)} ({human(size)})")
    if not download:
        print("  check only: nothing downloaded (run with incremental_download=true)")
        return result

    # --> Download the changed partitions, merge them by id and validate.
    if not todo.empty or manifest is None:
        tmp = mv.OBSERVATIONS_PARQUET + ".tmp"
        try:
            nbytes = fetch_partitions(remote, [d for d in todo.index if d in remote])
            print(f"  downloaded {human(nbytes)} to {STAGING_DIR}")
            merge = merge_partitions(mv.OBSERVATIONS_PARQUET, tmp, remote, todo.index)
            print("  merge: " + ", ".join(f"{k} {v:,}" for k, v in merge.items()))
            check = validate_counts(tmp, remote)
            print(f"  validation: rows {check['rows']:,} (expected {check['expected rows']:,}), "
                  f"unique ids {check['unique ids']}, days with wrong count {check['days with wrong count']}")
            if not check["ok"]:
                raise SystemExit(f"Validation failed: {mv.OBSERVATIONS_PARQUET} and the manifest are not changed")
            os.replace(tmp, mv.OBSERVATIONS_PARQUET)
        finally:
            shutil.rmtree(STAGING_DIR, ignore_errors=True)  # partition files are not kept
            if os.path.exists(tmp):
                os.remove(tmp)
        save_manifest(index, remote, merge["merged rows"])
        print(f"  wrote {mv.OBSERVATIONS_PARQUET} and {MANIFEST_JSON}")
        result.update(merge=merge, check=check)
    else:
        print(f"  {mv.OBSERVATIONS_PARQUET} is up to date")

    # --> Deduplicated copy, rewritten when the copy changed or it is missing.
    if result["merge"] is not None or not os.path.isfile(DEDUP_PARQUET):
        dedup = write_dedup(mv.OBSERVATIONS_PARQUET, DEDUP_PARQUET)
        print("  duplicates: " + ", ".join(f"{k} {v:,}" for k, v in dedup.items()))
        print(f"  wrote {DEDUP_PARQUET}")
        result["dedup"] = dedup
    return result

def mpcorb_headers():
    """Size, Last-Modified and ETag of the remote MPCORB (HTTP HEAD).

    Connection errors and server errors (5xx) are retried N_TRIES times.
    Other HTTP errors, e.g. 404 when the file moved, stop the stage.

    Returns
    -------
    dict or None
        size, last_modified and etag; None if the server cannot be reached.

    Examples
    --------
    >>> headers = mpcorb_headers()
    >>> headers is None or sorted(headers) == ['etag', 'last_modified', 'size']
    True
    """
    for attempt in range(1, N_TRIES + 1):
        try:
            with http_request(MPCORB_URL, method="HEAD", timeout=HEAD_TIMEOUT) as resp:
                h = resp.headers
                return {"size": int(h.get("Content-Length", 0)), "last_modified": h.get("Last-Modified"),
                        "etag": (h.get("ETag") or "").strip('"')}
        except OSError as err:  # URLError, HTTPError and timeouts are OSError
            if isinstance(err, urllib.error.HTTPError) and err.code < 500:
                raise
            print(f"  attempt {attempt} of {N_TRIES} failed: {err}")
            if attempt < N_TRIES:
                time.sleep(5 * attempt)
    return None

def mvroc_mpcorb_update(download=False):
    """Download inputs/mpcorb_extended.dat.gz when the MPC published a new version.

    The ETag and size of the downloaded file are kept in
    outputs/get_data/mpcorb_source.json. Without that file the local copy is
    compared by size only. If the MPC server cannot be reached, a check
    (download False) goes on with status unreachable; with download True the
    stage stops.

    Parameters
    ----------
    download : bool
        True downloads a new version; False only compares.

    Returns
    -------
    dict
        status (no local copy on this machine, outdated, up to date or
        unreachable), size, last_modified, etag (None if unreachable) and downloaded (bool).

    Examples
    --------
    >>> sorted(mvroc_mpcorb_update(download=False))
    ['downloaded', 'etag', 'last_modified', 'size', 'status']
    """
    # --> Remote headers (HTTP HEAD, nothing downloaded).
    remote = mpcorb_headers()
    if remote is None:
        if download:
            raise SystemExit(f"{MPCORB_URL} cannot be reached: run again later")
        print(f"  ⚠️ WARNING: {os.path.basename(mv.MPCORB_DAT)} dataset cannot be checked (server unreachable)")
        return {"size": None, "last_modified": None, "etag": None, "status": "unreachable", "downloaded": False}
    print(f"  remote: {human(remote['size'])}, last modified {remote['last_modified']}")

    # --> Compare with the local copy and its source record.
    if not os.path.isfile(mv.MPCORB_DAT):
        status = "no local copy on this machine"
    elif os.path.isfile(MPCORB_SOURCE_JSON):
        with open(MPCORB_SOURCE_JSON) as f:
            source = json.load(f)
        same = source.get("etag") == remote["etag"] and os.path.getsize(mv.MPCORB_DAT) == remote["size"]
        status = "up to date" if same else "outdated"
    else:
        status = "up to date" if os.path.getsize(mv.MPCORB_DAT) == remote["size"] else "outdated"
    print(f"  {mv.MPCORB_DAT}: {status}")
    result = {**remote, "status": status, "downloaded": False}
    if status == "up to date":
        return result
    if not download:
        print("  check only: nothing downloaded (run with full_download=true or incremental_download=true)")
        return result

    # --> Download and keep the source record.
    fetch(MPCORB_URL, mv.MPCORB_DAT, size=remote["size"], report=True)
    with open(MPCORB_SOURCE_JSON, "w") as f:
        json.dump({"url": MPCORB_URL, **remote, "downloaded_at": datetime.now(timezone.utc).isoformat()}, f, indent=1)
    print(f"  wrote {mv.MPCORB_DAT} and {MPCORB_SOURCE_JSON}")
    result.update(status="up to date", downloaded=True)
    return result

def mvroc_remote_changes(partitions, full, mpcorb):
    """Print what changed in the remote data since the last run and update the record.

    The record holds the remote metadata seen by the last run, with or
    without download. It does not describe the local inputs: that is the
    manifest (rubin_partitions.json). The first run only writes the record.
    If MPCORB was unreachable, its last known metadata stays in the record.

    Parameters
    ----------
    partitions : dict
        Output of remote_partitions.
    full : dict
        Output of full_export.
    mpcorb : dict
        Output of mvroc_mpcorb_update (size and last_modified are used).

    Returns
    -------
    Series or None
        Status of the partitions indexed by day (new, changed, unchanged or
        removed); None on the first run.

    Examples
    --------
    >>> rubin, mpcorb = mvroc_rubin_full(download=False), mvroc_mpcorb_update(download=False)
    >>> status = mvroc_remote_changes(rubin["remote"], rubin["full"], mpcorb)
    """
    now = {"checked_at": f"{datetime.now(timezone.utc):%Y-%m-%d %H:%M:%S} UTC", "partitions": partitions,
           "full": full, "mpcorb": None}
    if mpcorb["status"] != "unreachable":
        now["mpcorb"] = {"size": mpcorb["size"], "last_modified": mpcorb["last_modified"]}
    status = None
    if os.path.isfile(REMOTE_RECORD_JSON):
        with open(REMOTE_RECORD_JSON) as f:
            last = json.load(f)
        print(f"  last check: {last['checked_at']}")
        if "full" not in last:  # record written before the full file was tracked
            print("  Rubin full file: first check, nothing to compare with")
        else:
            same = (full["size"], full["md5"]) == (last["full"]["size"], last["full"]["md5"])
            print(f"  Rubin full file: {'unchanged' if same else 'new version'}")
        status = diff_partitions(partitions, last, None)
        for kind in ("new", "changed", "removed"):
            days = list(status.index[status == kind])
            print(f"  Rubin partitions {kind}: {len(days)}" + (f" ({', '.join(days)})" if days else ""))
        if now["mpcorb"] is None:
            print("  MPCORB: not checked (server unreachable)")
            now["mpcorb"] = last["mpcorb"]
        elif last["mpcorb"] is None:
            print("  MPCORB: first check, nothing to compare with")
        else:
            print(f"  MPCORB: {'unchanged' if now['mpcorb'] == last['mpcorb'] else 'new version'}")
    else:
        print("  first check: nothing to compare with")
    with open(REMOTE_RECORD_JSON, "w") as f:
        json.dump(now, f, indent=1)
    print(f"  wrote {REMOTE_RECORD_JSON}")
    return status

# ---------------------------------------------------------------------------
# get_data driver
# ---------------------------------------------------------------------------
def read_get_data_cli(args):
    """Read the get_data command-line arguments.

    Parameters
    ----------
    args : list of str
        Arguments after the script name.

    Returns
    -------
    str or None
        full with full_download=true, incremental with
        incremental_download=true, check without them. None for a wrong
        command line, e.g. both at the same time.

    Examples
    --------
    >>> read_get_data_cli(["all"])
    'check'
    >>> read_get_data_cli(["all", "full_download=True"])
    'full'
    >>> read_get_data_cli(["all", "incremental_download=true"])
    'incremental'
    >>> read_get_data_cli(["all", "full_download=true", "incremental_download=true"]) is None
    True
    >>> read_get_data_cli(["all", "full_download=yes"]) is None
    True
    """
    options = {"full_download": False, "incremental_download": False}
    rest = []
    for arg in args:
        name, sep, value = arg.lower().partition("=")
        if not sep:
            rest.append(name)
        elif name in options and value in ("true", "false"):
            options[name] = value == "true"
        else:
            return None
    if rest != ["all"] or all(options.values()):
        return None
    return "full" if options["full_download"] else "incremental" if options["incremental_download"] else "check"

def mvroc_get_data():
    """Update the raw inputs of the pipeline from the command line.

    Must be launched from the pipeline/ directory.

    Stage: get_data
    Upstream: public data (Asteroid Institute bucket, Minor Planet Center)
    Downstream: crossmatches, orbits, states, mois

    Command-line
    ------------
    One positional argument and one optional parameter:

    * all - compare the Rubin observations and MPCORB extended with the
      remote ones and print what changed. Nothing is downloaded.
    * all full_download=true - download the full Rubin file if it changed.
    * all incremental_download=true - download only the changed Rubin
      partitions and merge them into the local copy.

    Both downloads also update MPCORB extended. They cannot be combined.

    Examples
    --------
    python get_data.py all
    python get_data.py all full_download=true
    python get_data.py all incremental_download=true

    Inputs
    ------
    gs://asteroid-institute-public/production/rubin/mpc/obs_sbn/index.json
        Manifest of the export: daily partitions and full export files.
    Google Cloud Storage JSON API
        Size, MD5 and time written of every partition file (one listing).
    https://minorplanetcenter.net/Extended_Files/mpcorb_extended.dat.gz
        MPCORB extended (HTTP HEAD first, download only when it changed).
    inputs/obs_sbn_X05_full.parquet
        Local copy of the export (merge base). Downloaded whole if missing.

    Outputs
    -------
    inputs/obs_sbn_X05_full.parquet
        Exact copy of the remote export (duplicates included).
    inputs/obs_sbn_X05_dedup.parquet
        Same table without duplicated detections, with column dup_hash.
    inputs/mpcorb_extended.dat.gz
        MPCORB extended.
    outputs/get_data/rubin_partitions.json
        Metadata of the merged partitions (files, size, MD5, time written).
    outputs/get_data/mpcorb_source.json
        URL, ETag, size and Last-Modified of the downloaded MPCORB.
    outputs/get_data/remote_record.json
        Remote metadata seen by the last run, to print what changed since then.
    outputs/get_data/get_data.log
        Same text as the terminal (append mode).

    Returns
    -------
    None
    """

    # --> Check command-line arguments.
    mode = read_get_data_cli([arg.strip() for arg in sys.argv[1:]])
    if mode is None:
        print("Usage: python get_data.py all | python get_data.py all full_download=true | "
              "python get_data.py all incremental_download=true")
        raise SystemExit(2)

    # --> Create the output directory and set up logging.
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(mv.INPUTS, exist_ok=True)

    # --> Mirror all print() output to the log file and to the terminal.
    log = open(LOG_FILE, "a", encoding="utf-8")
    sys.__stdout__.reconfigure(errors="replace")  # terminals without emoji print ? instead of failing
    sys.stdout = mv.LogOutput(sys.__stdout__, log)

    print(f"Output: {OUT_DIR}")
    print(f"Log: {LOG_FILE}")
    print(f"Run: {datetime.now(timezone.utc):%Y-%m-%d %H:%M:%S} UTC, mode = {mode}")
    t0 = time.perf_counter()

    # --> Rubin observations: full file (also for the check) or daily partitions.
    print()
    print("====================")
    print("Rubin observations")
    print("====================")
    if mode == "incremental":
        rubin = mvroc_rubin_update(download=True)
    else:
        rubin = mvroc_rubin_full(download=mode == "full")

    # --> MPCORB extended.
    print()
    print("====================")
    print("MPCORB extended")
    print("====================")
    mpcorb = mvroc_mpcorb_update(download=mode != "check")

    # --> Remote data compared with the last run.
    print()
    print("====================")
    print("Changes since the last check")
    print("====================")
    mvroc_remote_changes(rubin["remote"], rubin["full"], mpcorb)

    # --> Summary.
    print()
    print("====================")
    print("get_data summary")
    print("====================")
    if os.path.isfile(mv.OBSERVATIONS_PARQUET):
        print(f"  {mv.OBSERVATIONS_PARQUET}: {pq.ParquetFile(mv.OBSERVATIONS_PARQUET).metadata.num_rows:,} rows")
    if os.path.isfile(DEDUP_PARQUET):
        print(f"  {DEDUP_PARQUET}: {pq.ParquetFile(DEDUP_PARQUET).metadata.num_rows:,} rows")
    if rubin["merge"] is not None:
        m = rubin["merge"]
        print(f"  merged: inserted {m['inserted']:,}, updated {m['updated']:,}, deleted {m['deleted']:,}")
    print(f"  {mv.MPCORB_DAT}: {mpcorb['status']}" + (" (downloaded)" if mpcorb["downloaded"] else ""))
    print(f"Done in {(time.perf_counter() - t0) / 60.0:.1f} m -> {OUT_DIR}")

if __name__ == "__main__":
    mvroc_get_data()
