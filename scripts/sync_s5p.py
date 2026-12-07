"""
sync_s5p.py

Syncs the local Sentinel-5P/TROPOMI CH4 archive (data/S5P_CH4_HiR) against
what's currently live in the Copernicus Data Space Ecosystem (CDSE) catalog
for the same area/date range.

TROPOMI's processing baseline isn't static: ESA periodically reprocesses
historical data (RPRO) to a newer baseline, while recent dates keep advancing
through incremental OFFL baselines until the next RPRO campaign. So "the
current version" of a granule can change over time even though the granule
itself (same orbit/timestamp) doesn't move. This script:

  1. Queries the CDSE OData catalog for every CH4 L2 granule intersecting
     Ghana in the given date range (default: everything from 2019-01-01).
  2. Compares that list's *filenames* against what's on disk. A local file
     whose name doesn't match anything currently in the catalog is stale --
     superseded by a newer baseline for that same granule.
  3. Moves stale local files into data/S5P_CH4_HiR/_superseded/ (reversible;
     pass --purge to hard-delete instead).
  4. Downloads every catalog granule not already present locally.

Credentials come from a ".env" file in the repo root (CDSE_USER /
CDSE_PASSWORD) -- see .env.example. Never hardcode credentials here.

Usage:
    python scripts/sync_s5p.py                  # dry run: shows the plan only
    python scripts/sync_s5p.py --apply           # actually move + download
    python scripts/sync_s5p.py --apply --purge   # hard-delete stale files instead of moving them
"""

import argparse
import os
import sys
import time

import requests

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(HERE)
ENV_PATH = os.path.join(REPO_ROOT, ".env")
DATA_DIR = os.path.join(REPO_ROOT, "data", "S5P_CH4_HiR")
SUPERSEDED_DIR = os.path.join(DATA_DIR, "_superseded")

CATALOG_URL = "https://catalogue.dataspace.copernicus.eu/odata/v1/Products"
TOKEN_URL = (
    "https://identity.dataspace.copernicus.eu/auth/realms/CDSE/"
    "protocol/openid-connect/token"
)
DOWNLOAD_URL = "https://zipper.dataspace.copernicus.eu/odata/v1/Products({id})/$value"

# Ghana bounding box with a small margin (matches ghana_boundary.geojson extent)
BBOX = (-3.3, 4.6, 1.3, 11.2)  # minLon, minLat, maxLon, maxLat
DEFAULT_START = "2019-01-01T00:00:00.000Z"


def load_env(path):
    env = {}
    if not os.path.isfile(path):
        return env
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            env[key.strip()] = value.strip()
    return env


def get_credentials():
    env = {**load_env(ENV_PATH), **os.environ}
    user = env.get("CDSE_USER")
    password = env.get("CDSE_PASSWORD")
    if not user or not password:
        sys.exit(
            "Missing CDSE_USER / CDSE_PASSWORD.\n"
            f"Copy .env.example to .env and fill them in (expected at {ENV_PATH})."
        )
    return user, password


def get_token(user, password):
    resp = requests.post(TOKEN_URL, data={
        "client_id": "cdse-public",
        "grant_type": "password",
        "username": user,
        "password": password,
    }, timeout=30)
    resp.raise_for_status()
    return resp.json()["access_token"]


def query_catalog(start_iso, end_iso):
    minlon, minlat, maxlon, maxlat = BBOX
    polygon = (
        f"{minlon} {minlat},{maxlon} {minlat},{maxlon} {maxlat},"
        f"{minlon} {maxlat},{minlon} {minlat}"
    )
    filt = (
        "Collection/Name eq 'SENTINEL-5P' and contains(Name,'L2__CH4') "
        f"and ContentDate/Start gt {start_iso} and ContentDate/Start lt {end_iso} "
        f"and OData.CSC.Intersects(area=geography'SRID=4326;POLYGON(({polygon}))')"
    )
    products = {}  # name -> id
    skip = 0
    top = 1000
    while True:
        params = {
            "$filter": filt,
            "$top": top,
            "$skip": skip,
            "$orderby": "ContentDate/Start asc",
            "$select": "Id,Name",
        }
        resp = requests.get(CATALOG_URL, params=params, timeout=90)
        resp.raise_for_status()
        batch = resp.json()["value"]
        if not batch:
            break
        for item in batch:
            products[item["Name"]] = item["Id"]
        print(f"  catalog: {len(products)} granules so far ...")
        if len(batch) < top:
            break
        skip += top
    return products


def plan_sync(catalog_names_to_id, local_dir):
    local_names = set(f for f in os.listdir(local_dir) if f.endswith(".nc"))
    catalog_names = set(catalog_names_to_id.keys())

    to_download = sorted(catalog_names - local_names)
    to_remove = sorted(local_names - catalog_names)
    unchanged = local_names & catalog_names
    return to_download, to_remove, unchanged


def download_one(token, name, product_id, dest_dir):
    url = DOWNLOAD_URL.format(id=product_id)
    dest = os.path.join(dest_dir, name)
    tmp = dest + ".part"
    with requests.get(
        url, headers={"Authorization": f"Bearer {token}"},
        stream=True, timeout=120,
    ) as resp:
        resp.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                f.write(chunk)
    os.replace(tmp, dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", default=DEFAULT_START, help="ISO start date (default 2019-01-01)")
    parser.add_argument("--end", default=None, help="ISO end date (default: now)")
    parser.add_argument("--apply", action="store_true", help="Actually move stale files and download -- default is a dry run")
    parser.add_argument("--purge", action="store_true", help="Hard-delete stale files instead of moving them to _superseded/")
    args = parser.parse_args()

    end_iso = args.end or time.strftime("%Y-%m-%dT%H:%M:%S.000Z", time.gmtime())

    os.makedirs(DATA_DIR, exist_ok=True)

    print(f"Querying CDSE catalog for S5P CH4 over Ghana, {args.start} .. {end_iso} ...")
    catalog = query_catalog(args.start, end_iso)
    print(f"Catalog total: {len(catalog)} granules")

    to_download, to_remove, unchanged = plan_sync(catalog, DATA_DIR)
    print(f"\nPlan:")
    print(f"  already in sync : {len(unchanged)}")
    print(f"  to download     : {len(to_download)}")
    print(f"  stale (local)   : {len(to_remove)}")

    if not args.apply:
        print("\nDry run only -- rerun with --apply to actually move/download files.")
        if to_remove:
            print("\nStale files that would be moved (first 20 shown):")
            for n in to_remove[:20]:
                print(f"  {n}")
        if to_download:
            print("\nFiles that would be downloaded (first 20 shown):")
            for n in to_download[:20]:
                print(f"  {n}")
        return

    # 1. handle stale files
    if to_remove:
        if args.purge:
            print(f"\nDeleting {len(to_remove)} stale files ...")
            for n in to_remove:
                os.remove(os.path.join(DATA_DIR, n))
        else:
            os.makedirs(SUPERSEDED_DIR, exist_ok=True)
            print(f"\nMoving {len(to_remove)} stale files to {SUPERSEDED_DIR} ...")
            for n in to_remove:
                os.replace(os.path.join(DATA_DIR, n), os.path.join(SUPERSEDED_DIR, n))

    # 2. download missing files
    if to_download:
        user, password = get_credentials()
        print(f"\nAuthenticating to CDSE as {user} ...")
        token = get_token(user, password)
        token_time = time.time()

        for i, name in enumerate(to_download, 1):
            if time.time() - token_time > 480:  # refresh before the ~600s token expiry
                token = get_token(user, password)
                token_time = time.time()
            product_id = catalog[name]
            print(f"  ({i}/{len(to_download)}) downloading {name} ...")
            try:
                download_one(token, name, product_id, DATA_DIR)
            except Exception as e:
                print(f"    [ERROR] {name}: {e}")

    print("\nDone.")


if __name__ == "__main__":
    main()
