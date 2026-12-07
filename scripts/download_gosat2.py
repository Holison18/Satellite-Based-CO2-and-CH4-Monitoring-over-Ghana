"""
download_gosat2.py

Downloads the GOSAT-2 TANSO-FTS-2 SWIR L2 Column-averaged Dry-air Mole
Fraction product (SWFP, version 0230 -- Ver.02.30, the version recommended
for this study) from the NIES GOSAT-2 Product Archive Service over SFTP.

SWFP is a single combined product containing both XCO2 and XCH4 (unlike
GOSAT-1, which ships them as separate SWIRL2CO2/SWIRL2CH4 products), so
there is only one download target and one output folder.

Credentials come from a ".env" file in the repo root (GOSAT2_USER /
GOSAT2_PASSWORD) -- see .env.example. Never hardcode credentials here.

Usage:
    python scripts/download_gosat2.py
    python scripts/download_gosat2.py --years 2023 2024 2025
"""

import argparse
import os
import sys

import paramiko

HOST = "prdct.gosat-2.nies.go.jp"
PORT = 22
VERSION = "0230"
REMOTE_BASE = f"/pub/releaseData/standardProduct/FTS-2_L2/SWFP/{VERSION}"

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(HERE)
ENV_PATH = os.path.join(REPO_ROOT, ".env")
DEST_DIR = os.path.join(REPO_ROOT, "data", "GOSAT2_SWFP")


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
    user = env.get("GOSAT2_USER")
    password = env.get("GOSAT2_PASSWORD")
    if not user or not password:
        sys.exit(
            "Missing GOSAT2_USER / GOSAT2_PASSWORD.\n"
            f"Copy .env.example to .env and fill them in (expected at {ENV_PATH})."
        )
    return user, password


def connect(user, password):
    transport = paramiko.Transport((HOST, PORT))
    transport.connect(username=user, password=password)
    return transport, paramiko.SFTPClient.from_transport(transport)


def download_year(sftp, year, dest_dir):
    remote_dir = f"{REMOTE_BASE}/{year}"
    try:
        entries = sftp.listdir_attr(remote_dir)
    except FileNotFoundError:
        print(f"[SKIP] {remote_dir} does not exist on the server")
        return 0, 0

    downloaded = skipped = 0
    for entry in sorted(entries, key=lambda e: e.filename):
        remote_path = f"{remote_dir}/{entry.filename}"
        local_path = os.path.join(dest_dir, entry.filename)

        if os.path.isfile(local_path) and os.path.getsize(local_path) == entry.st_size:
            skipped += 1
            continue

        tmp_path = local_path + ".part"
        sftp.get(remote_path, tmp_path)
        os.replace(tmp_path, local_path)
        downloaded += 1
        print(f"  downloaded {entry.filename} ({entry.st_size/1e6:.1f} MB)")

    return downloaded, skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--years", nargs="+", type=str, default=None,
        help="Specific years to fetch (default: all years available, 2019-2026)",
    )
    args = parser.parse_args()

    os.makedirs(DEST_DIR, exist_ok=True)
    user, password = get_credentials()

    print(f"Connecting to {HOST} as {user} ...")
    transport, sftp = connect(user, password)

    try:
        years = args.years or sorted(sftp.listdir(REMOTE_BASE))
        print(f"Years to sync: {years}")

        total_downloaded = total_skipped = 0
        for year in years:
            print(f"\n{year}:")
            downloaded, skipped = download_year(sftp, year, DEST_DIR)
            total_downloaded += downloaded
            total_skipped += skipped
            print(f"  {downloaded} downloaded, {skipped} already present")

        print(f"\nDone. {total_downloaded} downloaded, {total_skipped} already present.")
        print(f"Files are in: {DEST_DIR}")
    finally:
        sftp.close()
        transport.close()


if __name__ == "__main__":
    main()
