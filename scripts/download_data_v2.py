"""Retrieve and index the pinned Hunt et al. Figshare release."""

import argparse
import hashlib
import io
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path, PurePosixPath
import re
from zipfile import ZipFile

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


ROOT = Path(__file__).resolve().parents[1]
DOI = "10.6084/m9.figshare.26282872.v2"
API = "https://api.figshare.com/v2/articles/26282872/versions/2"
INPUT = re.compile(
    r"TF\d{2}_(?:STS_01_(?:intact|prosthesis)_seg_zoom00\.mat|"
    r"index_intact_segmentation_zoom00\.mat|processing\.m|subjectinfo\.mat)\Z"
)


def session():
    client = requests.Session()
    client.mount("https://", HTTPAdapter(max_retries=Retry(
        total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504),
    )))
    return client


class RemoteZip(io.RawIOBase):
    def __init__(self, client, file):
        self.client = client
        self.file = file
        self.position = 0
        self.start = 0
        self.buffer = b""

    def tell(self):
        return self.position

    def seek(self, offset, whence=os.SEEK_SET):
        base = {os.SEEK_SET: 0, os.SEEK_CUR: self.position, os.SEEK_END: self.file["size"]}[whence]
        self.position = base + offset
        if self.position < 0:
            raise ValueError("Negative ZIP offset")
        return self.position

    def read(self, count=-1):
        size = self.file["size"]
        remaining = max(0, size - self.position)
        count = remaining if count < 0 else min(count, remaining)
        if count == 0:
            return b""
        start = self.position
        if not self.start <= start <= start + count <= self.start + len(self.buffer):
            end = min(size - 1, start + max(count, 65536) - 1)
            with self.client.get(self.file["download_url"], stream=True, timeout=(30, 120),
                                 headers={"Range": f"bytes={start}-{end}"}) as response:
                response.raise_for_status()
                if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {start}-{end}/{size}":
                    raise IOError(f"Unexpected HTTP range for {self.file['name']}")
                self.buffer = response.content
            if len(self.buffer) != end - start + 1:
                raise IOError(f"Incomplete HTTP range for {self.file['name']}")
            self.start = start
        self.position += count
        return self.buffer[start - self.start:self.position - self.start]


def write_json(path, content):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(content, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def download_file(client, file, destination):
    size = file["size"]
    expected = file["computed_md5"]
    if destination.is_file() and destination.stat().st_size == size:
        with destination.open("rb") as stream:
            if hashlib.file_digest(stream, "md5").hexdigest() == expected:
                return
    partial = destination.with_suffix(destination.suffix + ".part")
    offset = partial.stat().st_size if partial.exists() else 0
    if offset > size:
        raise IOError(f"Oversized partial download: {partial}")
    if offset < size:
        headers = {"Range": f"bytes={offset}-{size - 1}"} if offset else {}
        with client.get(file["download_url"], headers=headers, stream=True, timeout=(30, 120)) as response:
            response.raise_for_status()
            if response.status_code == 200:
                mode = "wb"
            elif response.status_code == 206 and response.headers.get("Content-Range") == f"bytes {offset}-{size - 1}/{size}":
                mode = "ab"
            else:
                raise IOError(f"Unexpected download response for {file['name']}")
            with partial.open(mode) as stream:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    stream.write(chunk)
    with partial.open("rb") as stream:
        if partial.stat().st_size != size or hashlib.file_digest(stream, "md5").hexdigest() != expected:
            if partial.stat().st_size == size:
                partial.unlink()
            raise IOError(f"Size or MD5 mismatch for {file['name']}")
    partial.replace(destination)


def archive_index(file, data_dir, cache):
    members = []
    name = file["name"]
    local = cache / name
    if not name.endswith(".zip"):
        return name, members
    with session() as client, ZipFile(local if local.is_file() else RemoteZip(client, file)) as archive:
        for item in archive.infolist():
            entry = {"member": item.filename, "bytes": item.file_size, "crc32": f"{item.CRC:08x}"}
            if INPUT.fullmatch(PurePosixPath(item.filename).name):
                parts = PurePosixPath(item.filename).parts
                if any(part in ("/", "..") or "\\" in part or ":" in part for part in parts):
                    raise ValueError(f"Invalid archive member path: {item.filename}")
                target = data_dir.joinpath(*parts)
                target.parent.mkdir(parents=True, exist_ok=True)
                contents = archive.read(item)
                if not target.is_file() or target.read_bytes() != contents:
                    temporary = target.with_suffix(target.suffix + ".part")
                    temporary.write_bytes(contents)
                    temporary.replace(target)
                entry["analysis_path"] = target.relative_to(data_dir).as_posix()
                entry["sha256"] = hashlib.sha256(contents).hexdigest()
            members.append(entry)
    print(f"Indexed {name} ({len(members)} members)", flush=True)
    return name, members


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--index", type=Path, default=ROOT / "sources" / "data_v2_index.json")
    parser.add_argument("--full", action="store_true", help="Also download and MD5-check every release file")
    args = parser.parse_args()
    cache = args.data_dir / "figshare_v2"
    cache.mkdir(parents=True, exist_ok=True)
    args.index.parent.mkdir(parents=True, exist_ok=True)
    with session() as client:
        response = client.get(API, timeout=(30, 120))
        response.raise_for_status()
        metadata = response.json()
    if metadata["doi"] != DOI:
        raise ValueError(f"Unexpected release DOI: {metadata['doi']}")
    files = metadata["files"]
    helper = next(file for file in files if file["name"] == "functions_STS_DB.zip")
    with session() as client:
        download_file(client, helper, cache / helper["name"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        listings = dict(pool.map(lambda file: archive_index(file, args.data_dir, cache), files))
    write_json(args.index, {"doi": DOI, "api": API, "files": [
        {"name": file["name"], "id": file["id"], "bytes": file["size"], "md5": file["computed_md5"],
         "members": listings[file["name"]]}
        for file in files
    ]})
    print(f"Wrote {args.index}", flush=True)
    if args.full:
        def fetch(file):
            with session() as client:
                for attempt in range(3):
                    try:
                        download_file(client, file, cache / file["name"])
                        break
                    except (requests.RequestException, OSError):
                        if attempt == 2:
                            raise
                        print(f"Retrying {file['name']} ({attempt + 1}/2)", flush=True)
            print(f"MD5 verified {file['name']}", flush=True)
            return file["name"]

        with ThreadPoolExecutor(max_workers=4) as pool:
            verified = list(pool.map(fetch, files))
        write_json(cache / "verified.json", {"doi": DOI, "verified_files": verified})


if __name__ == "__main__":
    main()
