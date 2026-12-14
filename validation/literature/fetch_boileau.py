#!/usr/bin/env python3
"""Acquire the versioned author archive; never infer waveform identities."""
import argparse
import hashlib
import json
import pathlib
import urllib.request
import zipfile

ARTICLE = 1586944
VERSION = 1
DOI = "10.6084/m9.figshare.1586944"
API = f"https://api.figshare.com/v2/articles/{ARTICLE}/versions/{VERSION}"

def digest(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def acquire(output):
    output.mkdir(parents=True, exist_ok=False)
    with urllib.request.urlopen(API, timeout=60) as response:
        raw = response.read()
    (output / "metadata.json").write_bytes(raw)
    data = json.loads(raw)
    if data.get("id") != ARTICLE or data.get("version") != VERSION:
        raise ValueError("unexpected Figshare article or version")
    if data.get("doi") not in (DOI, DOI + ".v1"):
        raise ValueError("unexpected DOI")
    license_name = str((data.get("license") or {}).get("name", ""))
    if "CC0" not in license_name.upper():
        raise ValueError("expected CC0 author archive license")
    if not data.get("files"):
        raise ValueError("no source files")
    receipt = {"article": ARTICLE, "version": VERSION, "doi": data["doi"],
               "metadata_sha256": digest(output / "metadata.json", "sha256"),
               "license": data["license"], "files": []}
    for item in data["files"]:
        name = item["name"]
        if pathlib.PurePath(name).name != name or "/" in name or "\\" in name:
            raise ValueError("unsafe source file name")
        target = output / name
        expected = item.get("computed_md5") or item.get("supplied_md5")
        if not expected or len(expected) != 32:
            raise ValueError("missing publisher checksum")
        if target.exists():
            raise ValueError("duplicate source filename")
        url = item.get("download_url") or item.get("downloadUrl")
        if not isinstance(url, str) or not url.startswith("https://"):
            raise ValueError("missing secure publisher download URL")
        with urllib.request.urlopen(url, timeout=120) as source, target.open("xb") as dest:
            while True:
                block = source.read(1024 * 1024)
                if not block:
                    break
                dest.write(block)
                if dest.tell() > item["size"]:
                    raise ValueError("source exceeds declared size")
        if target.stat().st_size != item["size"] or digest(target, "md5") != expected.lower():
            raise ValueError("author file size or MD5 mismatch")
        entry = {"name": name, "id": item["id"], "bytes": target.stat().st_size,
                 "publisher_md5": expected, "sha256": digest(target, "sha256")}
        if zipfile.is_zipfile(target):
            with zipfile.ZipFile(target) as archive:
                entry["members"] = [{"name": member.filename, "bytes": member.file_size,
                                     "crc32": f"{member.CRC:08x}"}
                                    for member in archive.infolist()]
                if archive.testzip() is not None:
                    raise ValueError("corrupt archive member")
        receipt["files"].append(entry)
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print("Verified source archive inventory; no numerical comparison performed.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=pathlib.Path)
    acquire(parser.parse_args().output)
