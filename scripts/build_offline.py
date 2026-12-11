"""Build a zip of varlociraptor-inspect that runs fully offline.

The online version (index.html) loads stlite and Pyodide from a CDN and installs
Python packages from PyPI at startup. This script copies everything that is needed
next to index.html instead, so that the unpacked zip works without internet access:

  vendor/stlite/    the stlite runtime (npm package @stlite/browser)
  vendor/pyodide/   Pyodide, reduced to the packages that the app needs
  vendor/wheels/    pure Python packages that are not part of Pyodide

Requires: python3, npm, pip and internet access (only to build, not to run).

Usage: python3 scripts/build_offline.py [output-dir]
"""

import json
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STLITE_VERSION = "0.85.1"
# Python packages that stlite itself needs (the dependencies of its streamlit wheel)
# and that are not part of Pyodide
EXTRA_WHEELS = ["tenacity", "blinker"]
# packages of Pyodide that the app and streamlit need
PYODIDE_PACKAGES = [
    "pysam",
    "micropip",
    "pandas",
    "numpy",
    "altair",
    "pillow",
    "protobuf",
    "cachetools",
    "packaging",
    "typing-extensions",
    "fastparquet",
    "fsspec",
    "pyodide-http",
]
APP_FILES = ["index.html", "LICENSE", "README.md", "src"]


def run(*cmd, cwd=None):
    subprocess.run(cmd, cwd=cwd, check=True)


def vendor_stlite(tmp, vendor):
    run("npm", "pack", f"@stlite/browser@{STLITE_VERSION}", "--silent", cwd=tmp)
    archive = next(tmp.glob("stlite-browser-*.tgz"))
    with tarfile.open(archive) as tar:
        tar.extractall(tmp / "stlite", filter="data")
    build = tmp / "stlite" / "package" / "build"
    shutil.copytree(build, vendor / "stlite")
    # source maps are only for debugging
    for sourcemap in (vendor / "stlite").rglob("*.map"):
        sourcemap.unlink()
    return next((vendor / "stlite" / "assets").glob("worker-*.js")).read_text()


def pyodide_version(worker_source):
    match = re.search(r"pyodide/v([0-9.]+)/full/pyodide\.mjs", worker_source)
    if not match:
        sys.exit("could not find the Pyodide version used by stlite")
    return match.group(1)


def vendor_pyodide(tmp, vendor, version):
    url = f"https://github.com/pyodide/pyodide/releases/download/{version}/pyodide-{version}.tar.bz2"
    print("downloading", url)
    archive = tmp / "pyodide.tar.bz2"
    for attempt in range(1, 4):  # the download is large, so retry on connection errors
        try:
            urllib.request.urlretrieve(url, archive)
            break
        except OSError as error:
            if attempt == 3:
                raise
            print("download failed, retrying:", error)
    with tarfile.open(archive) as tar:
        tar.extractall(tmp / "pyodide", filter="data")
    full = tmp / "pyodide" / "pyodide"
    lock = json.loads((full / "pyodide-lock.json").read_text())

    # the packages with their dependencies
    needed, todo = set(), list(PYODIDE_PACKAGES)
    while todo:
        name = todo.pop()
        if (
            name not in lock["packages"]
        ):  # names in "depends" can be spelled differently
            name = re.sub(r"[-_.]+", "-", name).lower()
        if name not in needed:
            needed.add(name)
            todo.extend(lock["packages"][name]["depends"])

    target = vendor / "pyodide"
    target.mkdir()
    keep_files = set()
    for name in needed:
        keep_files.add(lock["packages"][name]["file_name"])
    for path in full.iterdir():
        is_package = path.suffix == ".whl" or path.name.endswith(
            (".whl.metadata", "-tests.tar")
        )
        if path.name == "pyodide-lock.json":
            continue
        if is_package and path.name not in keep_files:
            continue
        if path.is_dir():
            shutil.copytree(path, target / path.name)
        else:
            shutil.copy(path, target / path.name)
    lock["packages"] = {k: v for k, v in lock["packages"].items() if k in needed}
    (target / "pyodide-lock.json").write_text(json.dumps(lock))
    print("Pyodide packages:", ", ".join(sorted(needed)))


def vendor_wheels(vendor):
    wheels = vendor / "wheels"
    wheels.mkdir()
    run(
        sys.executable,
        "-m",
        "pip",
        "download",
        "--no-deps",
        "--only-binary",
        ":all:",
        "--dest",
        str(wheels),
        *EXTRA_WHEELS,
    )
    return sorted(path.name for path in wheels.glob("*.whl"))


def make_index(out, wheels):
    html = (ROOT / "index.html").read_text()
    replacements = [
        (
            re.compile(
                r"https://cdn\.jsdelivr\.net/npm/@stlite/browser@[0-9.]+/build/stlite\.css"
            ),
            "./vendor/stlite/stlite.css",
        ),
        (
            re.compile(
                r"https://cdn\.jsdelivr\.net/npm/@stlite/browser@[0-9.]+/build/stlite\.js"
            ),
            "./vendor/stlite/stlite.js",
        ),
    ]
    for pattern, new in replacements:
        html, count = pattern.subn(new, html)
        if count != 1:
            sys.exit(f"index.html: could not replace {pattern.pattern}")
    wheel_urls = ", ".join(
        f'new URL("./vendor/wheels/{wheel}", location.href).href' for wheel in wheels
    )
    old = 'requirements: ["pysam"],'
    new = (
        f'requirements: ["pysam", {wheel_urls}],\n'
        '          pyodideUrl: new URL("./vendor/pyodide/pyodide.mjs", location.href).href,'
    )
    if html.count(old) != 1:
        sys.exit("index.html: could not find the requirements line")
    (out / "index.html").write_text(html.replace(old, new))


def main():
    name = "varlociraptor-inspect-local"
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "dist"
    out = base / name
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for item in APP_FILES:
        if item == "index.html":
            continue
        source = ROOT / item
        if source.is_dir():
            shutil.copytree(
                source, out / item, ignore=shutil.ignore_patterns("__pycache__")
            )
        else:
            shutil.copy(source, out / item)
    vendor = out / "vendor"
    vendor.mkdir()
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        worker = vendor_stlite(tmp, vendor)
        vendor_pyodide(tmp, vendor, pyodide_version(worker))
    make_index(out, vendor_wheels(vendor))

    archive = base / f"{name}.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(out.rglob("*")):
            if path.is_file():
                zf.write(path, Path(name) / path.relative_to(out))
    print(f"created {archive} ({archive.stat().st_size / 1e6:.0f} MB)")


if __name__ == "__main__":
    main()
