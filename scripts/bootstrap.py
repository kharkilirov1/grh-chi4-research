#!/usr/bin/env python3
"""Project-local Windows/Linux setup and optional Windows Desktop installation.

No administrator access or global PATH changes. Dependencies are downloaded
only from official Lean releases / mathlib and the configured Python index.
Existing Desktop projects are never overwritten.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent.parent
VERSION = "4.19.0"


def run(command: list[str], cwd: Path, env: dict | None = None) -> None:
    print("RUN", " ".join(command), flush=True)
    subprocess.run(command, cwd=cwd, env=env, check=True, timeout=3600)


def windows_desktop() -> Path:
    if os.name != "nt":
        raise RuntimeError("Desktop installation targets Windows; run this on the user's PC")
    buf = ctypes.create_unicode_buffer(32768)
    # CSIDL_DESKTOPDIRECTORY resolves the actual redirected/localized Desktop.
    result = ctypes.windll.shell32.SHGetFolderPathW(None, 0x10, None, 0, buf)
    if result != 0 or not buf.value:
        raise RuntimeError("Windows could not resolve the Desktop folder")
    return Path(buf.value)


def install_desktop() -> Path:
    desktop = windows_desktop()
    destination = desktop / "GRH_Chi4_Research"
    if ROOT == destination.resolve():
        run([sys.executable, "inventory/verify_source_manifest.py"], ROOT)
        return ROOT
    if destination.exists():
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        destination = desktop / ("GRH_Chi4_Research_" + stamp)
        if destination.exists():
            raise RuntimeError("Destination already exists; original project was not modified")
    ignore = shutil.ignore_patterns(".tools", ".venv", ".lake", ".git", "__pycache__", "*.pyc", "*.partial")
    shutil.copytree(ROOT, destination, ignore=ignore)
    run([sys.executable, "inventory/verify_source_manifest.py"], destination)
    if shutil.which("git"):
        run(["git", "init", "-b", "main"], destination)
        run(["git", "config", "core.autocrlf", "false"], destination)
    print("DESKTOP_PROJECT=" + str(destination), flush=True)
    return destination


def download(url: str, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".partial")
    digest, total, printed = hashlib.sha256(), 0, 0
    print("Downloading official pinned Lean release", flush=True)
    request = urllib.request.Request(url, headers={"User-Agent": "GRH-Chi4-project-setup/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response, temporary.open("wb") as output:
        while True:
            block = response.read(1024 * 1024)
            if not block:
                break
            output.write(block)
            digest.update(block)
            total += len(block)
            if total - printed >= 32 * 1024 * 1024:
                print("Downloaded %d MiB" % (total // (1024 * 1024)), flush=True)
                printed = total
    temporary.replace(path)
    return digest.hexdigest()


def safe_zip_extract(archive: Path, target: Path) -> None:
    with zipfile.ZipFile(archive) as data:
        for item in data.infolist():
            path = PurePosixPath(item.filename.replace("\\", "/"))
            if path.is_absolute() or ".." in path.parts or ":" in item.filename:
                raise RuntimeError("Unsafe archive member")
            if (item.external_attr >> 16) & 0o170000 == 0o120000:
                raise RuntimeError("Unexpected symlink in Windows toolchain")
        data.extractall(target)


def lean_environment(root: Path) -> dict:
    env = os.environ.copy()
    # Keep dependency downloads inside the project. A global Mathlib cache can
    # be read-only or owned by an earlier installation on the same computer.
    env.setdefault("MATHLIB_CACHE_DIR", str(root / ".tools" / "mathlib-cache"))
    Path(env["MATHLIB_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)
    # Prefer an already installed project-local toolchain. Probing an elan shim
    # first can wait on an unrelated global installer even when this exact
    # portable version is ready to use.
    local_platform = {"Windows": "windows", "Linux": "linux"}.get(platform.system())
    if local_platform:
        local_bin = root / ".tools" / ("lean-" + VERSION + "-" + local_platform) / "bin"
        local_lean = local_bin / ("lean.exe" if os.name == "nt" else "lean")
        local_lake = local_bin / ("lake.exe" if os.name == "nt" else "lake")
        if local_lean.is_file() and local_lake.is_file():
            env["PATH"] = str(local_bin) + os.pathsep + env.get("PATH", "")
            result = subprocess.run([str(local_lean), "--version"], env=env,
                                    capture_output=True, text=True, check=True, timeout=60)
            if "version " + VERSION + "," not in result.stdout:
                raise RuntimeError("Project-local Lean version mismatch")
            print(result.stdout.strip(), flush=True)
            return env
    current = shutil.which("lean")
    if current:
        result = subprocess.run([current, "--version"], cwd=root / "lean", capture_output=True,
                                text=True, check=False, timeout=900)
        if result.returncode == 0 and "version " + VERSION + "," in result.stdout:
            if shutil.which("lake"):
                return env
    system = platform.system()
    if system == "Windows":
        package = "lean-" + VERSION + "-windows"
        archive_name = package + ".zip"
        suffix = ".exe"
    elif system == "Linux" and platform.machine().lower() in {"x86_64", "amd64"}:
        package = "lean-" + VERSION + "-linux"
        archive_name = package + ".tar.zst"
        suffix = ""
    else:
        raise RuntimeError("Install Lean " + VERSION + " for this architecture, then rerun setup")
    storage = root / ".tools"
    binary = storage / package / "bin"
    if not (binary / ("lean" + suffix)).is_file():
        url = "https://github.com/leanprover/lean4/releases/download/v" + VERSION + "/" + archive_name
        archive = storage / archive_name
        sha = download(url, archive)
        if suffix:
            safe_zip_extract(archive, storage)
        else:
            if not shutil.which("tar") or not shutil.which("zstd"):
                raise RuntimeError("Linux portable setup needs tar and zstd")
            run(["tar", "--zstd", "-xf", str(archive), "-C", str(storage)], root)
        (storage / "toolchain-download.json").write_text(json.dumps({
            "version": VERSION, "url": url, "sha256_downloaded_bytes": sha,
            "downloaded_utc": datetime.now(timezone.utc).isoformat(),
            "note": "Recorded download hash; not an upstream-signed checksum"
        }, indent=2) + "\n", encoding="utf-8")
        archive.unlink()
    env["PATH"] = str(binary) + os.pathsep + env.get("PATH", "")
    result = subprocess.run([str(binary / ("lean" + suffix)), "--version"], env=env,
                            capture_output=True, text=True, check=True)
    if "version " + VERSION + "," not in result.stdout:
        raise RuntimeError("Portable Lean version mismatch")
    print(result.stdout.strip(), flush=True)
    return env


def setup_python(root: Path) -> Path:
    if sys.version_info < (3, 11):
        raise RuntimeError("Python 3.11 or newer is needed by the pinned verification packages")
    target = root / ".venv"
    python = target / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.exists():
        run([sys.executable, "-m", "venv", str(target)], root)
    env = os.environ.copy()
    env.setdefault("PIP_CACHE_DIR", str(root / ".tools" / "pip-cache"))
    Path(env["PIP_CACHE_DIR"]).mkdir(parents=True, exist_ok=True)
    command = [str(python), "-m", "pip", "install", "--disable-pip-version-check"]
    if os.name == "nt":
        # Default pip installation spun without I/O on this Windows host.
        # A certifi-mode probe completed HTTPS download with verification on;
        # no claim is made about the original process's exact internal stack.
        command.append("--use-deprecated=legacy-certs")
    command += ["-r", "requirements-verification.txt"]
    run(command, root, env)
    return python


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--install-desktop", action="store_true")
    parser.add_argument("--setup", action="store_true")
    parser.add_argument("--python-only", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    root = install_desktop() if args.install_desktop else ROOT
    if root != ROOT and (args.setup or args.verify or args.python_only):
        forwarded = [sys.executable, str(root / "scripts/bootstrap.py")]
        forwarded += [flag for enabled, flag in [(args.setup, "--setup"), (args.verify, "--verify"),
                                                (args.python_only, "--python-only")] if enabled]
        run(forwarded, root)
        return 0
    if args.python_only:
        setup_python(root)
        return 0
    if args.setup or args.verify:
        if not shutil.which("git"):
            raise RuntimeError("Git is required for the pinned mathlib dependency; install Git for Windows first")
        env = lean_environment(root)
        lake = shutil.which("lake", path=env["PATH"])
        if not lake:
            raise RuntimeError("Lake executable not found in the verified toolchain")
        if not (root / "lean/lake-manifest.json").is_file():
            raise RuntimeError("Pinned lake-manifest.json is missing from this project snapshot")
        roots = set()
        for source in (root / "lean/GRHChi4").glob("*.lean"):
            roots.update(re.findall(r"^import\s+(Mathlib\.[A-Za-z0-9_.]+)\s*$", source.read_text(encoding="utf-8"), re.M))
        if not roots:
            raise RuntimeError("No explicit Mathlib imports found")
        run([lake, "exe", "cache", "get", *sorted(roots)], root / "lean", env)
        python = setup_python(root)
        if args.verify:
            run([str(python), "scripts/verify_project.py"], root, env)
    elif not args.install_desktop:
        parser.print_help()
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
        print("SETUP FAILED: " + str(error), file=sys.stderr)
        raise SystemExit(1)

