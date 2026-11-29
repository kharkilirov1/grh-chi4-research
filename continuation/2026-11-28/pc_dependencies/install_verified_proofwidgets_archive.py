"""Install the official pinned ProofWidgets release and verify its exact bytes."""
from pathlib import Path, PurePosixPath
import datetime, hashlib, json, os, shutil, subprocess, tarfile

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
repo = ROOT / "lean/.lake/packages/proofwidgets"
archive = repo / ".lake/ProofWidgets4.tar.gz"
build = repo / ".lake/build"
backup = ROOT / ".tools/proofwidgets_build_before_manual_install_20261129"
manifest = ROOT / "lean/lake-manifest.json"
archive_trace = archive.with_suffix(archive.suffix + ".trace")
expected_archive = "fc6fa33a1272b7e2ec38a2b6427ea7645557e79a9338828ace91bf7403449f8e"
expected_commit = "c4919189477c3221e6a204008998b0d724f49904"
bin_dir = ROOT / ".tools/lean-4.19.0-windows/bin"
git = r"C:\Program Files\Git\mingw64\bin\git.exe"
env = os.environ.copy()
env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
env.setdefault("MATHLIB_CACHE_DIR", str(ROOT / ".tools/mathlib-cache"))
record = {"status": "RUNNING", "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
          "method": "safe manual extraction of exact official upstream release, then native Lake"}
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def save():
    (OUT / "proofwidgets_manual_release_status.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
def git_output(*args):
    return subprocess.check_output([git, "-C", str(repo), *args], text=True, encoding="utf8", timeout=30).strip()

try:
    save()
    before_manifest = manifest.read_bytes()
    record["manifest_sha256"] = hashlib.sha256(before_manifest).hexdigest()
    record["archive_sha256"] = digest(archive)
    if record["archive_sha256"] != expected_archive:
        raise RuntimeError("Release archive is not the exact independently verified upstream archive")
    record["head"] = git_output("rev-parse", "HEAD")
    record["tag_commit"] = git_output("rev-parse", "v0.0.57^{commit}")
    if record["head"] != expected_commit or record["tag_commit"] != expected_commit:
        raise RuntimeError("Pinned HEAD or genuine upstream release tag mismatch")
    record["archive_trace_sha256_before"] = digest(archive_trace) if archive_trace.exists() else None
    with tarfile.open(archive, "r:gz") as tar:
        members = tar.getmembers()
        targets = []
        for member in members:
            relative = PurePosixPath(member.name)
            if relative.is_absolute() or ".." in relative.parts or any(":" in p or "\\" in p for p in relative.parts):
                raise RuntimeError("Unsafe archive member: " + member.name)
            if not (member.isdir() or member.isfile()):
                raise RuntimeError("Unsupported archive member type: " + member.name)
            target = build.joinpath(*relative.parts).resolve()
            if not target.is_relative_to(build.resolve()):
                raise RuntimeError("Archive member escapes build: " + member.name)
            targets.append((member, target))
        file_targets = [str(p).casefold() for m, p in targets if m.isfile()]
        if len(file_targets) != len(set(file_targets)):
            raise RuntimeError("Duplicate Windows file paths in archive")
        if backup.exists():
            raise RuntimeError("Refusing to overwrite the previous-build backup")
        if build.exists():
            build.rename(backup)
            record["preserved_previous_build"] = str(backup)
        build.mkdir()
        for member, target in targets:
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as source, target.open("xb") as destination:
                    shutil.copyfileobj(source, destination)
        checks = []
        for member, target in targets:
            if not member.isfile():
                continue
            expected = hashlib.sha256(tar.extractfile(member).read()).hexdigest()
            if target.stat().st_size != member.size or digest(target) != expected:
                raise RuntimeError("Extracted byte mismatch: " + member.name)
            checks.append({"name": member.name, "size": member.size, "sha256": expected})
    js = [item for item in checks if item["name"].endswith(".js")]
    if len(checks) != 272 or len(js) != 19:
        raise RuntimeError("Unexpected release regular-file or JS counts")
    if (digest(archive_trace) if archive_trace.exists() else None) != record["archive_trace_sha256_before"]:
        raise RuntimeError("Extraction unexpectedly changed the archive trace")
    integrity = {"archive_sha256": expected_archive, "verified_regular_files": len(checks),
                 "verified_js_files": len(js), "files": checks}
    (OUT / "proofwidgets_manual_release_integrity.json").write_text(json.dumps(integrity, indent=2) + "\n", encoding="utf8")
    record.update(verified_regular_files=len(checks), verified_js_files=len(js), manual_trace_edits=False)
    command = [str(bin_dir / "lake.exe"), "-v", "build", "proofwidgets:release"]
    record["command"] = command
    save()
    with (OUT / "proofwidgets_manual_release.log").open("w", encoding="utf8") as log:
        log.write("COMMAND " + repr(command) + "\n")
        log.flush()
        process = subprocess.Popen(command, cwd=ROOT / "lean", env=env, stdout=log, stderr=subprocess.STDOUT)
        record["active_pid"] = process.pid
        save()
        code = process.wait(timeout=600)
    record.pop("active_pid", None)
    record["exit_code"] = code
    record["archive_trace_sha256_after"] = digest(archive_trace) if archive_trace.exists() else None
    save()
    if code != 0:
        raise RuntimeError("Official native release build returned " + str(code))
    for item in checks:
        if digest(build.joinpath(*PurePosixPath(item["name"]).parts)) != item["sha256"]:
            raise RuntimeError("Release file changed after native build: " + item["name"])
    if manifest.read_bytes() != before_manifest or digest(archive) != expected_archive:
        raise RuntimeError("Manifest or release archive changed")
    subprocess.run([git, "-C", str(repo), "diff", "--quiet"], check=True, timeout=30)
    subprocess.run([git, "-C", str(repo), "diff", "--cached", "--quiet"], check=True, timeout=30)
    record.update(status="PASSED", tracked_diff_empty=True,
                  finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("PASSED: native release exit 0; all 272 release files including 19 JS assets match official archive.", flush=True)
except Exception as error:
    record.update(status="FAILED", error=str(error), finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("FAILED: " + str(error), flush=True)
    raise SystemExit(1)
