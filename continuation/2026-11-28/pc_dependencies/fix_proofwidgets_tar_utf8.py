"""Repeat the official release build with an ASCII-output GNU tar environment."""
from pathlib import Path,PurePosixPath
import datetime,hashlib,json,os,shutil,subprocess,tarfile
ROOT=Path(__file__).resolve().parents[3]
OUT=Path(__file__).resolve().parent
repo=ROOT/"lean/.lake/packages/proofwidgets"
build=repo/".lake/build"
backup=ROOT/".tools/proofwidgets_build_before_utf8fix_20261129"
archive=repo/".lake/ProofWidgets4.tar.gz"
manifest=ROOT/"lean/lake-manifest.json"
before=manifest.read_bytes()
archive_hash=hashlib.sha256(archive.read_bytes()).hexdigest()
expected_archive="fc6fa33a1272b7e2ec38a2b6427ea7645557e79a9338828ace91bf7403449f8e"
bin_dir=ROOT/".tools/lean-4.19.0-windows/bin"
git_usr=Path(r"C:\Program Files\Git\usr\bin")
env=os.environ.copy()
env["PATH"]=str(bin_dir)+os.pathsep+str(git_usr)+os.pathsep+env.get("PATH","")
env["LC_ALL"]="C"
env["LANG"]="C"
env.setdefault("MATHLIB_CACHE_DIR",str(ROOT/".tools/mathlib-cache"))
record={"status":"RUNNING","started_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "manifest_sha256":hashlib.sha256(before).hexdigest(),"archive_sha256":archive_hash,
        "tar":shutil.which("tar",path=env["PATH"]),"LC_ALL":"C","LANG":"C"}
def save():
    (OUT/"proofwidgets_release_utf8_status.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
try:
    save()
    if archive_hash!=expected_archive:
        raise RuntimeError("Downloaded archive differs from the verified upstream archive")
    if Path(record["tar"]).resolve()!= (git_usr/"tar.exe").resolve():
        raise RuntimeError("GNU tar is not first in the process-local PATH")
    if backup.exists():
        raise RuntimeError("Refusing to overwrite the previous-build backup")
    if build.exists():
        build.rename(backup)
        record["preserved_previous_build"]=str(backup)
    command=[str(bin_dir/"lake.exe"),"-v","build","proofwidgets:release"]
    record["command"]=command
    save()
    with (OUT/"proofwidgets_release_utf8.log").open("w",encoding="utf8") as log:
        log.write("COMMAND "+repr(command)+"\n")
        log.flush()
        p=subprocess.Popen(command,cwd=ROOT/"lean",env=env,stdout=log,stderr=subprocess.STDOUT)
        record["active_pid"]=p.pid
        save()
        code=p.wait(timeout=600)
    record.pop("active_pid",None)
    record["exit_code"]=code
    save()
    if code:
        raise RuntimeError("Official release build failed with exit "+str(code))
    checks=[]
    with tarfile.open(archive,"r:gz") as tar:
        for m in tar.getmembers():
            if not m.isfile():
                continue
            rel=PurePosixPath(m.name)
            path=build.joinpath(*rel.parts).resolve()
            if rel.is_absolute() or ".." in rel.parts or not path.is_relative_to(build.resolve()):
                raise RuntimeError("Unexpected archive path")
            expected=hashlib.sha256(tar.extractfile(m).read()).hexdigest()
            actual=hashlib.sha256(path.read_bytes()).hexdigest()
            if actual!=expected:
                raise RuntimeError("Extracted file hash mismatch: "+m.name)
            checks.append({"name":m.name,"size":m.size,"sha256":actual})
    js=[f for f in checks if f["name"].endswith(".js")]
    if not js:
        raise RuntimeError("Release contains no verified JS assets")
    subprocess.run(["git","-C",str(repo),"diff","--quiet"],check=True,timeout=30)
    if manifest.read_bytes()!=before or hashlib.sha256(archive.read_bytes()).hexdigest()!=archive_hash:
        raise RuntimeError("Manifest or archive changed")
    (OUT/"proofwidgets_release_integrity.json").write_text(json.dumps({
        "archive_sha256":archive_hash,"verified_regular_files":len(checks),"verified_js_files":len(js),
        "files":checks},indent=2)+"\n",encoding="utf8")
    record.update(status="PASSED",verified_regular_files=len(checks),verified_js_files=len(js),
        tracked_diff_empty=True,finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("PASSED: native official release, all %d files and %d JS assets match archive SHA-256."%(len(checks),len(js)),flush=True)
except Exception as error:
    record.update(status="FAILED",error=str(error),finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("FAILED: "+str(error),flush=True)
    raise SystemExit(1)
