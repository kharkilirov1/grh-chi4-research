"""One bounded recovery of the interrupted exact mathlib shallow fetch."""
from pathlib import Path
import datetime, hashlib, json, shutil, subprocess, sys, time

ROOT=Path(__file__).resolve().parents[3]
OUT=Path(__file__).resolve().parent
MANIFEST=ROOT/"lean/lake-manifest.json"
manifest_bytes=MANIFEST.read_bytes()
manifest=json.loads(manifest_bytes)
spec=next(p for p in manifest["packages"] if p["name"]=="mathlib")
REV=spec["rev"]
stage=OUT/"staging/mathlib"
target=ROOT/"lean/.lake/packages/mathlib"
backup=ROOT/".tools/aborted_lake_mathlib_20261129"
found=Path(shutil.which("git"))
direct=found.parent.parent/"mingw64/bin/git.exe"
GIT=str(direct if direct.exists() else found)
logpath=OUT/"mathlib_recovery.log"
status={"status":"RUNNING","revision":REV,"started_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "manifest_sha256":hashlib.sha256(manifest_bytes).hexdigest()}

def save():
    (OUT/"recovery_status.json").write_text(json.dumps(status,indent=2)+"\n",encoding="utf8")

def quiet_check():
    ps = "Get-CimInstance Win32_Process | Where-Object { $_.Name -eq 'lake.exe' -or ($_.Name -in @('git.exe','git-remote-https.exe') -and $_.CommandLine -like '*leanprover-community/mathlib4.git*') } | Select-Object -ExpandProperty ProcessId"
    r=subprocess.run(["powershell.exe","-NoProfile","-Command",ps],capture_output=True,text=True,timeout=30,check=True)
    if r.stdout.strip():
        raise RuntimeError("Competing Lake/mathlib processes still active: "+r.stdout.strip())

def query(args, cwd=stage, required=True):
    r=subprocess.run([GIT,"-c","core.autocrlf=false",*args],cwd=cwd,capture_output=True,
                     text=True,encoding="utf8",errors="replace",timeout=30)
    if required and r.returncode:
        raise RuntimeError("Git query failed: "+repr(args)+" "+r.stderr[:400])
    return r

def logged(args, timeout):
    with logpath.open("a",encoding="utf8") as log:
        log.write("COMMAND "+repr(args)+"\n")
        log.flush()
        p=subprocess.Popen([GIT,"-c","core.autocrlf=false",*args],cwd=stage,stdout=log,stderr=subprocess.STDOUT)
        status["active_command"]=args
        status["active_pid"]=p.pid
        save()
        try:
            code=p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()
            raise RuntimeError("Bounded git operation timed out; inspect children before any retry.")
        if code:
            raise RuntimeError("Git failed with exit "+str(code)+": "+repr(args))
        status.pop("active_command",None)
        status.pop("active_pid",None)
        save()

try:
    save()
    quiet_check()
    if query(["config","--get","remote.origin.url"]).stdout.strip()!=spec["url"]:
        raise RuntimeError("Staging remote differs from the pinned manifest")
    if target.exists():
        if backup.exists():
            raise RuntimeError("Backup already exists; refusing to overwrite it")
        target.rename(backup)
        status["preserved_partial_lake_clone"]=str(backup)
    for name in ["shallow.lock","index.lock","FETCH_HEAD.lock"]:
        lock=stage/".git"/name
        if lock.exists():
            lock.rename(OUT/("aborted_"+name+"_"+str(time.time_ns())))
    print("One recovery fetch of exact commit; timeout 900 seconds; no competing Lake.",flush=True)
    logged(["fetch","--depth=1","--no-tags","origin",REV],900)
    print("Fetch completed; checking out pinned commit.",flush=True)
    logged(["checkout","--detach",REV],300)
    if query(["rev-parse","HEAD"]).stdout.strip()!=REV:
        raise RuntimeError("Pinned commit mismatch after checkout")
    if query(["rev-parse","--is-shallow-repository"]).stdout.strip()!="true":
        raise RuntimeError("Expected a depth-one repository")
    if not (stage/spec["configFile"]).is_file():
        raise RuntimeError("Package configuration missing after checkout")
    quiet_check()
    if target.exists():
        raise RuntimeError("A concurrent destination appeared; staging was not published")
    stage.rename(target)
    verified=[]
    for p in manifest["packages"]:
        path=ROOT/"lean/.lake/packages"/p["name"]
        head=query(["rev-parse","HEAD"],path).stdout.strip()
        shallow=query(["rev-parse","--is-shallow-repository"],path).stdout.strip()
        if head!=p["rev"] or not (path/p["configFile"]).is_file():
            raise RuntimeError("Dependency verification failed for "+p["name"])
        query(["diff","--quiet"],path)
        verified.append({"name":p["name"],"head":head,"expected":p["rev"],"shallow":shallow,"tracked_diff_empty":True})
    if MANIFEST.read_bytes()!=manifest_bytes:
        raise RuntimeError("Pinned manifest changed")
    status.update(status="PASSED",packages=verified,finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("PASSED: all nine package commits match the original manifest; tracked trees clean.",flush=True)
except Exception as error:
    status.update(status="FAILED",error=str(error),finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("FAILED: "+str(error),flush=True)
    raise SystemExit(1)
