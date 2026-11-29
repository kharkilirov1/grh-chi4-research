"""Fetch the genuine pinned ProofWidgets release tag and verify its native Lake release."""
from pathlib import Path
import datetime,hashlib,json,os,shutil,subprocess
ROOT=Path(__file__).resolve().parents[3]
OUT=Path(__file__).resolve().parent
repo=ROOT/"lean/.lake/packages/proofwidgets"
manifest=ROOT/"lean/lake-manifest.json"
before=manifest.read_bytes()
spec=next(p for p in json.loads(before)["packages"] if p["name"]=="proofwidgets")
tag="v0.0.57"
git_path=Path(shutil.which("git"))
direct=git_path.parent.parent/"mingw64/bin/git.exe"
git=str(direct if direct.exists() else git_path)
bin_dir=ROOT/".tools/lean-4.19.0-windows/bin"
env=os.environ.copy()
env["PATH"]=str(bin_dir)+os.pathsep+env.get("PATH","")
env.setdefault("MATHLIB_CACHE_DIR",str(ROOT/".tools/mathlib-cache"))
record={"status":"RUNNING","started_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "manifest_sha256":hashlib.sha256(before).hexdigest(),"tag":tag,"expected_commit":spec["rev"]}
def save():
    (OUT/"proofwidgets_tag_status.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
def query(args):
    r=subprocess.run([git,"-c","core.autocrlf=false",*args],cwd=repo,
        capture_output=True,text=True,encoding="utf8",errors="replace",timeout=30,check=True)
    return r.stdout.strip()
def run(command,cwd,log_name,timeout):
    with (OUT/log_name).open("w",encoding="utf8") as log:
        log.write("COMMAND "+repr(command)+"\n")
        log.flush()
        p=subprocess.Popen(command,cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT)
        record["active_pid"]=p.pid
        record["active_command"]=command
        save()
        code=p.wait(timeout=timeout)
        record.pop("active_pid",None)
        record.pop("active_command",None)
        record[log_name+"_exit_code"]=code
        save()
        if code:
            raise RuntimeError(log_name+" failed with exit "+str(code))
try:
    save()
    if spec["inputRev"]!=tag or query(["rev-parse","HEAD"])!=spec["rev"]:
        raise RuntimeError("Pinned ProofWidgets identity changed")
    if query(["config","--get","remote.origin.url"])!=spec["url"]:
        raise RuntimeError("ProofWidgets origin differs from the manifest")
    query(["diff","--quiet"])
    run([git,"-c","core.autocrlf=false","fetch","--depth=1","origin","tag",tag],
        repo,"proofwidgets_tag_fetch.log",180)
    tag_commit=query(["rev-parse","--verify","refs/tags/"+tag+"^{commit}"])
    head=query(["rev-parse","HEAD"])
    if tag_commit!=spec["rev"] or head!=spec["rev"]:
        raise RuntimeError("Genuine upstream tag does not match the pinned commit")
    record.update(tag_commit=tag_commit,head=head,tag_verified=True)
    save()
    print("Genuine upstream tag verified at pinned HEAD; starting native ProofWidgets release build.",flush=True)
    run([str(bin_dir/"lake.exe"),"-v","build","proofwidgets:release"],
        ROOT/"lean","proofwidgets_release.log",900)
    query(["diff","--quiet"])
    if manifest.read_bytes()!=before:
        raise RuntimeError("Manifest changed")
    record.update(status="PASSED",tracked_diff_empty=True,
        finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("PASSED: genuine tag, pinned HEAD, clean tracked tree, native ProofWidgets release build.",flush=True)
except Exception as error:
    record.update(status="FAILED",error=str(error),finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    save()
    print("FAILED: "+str(error),flush=True)
    raise SystemExit(1)
