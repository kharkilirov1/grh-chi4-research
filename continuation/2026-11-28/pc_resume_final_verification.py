from pathlib import Path
import os,sys,subprocess,json,datetime,traceback,hashlib
root=Path(r"C:\Users\Kharki\Desktop\GRH_Chi4_Research")
previous_path=root/"verification/pc_windows_attempt3_20261129/setup_and_verify.json"
previous=json.loads(previous_path.read_text(encoding="utf-8"))
setup_step=previous["steps"][0]
assert setup_step["command"][-2:]==["scripts/bootstrap.py","--setup"] and setup_step["exit_code"]==0
out=root/"verification/pc_windows_20261129";out.mkdir(parents=True,exist_ok=True)
env=os.environ.copy()
env["PATH"]=str(root/".tools/lean-4.19.0-windows/bin")+os.pathsep+env.get("PATH","")
env["PYTHONIOENCODING"]="utf-8"
record={"started_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"status":"RUNNING","setup_evidence":"verification/pc_windows_attempt3_20261129/setup_and_verify.json","setup_evidence_sha256":hashlib.sha256(previous_path.read_bytes()).hexdigest(),"verified_setup_step":setup_step,"steps":[]}
def save():
    (out/"setup_and_verify.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
save()
with (out/"setup_and_verify.log").open("w",encoding="utf-8") as log:
    try:
        cmd=[str(root/".venv/Scripts/python.exe"),"scripts/verify_project.py","--output","verification/pc_windows_20261129"]
        log.write("Setup already completed successfully; evidence: "+record["setup_evidence"]+"\n")
        log.write("RUN "+subprocess.list2cmdline(cmd)+"\n");log.flush()
        code=subprocess.call(cmd,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT)
        record["steps"].append({"command":cmd,"exit_code":code})
        if code: raise RuntimeError("Verification failed with exit "+str(code))
        receipt=json.loads((out/"status.json").read_text(encoding="utf-8"))
        if receipt["status"]!="PASSED": raise RuntimeError("Final status is not PASSED")
        record["status"]="PASSED"
    except BaseException as exc:
        record["status"]="FAILED";record["error"]=repr(exc);traceback.print_exc(file=log)
    finally:
        record["finished_utc"]=datetime.datetime.now(datetime.timezone.utc).isoformat();save()
print(json.dumps(record))
sys.exit(0 if record["status"]=="PASSED" else 1)
