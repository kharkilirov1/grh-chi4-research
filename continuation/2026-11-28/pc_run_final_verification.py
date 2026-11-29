from pathlib import Path
import os,sys,subprocess,json,datetime,traceback
root=Path(r"C:\Users\Kharki\Desktop\GRH_Chi4_Research")
out=root/"verification/pc_windows_20261129"
out.mkdir(parents=True,exist_ok=True)
env=os.environ.copy()
env["PATH"]=str(root/".tools/lean-4.19.0-windows/bin")+os.pathsep+env.get("PATH","")
env["PYTHONIOENCODING"]="utf-8"
record={"started_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"status":"RUNNING","steps":[]}
def save():
    (out/"setup_and_verify.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
save()
with (out/"setup_and_verify.log").open("w",encoding="utf-8") as log:
    try:
        commands=[
            [sys.executable,"scripts/bootstrap.py","--setup"],
            [str(root/".venv/Scripts/python.exe"),"scripts/verify_project.py","--output","verification/pc_windows_20261129"]
        ]
        for cmd in commands:
            log.write("RUN "+subprocess.list2cmdline(cmd)+"\n");log.flush()
            code=subprocess.call(cmd,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT)
            record["steps"].append({"command":cmd,"exit_code":code});save()
            if code: raise RuntimeError("Command failed with exit "+str(code))
        receipt=json.loads((out/"status.json").read_text(encoding="utf-8"))
        if receipt.get("status")!="PASSED": raise RuntimeError("Final status is not PASSED: "+str(receipt.get("status")))
        record["status"]="PASSED"
    except BaseException as exc:
        record["status"]="FAILED";record["error"]=repr(exc);traceback.print_exc(file=log)
    finally:
        record["finished_utc"]=datetime.datetime.now(datetime.timezone.utc).isoformat();save()
print(json.dumps(record,ensure_ascii=False))
sys.exit(0 if record["status"]=="PASSED" else 1)
