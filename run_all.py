"""Run all three existing CLA phase notebooks in a fresh, isolated directory."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import traceback
import zipfile

ROOT = Path(__file__).resolve().parent
PHASES = {
    1: "Covered_Lie_Algebras_GAP_GitHub_Phase1.zip",
    2: "Covered_Lie_Algebras_GAP_GitHub_Phase2_V4.zip",
    3: "CLA_Phase3_GitHub_Fixed.zip",
}

def detect_gap(override):
    if override:
        p = shutil.which(override) or override
        if not Path(p).is_file() or not os.access(p, os.X_OK):
            raise RuntimeError("The specified GAP executable does not exist or is not executable.")
        return str(Path(p).resolve())
    env = os.environ.get("GAP_CMD", "")
    if env:
        cmd = shlex.split(env)
        if len(cmd) != 1:
            raise RuntimeError("Use --gap with a single executable path.")
        return detect_gap(cmd[0])
    for p in [shutil.which("gap"), Path.home()/"anaconda3/envs/gap-env/bin/gap",
              Path.home()/"miniconda3/envs/gap-env/bin/gap"]:
        if p and Path(p).is_file() and os.access(p, os.X_OK):
            return str(Path(p).resolve())
    raise RuntimeError("GAP not found; install GAP or specify --gap.")

def configure(nb, phase, gap):
    # Only launcher configuration is changed; all mathematical code is retained.
    hit = 0
    for cell in nb.cells:
        if cell.cell_type != "code":
            continue
        if phase == 1 and "GAP_COMMAND = [str(Path.home()" in cell.source:
            cell.source = cell.source.replace(
                "GAP_COMMAND = [str(Path.home() / 'anaconda3/envs/gap-env/bin/gap')]",
                "GAP_COMMAND = " + repr([gap]))
            hit += 1
        elif phase == 2 and "GAP_COMMAND = []  # Optional executable" in cell.source:
            cell.source = cell.source.replace("GAP_COMMAND = []", "GAP_COMMAND = " + repr([gap]), 1)
            hit += 1
        elif phase == 3 and "GAP_OVERRIDE = ''" in cell.source:
            cell.source = cell.source.replace("GAP_OVERRIDE = ''", "GAP_OVERRIDE = " + repr(gap), 1)
            hit += 1
    if hit != 1:
        raise RuntimeError(f"Unexpected configuration in Phase {phase}.")
    return nb

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap", help="Optional path to an installed GAP executable")
    args = parser.parse_args()
    import nbformat
    from nbclient import NotebookClient
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    run = ROOT/"runs"/("CLA_All_Phases_"+stamp)
    run.mkdir(parents=True)
    status = {"status": "FAILED", "phases": {}}
    try:
        gap = detect_gap(args.gap)
        probe = subprocess.run([gap,"-q","-A","-c",r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'],
                               capture_output=True,text=True,timeout=60)
        status["gap_probe"] = dict(argv=probe.args,stdout=probe.stdout,stderr=probe.stderr,returncode=probe.returncode)
        (run/"gap_probe.log").write_text(probe.stdout+probe.stderr,encoding="utf-8")
        if probe.returncode or probe.stderr or not probe.stdout.startswith("GAP_VERSION="):
            raise RuntimeError("GAP version probe failed.")
        print(probe.stdout.strip(),flush=True)
        subprocess.run([sys.executable,"-m","ipykernel","install","--user","--name","cla-reproduce","--display-name","CLA reproduction"],check=True)
        for phase, sourcezip in PHASES.items():
            dest = run/f"Phase{phase}"
            dest.mkdir()
            shutil.copy2(ROOT/f"Phase{phase}"/sourcezip,dest/sourcezip)
            nb = configure(nbformat.read(ROOT/f"Phase{phase}"/"Run_All_Public.ipynb",as_version=4),phase,gap)
            nbformat.write(nb,dest/"Run_All_Public.ipynb")
            print(f"Running Phase {phase}...",flush=True)
            try:
                NotebookClient(nb,timeout=None,kernel_name="cla-reproduce",
                               resources={"metadata":{"path":str(dest)}}).execute()
                status["phases"][str(phase)] = "PASS" if phase != 3 else "COMPLETED_SCOPED"
            except Exception:
                status["phases"][str(phase)] = "FAILED"
                (dest/"execution_error.log").write_text(traceback.format_exc(),encoding="utf-8")
            finally:
                nbformat.write(nb,dest/"executed.ipynb")
                with (dest/"notebook.log").open("w",encoding="utf-8") as log:
                    for c in nb.cells:
                        for out in c.get("outputs",[]):
                            log.write(str(out.get("text", "")))
                            if out.get("output_type")=="error":
                                log.write("\n".join(out.get("traceback",[]))+"\n")
            print(f"Phase {phase}: {status['phases'][str(phase)]}",flush=True)
        if list(status["phases"].values()) == ["PASS","PASS","COMPLETED_SCOPED"]:
            status["status"] = "COMPLETED_SCOPED"
    except Exception:
        (run/"launcher_error.log").write_text(traceback.format_exc(),encoding="utf-8")
        print(traceback.format_exc(),flush=True)
    finally:
        (run/"status.json").write_text(json.dumps(status,indent=2)+"\n",encoding="utf-8")
        archive = run.with_name(run.name+"_"+status["status"]+".zip")
        with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            for p in sorted(run.rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts and ".ipynb_checkpoints" not in p.parts:
                    z.write(p,p.relative_to(run.parent))
        with zipfile.ZipFile(archive) as z:
            assert z.testzip() is None
        print("Results ZIP:",archive,flush=True)
    return 0 if status["status"]=="COMPLETED_SCOPED" else 1

if __name__=="__main__":
    sys.exit(main())
