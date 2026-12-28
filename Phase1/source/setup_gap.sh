#!/usr/bin/env bash
set -eu
python3 - <<'PY'
import os,shlex,subprocess
cmd=shlex.split(os.environ.get('GAP_CMD','gap'))
try:
 p=subprocess.run(cmd+['-q','-A','-c',r'Print("GAP_VERSION=",GAPInfo.Version,"\n"); QUIT;'],capture_output=True,text=True,timeout=30)
except OSError:
 raise SystemExit("GAP not found. Install GAP (e.g. sudo apt install gap) or set GAP_CMD.")
print(p.stdout+p.stderr,end='')
if p.returncode or 'GAP_VERSION=' not in p.stdout or 'Error,' in p.stdout+p.stderr: raise SystemExit(1)
PY
