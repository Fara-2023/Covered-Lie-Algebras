from pathlib import Path
import csv, json, hashlib, shutil, zipfile, time, sys, platform

def finalize(root, destination, status, log=None):
    root=Path(root); destination=Path(destination)
    folder=destination / ('CLA_Phase3_Final_'+str(time.time_ns()))
    folder.mkdir(parents=True)
    for name in ('notebooks','gap','python','results','csv','json','dat','logs','checkpoints','tables','tests'):
        (folder/name).mkdir()
    for p in root.glob('*.ipynb'): shutil.copy2(p,folder/'notebooks'/p.name)
    for name in ('gap','python','results','tests'):
        if (root/name).exists(): shutil.copytree(root/name,folder/name,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.tmp','*.zip'))
    for name in ('README.md','CITATION.cff','requirements.txt','.gitignore'):
        if (root/name).exists(): shutil.copy2(root/name,folder/name)
    results=folder/'results'
    for p in list(results.rglob('*')):
        if not p.is_file(): continue
        category='checkpoints' if p.name=='checkpoint.json' else {'.csv':'csv','.json':'json','.dat':'dat','.log':'logs','.g':'gap'}.get(p.suffix)
        if category:
            target=folder/category/'generated'/p.relative_to(results); target.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(p,target)
    if log and Path(log).exists(): shutil.copy2(log,folder/'logs'/'launcher.log')
    (folder/'json'/'run_status.json').write_text(json.dumps(status,indent=2))
    (folder/'json'/'environment.json').write_text(json.dumps({'python':sys.version,'platform':platform.platform()},indent=2))
    rows=status.get('summary',[])
    with (folder/'csv'/'task_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['task','status','engine','error'],extrasaction='ignore');w.writeheader();w.writerows(rows)
    # Export scalar records from all result JSON files, preserving their source and JSON path.
    records=[]
    def walk(v,path,source):
        if isinstance(v,dict):
            for k,x in v.items(): walk(x,path+[str(k)],source)
        elif isinstance(v,list):
            for i,x in enumerate(v): walk(x,path+[str(i)],source)
        else: records.append((source,'/'.join(path),json.dumps(v,ensure_ascii=False)))
    for p in sorted(results.rglob('result.json')):
        walk(json.loads(p.read_text()),[],str(p.relative_to(results)))
    with (folder/'csv'/'result_scalars.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['source','json_path','value']);w.writerows(records)
    esc=lambda s: str(s).replace('_',r'\_')
    lines=[r'\begin{tabular}{ll}',r'Task & Status \\',r'\hline']+[str(r['task'])+' & '+esc(r['status'])+r' \\' for r in rows]+[r'\end{tabular}']
    (folder/'tables'/'task_summary.tex').write_text(chr(10).join(lines)+chr(10))
    (folder/'FINAL_REPORT.md').write_text('# Phase 3 execution report\n\nStatus: '+status['status']+'\n\nCOMPLETED_SCOPED is not full theorem verification. See README for mathematical limitations. Cached or prior task results may be present in results; task_summary identifies this invocation. Missing raw GAP data must not be interpreted as a successful GAP run.\n')
    # Keep empty categories visible on GitHub.
    for p in folder.iterdir():
        if p.is_dir() and not any(p.iterdir()): (p/'.gitkeep').touch()
    files=sorted(p for p in folder.rglob('*') if p.is_file())
    (folder/'SHA256SUMS.txt').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(folder).as_posix()+'\n' for p in files))
    archive=folder.with_suffix('.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob('*')):
            if p.is_file(): z.write(p,p.relative_to(destination))
    with zipfile.ZipFile(archive) as z: assert z.testzip() is None
    return folder,archive
