"""Execute all five notebooks (fresh kernel per notebook), collect, package."""
import csv, json, pathlib, sys, zipfile, subprocess, os
from run import ROOT, atomic, write_json, csvfile
STAGES=['01_setup','02_automorphisms','03_subalgebra_orbits','04_main_results','05_regression']
def master():
    script_mode=os.environ.get('CLA_NOTEBOOK_MODE')=='script'
    if not script_mode:
        import nbformat
        from nbclient import NotebookClient
    aggregate=ROOT/'aggregate';aggregate.mkdir(exist_ok=True)
    # Failed runs must not leave an old success package.
    (ROOT/'Covered_Lie_Algebras_GAP_Results.zip').unlink(missing_ok=True)
    (aggregate/'summary.json').unlink(missing_ok=True)
    (aggregate/'summary.csv').unlink(missing_ok=True)
    stage_status=[]
    for stage in STAGES:
        folder=ROOT/stage; dest=folder/'executed.ipynb'
        dest.unlink(missing_ok=True)
        source=folder/(stage+'.ipynb')
        try:
            if script_mode:
                subprocess.run([sys.executable,str(ROOT/'python/execute_cells.py'),str(source),str(dest)],cwd=folder,check=True)
            else:
                nb=nbformat.read(source,as_version=4)
                try:
                    NotebookClient(nb,timeout=None,kernel_name='cla-phase1',resources={'metadata':{'path':str(folder)}}).execute()
                finally: nbformat.write(nb,dest)
            stage_status.append(dict(stage=stage,status='PASS',backend='plain_python_cells' if script_mode else 'jupyter_kernel'))
        except Exception as exc:
            stage_status.append(dict(stage=stage,status='FAILED',error=str(exc)))
            raise
        finally:
            write_json(aggregate/'notebook_status.json',stage_status)
    allrows=[]
    for stage in STAGES[1:]:
        allrows+=json.loads((ROOT/stage/'results/summary.json').read_text())
    assert len({r['case'] for r in allrows})==len(allrows)
    from cases import CASES
    assert {r['case'] for r in allrows}=={c['id'] for c in CASES}
    assert all(r['status']=='PASS' for r in allrows)
    write_json(aggregate/'summary.json',allrows)
    fields=['case','p','n','mu','expected','aut_order','subalgebras','subalgebra_orbits','gl_crosscheck','reference','status','gap_version','seconds']
    csvfile(aggregate/'summary.csv',[{**r,'mu':'infinity' if r['mu'] is None else r['mu'],'expected':'infinity' if r['expected'] is None else r['expected']} for r in allrows],fields)
    target=ROOT/'Covered_Lie_Algebras_GAP_Results.zip'
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED) as z:
        for stage in STAGES:
            for f in sorted((ROOT/stage).rglob('*')):
                if f.is_file() and f.suffix not in ('.zip','.tmp','.pyc'): z.write(f,f.relative_to(ROOT))
        for f in sorted(aggregate.iterdir()):
            if f.is_file(): z.write(f,f.relative_to(ROOT))
        for d in ('gap','python'):
            for f in sorted((ROOT/d).glob('*')):
                if f.is_file(): z.write(f,f.relative_to(ROOT))
    with zipfile.ZipFile(target) as z: assert z.testzip() is None
    return target
if __name__=='__main__': print(master())
