"""Explicit no-kernel fallback: execute Python code cells in one fresh process.
This is not Jupyter kernel execution. Outputs and status are recorded honestly.
No magics are supported; notebooks in this project use plain Python.
"""
import contextlib, io, json, pathlib, sys, traceback
def execute(source,destination):
    source=pathlib.Path(source); dest=pathlib.Path(destination)
    nb=json.loads(source.read_text()); namespace={'__name__':'__main__'}
    nb['metadata']['execution_backend']='plain_python_cells_no_jupyter_kernel'
    count=0; failed=False
    for cell in nb['cells']:
        if cell['cell_type']!='code': continue
        cell['outputs']=[]; count+=1;cell['execution_count']=count
        stdout=io.StringIO();stderr=io.StringIO()
        with contextlib.redirect_stdout(stdout),contextlib.redirect_stderr(stderr):
            try: exec(compile(''.join(cell['source']),str(source)+f':cell{count}','exec'),namespace)
            except BaseException as exc:
                failed=True; err=dict(output_type='error',ename=type(exc).__name__,evalue=str(exc),traceback=traceback.format_exc().splitlines())
        if stdout.getvalue(): cell['outputs'].append(dict(output_type='stream',name='stdout',text=stdout.getvalue()))
        if stderr.getvalue(): cell['outputs'].append(dict(output_type='stream',name='stderr',text=stderr.getvalue()))
        if failed: cell['outputs'].append(err);break
    dest.write_text(json.dumps(nb,indent=2)+'\n')
    return int(failed)
if __name__=='__main__': raise SystemExit(execute(*sys.argv[1:]))
