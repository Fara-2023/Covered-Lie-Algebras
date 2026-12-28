"""Real subprocess argv capture; no GAP mathematics or simulated live PASS."""
import ast
import json
import pathlib
import subprocess
import sys
import tempfile
ROOT=pathlib.Path(__file__).resolve().parents[1]
EXPECTED=r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'
def main():
    notebook=json.loads((ROOT/'CLA_Phase2_Run_All_Revised_v4.ipynb').read_text())
    sources={'notebook': ''.join(notebook['cells'][4]['source']),
             'phase2': (ROOT/'python/phase2.py').read_text(),
             'phase1_runner': (ROOT/'python/run.py').read_text()}
    with tempfile.TemporaryDirectory() as tmp:
        recorder=pathlib.Path(tmp)/'argv_recorder.py'
        recorder.write_text("import json,sys;print(json.dumps(sys.argv[1:]))")
        for name, source in sources.items():
            calls=[x for x in ast.walk(ast.parse(source)) if isinstance(x,ast.Call)
                   and isinstance(x.func,ast.Attribute) and x.func.attr=='run' and x.args
                   and any(isinstance(a,ast.Constant) and isinstance(a.value,str)
                           and 'GAPInfo.Version' in a.value for a in ast.walk(x.args[0]))]
            assert len(calls)==1, name
            call=calls[0]
            # Evaluate the actual source call with the recorder as executable.
            result=eval(compile(ast.Expression(call),'<probe>','eval'),
                        {'subprocess':subprocess,'cmd':[sys.executable,str(recorder)]})
            assert result.returncode==0 and not result.stderr
            actual=json.loads(result.stdout)
            assert actual==['-q','-A','-c',EXPECTED], (name,actual)
            assert chr(10) not in actual[-1] and chr(92)+'n' in actual[-1]
            print(name, 'ARGV_PASS', repr(actual[-1]))
    print('3/3 argument checks passed; no live GAP computation performed.')
if __name__=='__main__': main()
