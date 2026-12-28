"""Run GAP and independent Python oracle, compare complete finite data.
Each case is committed atomically; timeout/failure is never interpreted as infinity.
"""
import argparse, csv, hashlib, json, os, pathlib, shlex, shutil, subprocess, sys, time, zipfile
from exact import Algebra, Limit
from cases import CASES
ROOT=pathlib.Path(__file__).resolve().parents[1]
FILES=[ROOT/'gap/exact.g',ROOT/'python/exact.py',ROOT/'python/cases.py',pathlib.Path(__file__)]
def atomic(path,content):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp'); tmp.write_text(content,encoding='utf-8'); tmp.replace(path)
def write_json(path,d): atomic(path,json.dumps(d,indent=2,sort_keys=True)+'\n')
def csvfile(path,rows,fields):
    import io
    b=io.StringIO(); w=csv.DictWriter(b,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows);atomic(path,b.getvalue())
def gap_command():
    configured = shlex.split(os.environ.get('GAP_CMD',''))
    if configured:
        return configured
    found = shutil.which('gap')
    if found:
        return [found]
    for path in (pathlib.Path.home()/'anaconda3/envs/gap-env/bin/gap',
                 pathlib.Path.home()/'miniconda3/envs/gap-env/bin/gap'):
        if path.is_file() and os.access(path, os.X_OK):
            return [str(path)]
    return ['gap']
def run_gap(cmd,case,d,timeout):
    # GAP input is generated from trusted numeric case specification, no theorem prediction.
    d.mkdir(parents=True,exist_ok=True)
    driver=d/'run.g'
    gap_src=json.dumps('gap/exact.g')
    output=json.dumps(os.path.relpath(d/'gap_raw.txt',ROOT))
    terms=json.dumps(case['brackets'])
    text=f'Read({gap_src});;\ns:=OutputTextFile({output},false);;\nSetPrintFormattingStatus(s,false);;\nCLAExact({case["p"]},{case["n"]},{terms},s,2000000,100000);;\nCloseStream(s);;\nQUIT;\n'
    atomic(driver,text)
    raw=d/'gap_raw.txt'
    raw.unlink(missing_ok=True)
    try:
        pr=subprocess.run(cmd+['-q','-A','-b',str(driver)],cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=timeout)
        atomic(d/'gap.log',pr.stdout)
    except subprocess.TimeoutExpired as e:
        atomic(d/'gap.log',str(e.stdout or '')+'\nTIMEOUT\n');raise
    if pr.returncode or not raw.exists() or 'Error,' in pr.stdout or 'Syntax error' in pr.stdout:
        raise RuntimeError(f'GAP execution failed; see {d/"gap.log"}')
    atomic(d/'gap_raw.dat', raw.read_text())
    return parse_gap_raw(raw.read_text())

def parse_gap_raw(raw):
    lines=raw.splitlines()
    if not lines or lines[-1]!='DONE': raise RuntimeError('GAP completion marker missing')
    meta=[json.loads(l.split('|',1)[1]) for l in lines if l.startswith('META|')]
    assert len(meta)==1
    p,n,mu,order,nodes,levels,nsub,vos=meta[0]
    aut=[json.loads(l.split('|',1)[1]) for l in lines if l.startswith('AUT|')]
    orb=[json.loads(l.split('|',1)[1]) for l in lines if l.startswith('ORBIT|')]
    assert len(aut)==order and sum(r[2] for r in orb)==nsub
    return dict(p=p,n=n,mu=None if mu==-1 else mu,aut_order=order,aut_nodes=nodes,subspaces=levels,subalgebras=nsub,vector_orbits=vos,automorphisms=sorted(aut),orbits=[dict(dimension=r[0],representative=r[1],orbit_size=r[2],union_size=r[3],cover=r[4]) for r in orb],engine='GAP',status='exact')
def structural(A,r):
    aut=r['automorphisms']; full=frozenset(range(A.N)); zero=frozenset([0])
    def bracket_space(X,Y): return A.span(A.br(x,y) for x in A.basis(X) for y in A.basis(Y))
    chain=[full]; nxt=bracket_space(full,full)
    while nxt and nxt!=chain[-1]:
        chain.append(nxt)
        if nxt==zero: break
        nxt=bracket_space(full,nxt)
    c=len(chain)-1 if chain[-1]==zero else None
    W=frozenset(x for x in full if all(A.br(x,y)==0 for y in A.e))
    def qcoset(x,S): return min(A.add(x,y) for y in S)
    out={'nilpotency_class':c,'center_dimension':len(A.basis(W)),'derived_dimension':len(A.basis(bracket_space(full,full)))}
    if c is not None and r['mu'] is not None: assert c<=r['mu']
    if c==2:
        allq={qcoset(x,W) for x in full}
        for s in r['orbits']:
            S=s['representative']
            cent={a[x] for a in aut for x in S if x in W}
            quotient={qcoset(a[x],W) for a in aut for x in S}
            criterion=s['dimension']<A.n and cent==W and quotient==allq
            assert criterion==s['cover']
        out['theorem_B_orbit_criterion']='verified_all_subalgebra_orbits_using_induced_actions'
        def line(x,J): return min(qcoset(A.scale(t,x),J) for t in range(1,A.p))
        def transitive(I,J):
            x=min(I-J)
            return {line(a[x],J) for a in aut}=={line(y,J) for y in I-J}
        out['theorem_A_vi']=((r['mu']==2)==(W==bracket_space(full,full) and transitive(W,zero) and transitive(full,W)))
        assert out['theorem_A_vi']
        if r['mu']==2:
            for row in r['orbits']:
                if row['cover'] and row['dimension']==2:
                    assert bracket_space(frozenset(row['representative']),frozenset(row['representative']))==zero
    if c is not None and c>=1 and r['mu']==c:
        # Check upper/lower central coincidence and projective transitivity on each layer.
        upper=[zero]
        for _ in range(c):
            upper.append(frozenset(x for x in full if all(A.br(x,y) in upper[-1] for y in A.e)))
        assert upper==list(reversed(chain))
        for I,J in zip(chain,chain[1:]):
            def line(x): return min(qcoset(A.scale(t,x),J) for t in range(1,A.p))
            lines={line(x) for x in I-J}; x=min(I-J)
            assert {line(a[x]) for a in aut}==lines
        out['theorem_A_v']='verified_central_series_and_line_transitivity'
    return out
def fingerprint(case,version):
    h=hashlib.sha256(json.dumps([case,version],sort_keys=True).encode())
    for f in FILES: h.update(f.read_bytes())
    return h.hexdigest()
def execute(case,d,cmd,version,timeout,force=False):
    d.mkdir(parents=True,exist_ok=True); fp=fingerprint(case,version); cp=d/'checkpoint.json'
    if cp.exists() and not force:
        old=json.loads(cp.read_text())
        if old.get('fingerprint')==fp and old.get('status')=='PASS':
            if all((d/f).exists() and hashlib.sha256((d/f).read_bytes()).hexdigest()==h for f,h in old['artifacts'].items()):
                return old['summary']
    cp.unlink(missing_ok=True)
    # Clear stale outputs so failure never looks like an old exact computation.
    for f in ('python.json','gap.json','gap_raw.txt','gap.log','orbits.csv','run.g'): (d/f).unlink(missing_ok=True)
    start=time.monotonic()
    try:
        A=Algebra(case); py=A.run(); write_json(d/'python.json',py)
        gap=run_gap(cmd,case,d,timeout) if version else None
        struct=structural(A,py)
        assert py['mu']==case['expected'], 'paper prediction mismatch'
        if gap:
            for key in ('p','n','mu','aut_order','subspaces','subalgebras','vector_orbits','automorphisms'): assert py[key]==gap[key],key
            keys=('dimension','representative','orbit_size','union_size','cover')
            def norm(rows): return sorted(tuple(tuple(r[k]) if isinstance(r[k],list) else r[k] for k in keys) for r in rows)
            assert norm(py['orbits'])==norm(gap['orbits']),'orbit partition'
            write_json(d/'gap.json',gap)
        csvfile(d/'orbits.csv',py['orbits'],['dimension','representative','basis','orbit_size','union_size','cover'])
        summary=dict(case=case['id'],p=case['p'],n=case['n'],mu=py['mu'],expected=case['expected'],aut_order=py['aut_order'],subalgebras=py['subalgebras'],subalgebra_orbits=len(py['orbits']),gl_crosscheck=py['unpruned_gl_verified'],reference=case['reference'],status='PASS' if gap else 'PYTHON_ONLY',gap_version=version,seconds=round(time.monotonic()-start,3),structural=struct)
        artifacts={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in d.iterdir() if f.is_file() and f!=cp}
        write_json(cp,dict(fingerprint=fp,status=summary['status'],summary=summary,artifacts=artifacts)); return summary
    except Exception as e:
        summary=dict(case=case['id'],p=case['p'],n=case['n'],status='FAILED',error=repr(e),reference=case['reference'])
        write_json(cp,dict(fingerprint=fp,status='FAILED',summary=summary)); return summary
def package(out,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    tmp=target.with_suffix('.tmp')
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.rglob('*')):
            if f.is_file() and f not in (target,tmp) and f.suffix not in ('.zip','.tmp'): z.write(f,f.relative_to(out))
    tmp.replace(target)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--case',action='append',choices=[c['id'] for c in CASES]);ap.add_argument('--output',default=str(ROOT/'results'));ap.add_argument('--force',action='store_true');ap.add_argument('--allow-python-only',action='store_true');ap.add_argument('--timeout',type=int,default=120);ap.add_argument('--no-zip',action='store_true'); args=ap.parse_args()
    out=pathlib.Path(args.output).resolve();out.mkdir(parents=True,exist_ok=True);cmd=gap_command();version=None
    try:
        pr=subprocess.run(cmd+['-q','-A','-c',r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'],capture_output=True,text=True,timeout=60)
        write_json(out/'gap_probe.json',dict(returncode=pr.returncode,stdout=pr.stdout,stderr=pr.stderr,argv=pr.args))
        version=next(l.split('=',1)[1] for l in pr.stdout.splitlines() if l.startswith('GAP_VERSION='))
        if pr.returncode or 'Error,' in pr.stderr or 'Error,' in pr.stdout: version=None
    except (OSError,StopIteration,subprocess.TimeoutExpired): pass
    if not version and not args.allow_python_only: raise SystemExit('GAP unavailable: install GAP or specify GAP_CMD; Python-only mode requires explicit flag.')
    # An output directory represents one run selection; case checkpoints remain reusable.
    cases=[c for c in CASES if not args.case or c['id'] in args.case]
    write_json(out/'environment.json',dict(gap_version=version,python=sys.version,gap_command=cmd,selected=[c['id'] for c in cases]))
    summaries=[]
    for c in cases:
        s=execute(c,out/c['id'],cmd,version,args.timeout,args.force); summaries.append(s);print(s['case'],s['status'],s.get('mu'),s.get('error',''),flush=True)
    write_json(out/'summary.json',summaries)
    fields=['case','p','n','mu','expected','aut_order','subalgebras','subalgebra_orbits','gl_crosscheck','reference','status','gap_version','seconds','error']
    # 'infinity' is only used for an exact completed no-cover result.
    rows=[{**s,'mu':('infinity' if s.get('mu') is None else s['mu'])} if s['status'] in ('PASS','PYTHON_ONLY') else s for s in summaries]
    for row in rows:
        if 'expected' in row and row['expected'] is None: row['expected']='infinity'
    csvfile(out/'summary.csv',rows,fields)
    if not args.no_zip: package(out,out/'results.zip')
    return int(any(s['status']=='FAILED' for s in summaries))
if __name__=='__main__': raise SystemExit(main())
