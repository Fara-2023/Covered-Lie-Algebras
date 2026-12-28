"""Exact small-field Schur-cover checks for Theorems G and H.
Explicit central extensions are certified by the CE multiplier dimension.
No general classification or arbitrary-field claim is made.
"""
import itertools as it, pathlib, sys, json, os, subprocess, time, traceback, argparse, hashlib
from exact import Algebra
from run import run_gap, write_json, csvfile, atomic, structural, gap_command
ROOT=pathlib.Path(__file__).resolve().parents[1]
def case(name,p,n,b): return dict(id=name,p=p,n=n,brackets=b)
CASES=[(case('A2_F2',2,2,[]),case('H1_F2',2,3,[(0,1,2,1)])),(case('A2_F3',3,2,[]),case('H1_F3',3,3,[(0,1,2,1)])),(case('H1_F2',2,3,[(0,1,2,1)]),case('f23_F2',2,5,[(0,1,2,1),(0,2,3,1),(1,2,4,1)])),(case('A1_F2',2,1,[]),case('A1_F2',2,1,[])),(case('affine_F3',3,2,[(0,1,1,1)]),case('affine_F3',3,2,[(0,1,1,1)]))]
def rank(rows,p,n):
 a=[list(r) for r in rows]; k=0
 for j in range(n):
  i=next((i for i in range(k,len(a)) if a[i][j]%p),None)
  if i is None: continue
  a[k],a[i]=a[i],a[k]; a[k]=[x*pow(a[k][j]%p,-1,p)%p for x in a[k]]
  for i in range(len(a)):
   if i!=k:
    c=a[i][j];a[i]=[(x-c*y)%p for x,y in zip(a[i],a[k])]
  k+=1
 return k

def ce(A):
 p,n=A.p,A.n; pairs=list(it.combinations(range(n),2)); m=len(pairs)
 def wedge(x,y): return [(x[i]*y[j]-x[j]*y[i])%p for i,j in pairs]
 d2=[A.vec[A.br(A.e[i],A.e[j])] for i,j in pairs]; d3=[]
 for i,j,k in it.combinations(range(n),3):
  terms=[wedge(A.vec[A.br(A.e[i],A.e[j])],A.vec[A.e[k]]),wedge(A.vec[A.br(A.e[j],A.e[k])],A.vec[A.e[i]]),wedge(A.vec[A.br(A.e[k],A.e[i])],A.vec[A.e[j]])]
  d3.append([sum(t[l] for t in terms)%p for l in range(m)])
 r2=rank(d2,p,n);r3=rank(d3,p,m)
 for row in d3: assert all(sum(row[i]*d2[i][j] for i in range(m))%p==0 for j in range(n))
 epic=[x for x in range(A.N) if all(rank(d3+[wedge(A.vec[x],A.vec[y])],p,m)==r3 for y in A.e)]
 return dict(d2=d2,d3=d3,rank_d2=r2,rank_d3=r3,multiplier=m-r2-r3,epicenter=epic)
def orbit_signature(row):
 # Complete signature; order of records is immaterial, multiplicities are not.
 return (row['dimension'], tuple(row['representative']), row['orbit_size'],
         row['union_size'], row['cover'])

def compare_gap_python(g, r):
 for key in ('p','n','mu','automorphisms','subalgebras','vector_orbits','aut_order','subspaces'):
  assert g[key]==r[key], f'GAP/Python mismatch: {key}'
 assert sorted(map(orbit_signature,g['orbits']))==sorted(map(orbit_signature,r['orbits'])), 'GAP/Python subalgebra orbit mismatch'

def verify(base,cover,d,cmd,timeout):
 A,E=Algebra(base),Algebra(cover); p=A.p;n=A.n; C=ce(A); m=C['multiplier']; assert E.n==n+m
 proj=[A.ids[v[:n]] for v in E.vec]; K={x for x in range(E.N) if proj[x]==0}; Z={x for x in range(E.N) if all(E.br(x,y)==0 for y in E.e)}; D=E.span(E.br(x,y) for x,y in it.combinations(E.e,2)); assert K<=Z and K<=D
 assert all(proj[E.br(x,y)]==A.br(proj[x],proj[y]) for x,y in it.combinations(E.e,2))
 assert set(C['epicenter'])=={proj[x] for x in Z}
 a=A.run(); e=E.run(); write_json(d/'base_python.json',a);write_json(d/'cover_python.json',e);write_json(d/'homology.json',C)
 if cmd:
  for spec,r,sub in [(base,a,'base'),(cover,e,'cover')]:
   g=run_gap(cmd,spec,d/sub,timeout)
   write_json(d/sub/'gap.json',g)
   compare_gap_python(g,r)
 for r,sub in [(a,'base'),(e,'cover')]:
  csvfile(d/sub/'orbits.csv',r['orbits'],['dimension','representative','basis','orbit_size','union_size','cover'])
 section=[E.ids[v+(0,)*m] for v in A.vec]; induced={}; stabilizers=0
 for f in e['automorphisms']:
  if {f[x] for x in K}!=K: continue
  stabilizers+=1; q=tuple(proj[f[x]] for x in section); k=tuple(f[x] for x in sorted(K))
  if q in induced: assert induced[q]==k
  induced[q]=k
 assert set(induced)=={tuple(f) for f in a['automorphisms']}
 # Enumerate all kernel subspaces; compute tau and longest invariant chain.
 M=Algebra(case('kernel',p,m,[])); kv=sorted(K); idx={x:i for i,x in enumerate(kv)}; acts={tuple(idx[x] for x in f) for f in induced.values()}; levels,_=M.subalgebras(); invariant=[]; tau=m
 for j,L in enumerate(levels):
  for S in L:
   if len({f[x] for f in acts for x in S})==M.N: tau=min(tau,j)
   if all({f[x] for x in S}==S for f in acts): invariant.append(S)
 chain={}
 for S in sorted(invariant,key=len): chain[S]=max((v+1 for T,v in chain.items() if T<S),default=0)
 ell=max(chain.values()); capable=len(C['epicenter'])==1
 assert ell<=tau<=m
 if a['mu'] is not None:
  assert e['mu'] is not None and e['mu']<=a['mu']+m
  for row in a['orbits']:
   if row['cover']:
    pre={x for x in range(E.N) if proj[x] in row['representative']};assert len({f[x] for f in e['automorphisms'] for x in pre})==E.N
  ca=structural(A,a)['nilpotency_class']; cc=structural(E,e)['nilpotency_class']
  if ca is not None: assert ca<=cc<=ca+1<=a['mu']+1
 if capable:
  assert (a['mu'] is None)==(e['mu'] is None)
  if a['mu'] is not None: assert a['mu']+ell<=a['mu']+tau<=e['mu']<=a['mu']+m
 # H(i),(ii): all covering representatives; quotient by epicenter in non-capable case is not computed here.
 for row in a['orbits']:
  if row['cover']: assert capable==(set(row['representative'])&set(C['epicenter'])=={0})
 write_json(d/'module_actions.json',{'kernel_vectors':kv,'actions':sorted(acts),'invariant_subspaces':[sorted(s) for s in invariant]})
 return dict(case=base['id'],p=p,n=n,cover_dimension=E.n,multiplier=m,epicenter_dimension=len(A.basis(frozenset(C['epicenter']))),capable=capable,mu=a['mu'],mu_cover=e['mu'],aut_order=a['aut_order'],cover_aut_order=e['aut_order'],lifting_stabilizer=stabilizers,ell=ell,tau=tau,status='PASS' if cmd else 'PYTHON_ONLY')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--python-only',action='store_true');ap.add_argument('--force',action='store_true');ap.add_argument('--timeout',type=int,default=600);args=ap.parse_args(); out=ROOT/'results';out.mkdir(exist_ok=True);cmd=None if args.python_only else gap_command(); rows=[]
 (out/'status.json').unlink(missing_ok=True)
 version='Python only'
 if cmd:
  r=subprocess.run(cmd+['-q','-A','-c',r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'],capture_output=True,text=True,timeout=60)
  write_json(out/'gap_probe.json',dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,argv=r.args))
  assert r.returncode==0 and not r.stderr and r.stdout.startswith('GAP_VERSION=') and r.stdout.split('=',1)[1].strip(), 'GAP version probe failed; see results/gap_probe.json'
  version=r.stdout.split('=',1)[1].strip()
 for a,e in CASES:
  d=out/a['id'];d.mkdir(exist_ok=True);cp=d/'checkpoint.json'; fp=hashlib.sha256(json.dumps([a,e,version]).encode()+b''.join((ROOT/f).read_bytes() for f in ['python/phase2.py','python/exact.py','python/run.py','gap/exact.g'])).hexdigest();start=time.time()
  old=json.loads(cp.read_text()) if cp.exists() else {}
  if not args.force and old.get('fingerprint')==fp and old.get('row',{}).get('status')==('PASS' if cmd else 'PYTHON_ONLY') and bool(old.get('hashes')) and all((d/f).is_file() and hashlib.sha256((d/f).read_bytes()).hexdigest()==h for f,h in old.get('hashes',{}).items()): row=old['row']
  else:
   import shutil
   shutil.rmtree(d);d.mkdir();
   try: row=verify(a,e,d,cmd,args.timeout);atomic(d/'run.log','Completed all applicable assertions.\n')
   except Exception: row=dict(case=a['id'],status='FAILED');atomic(d/'run.log',traceback.format_exc())
   row['seconds']=round(time.time()-start,3);write_json(d/'summary.json',row);atomic(d/'summary.dat', '\n'.join(f'{k}={v}' for k,v in row.items())+'\n');write_json(cp,dict(fingerprint=fp,row=row,hashes={str(f.relative_to(d)):hashlib.sha256(f.read_bytes()).hexdigest() for f in d.rglob('*') if f.is_file() and f!=cp}))
  rows.append(row);print(row,flush=True)
 fields=list(dict.fromkeys(k for r in rows for k in r));csvfile(out/'summary.csv',rows,fields);write_json(out/'summary.json',rows);write_json(out/'status.json',dict(status='FAILED' if any(r['status']=='FAILED' for r in rows) else ('PYTHON_ONLY' if not cmd else 'PASS'),gap_version=version));return int(any(r['status']=='FAILED' for r in rows))
if __name__=='__main__': sys.exit(main())
