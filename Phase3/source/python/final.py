import itertools as it, pathlib, sys, json, subprocess, traceback, hashlib, argparse, time
from exact import Algebra
from run import run_gap, gap_command, write_json, csvfile, structural, package
from phase2 import ce, compare_gap_python, verify, rank
ROOT=pathlib.Path(__file__).resolve().parents[1]
def spec(id,p,n,b,mu=None): return dict(id=id,p=p,n=n,brackets=b,expected=mu)
def free2(d,p): return spec(f'f{d}2_F{p}',p,d+d*(d-1)//2,[(i,j,d+k,1) for k,(i,j) in enumerate(it.combinations(range(d),2))])
def exact(s,out,cmd):
 A=Algebra(s);r=A.run();write_json(out/'python.json',r)
 if cmd:
  g=run_gap(cmd,s,out,600);compare_gap_python(g,r);write_json(out/'gap.json',g)
 return A,r

def structural_case(out,cmd):
 s=spec('H1_A1_F3',3,4,[(0,1,2,1)],3); A,r=exact(s,out,cmd);assert r['mu']==3
 autos=r['automorphisms']; levels,subs=A.subalgebras(); inv=[S for k,S in subs if all({a[x] for x in S}==S for a in autos)]; chain={}
 for S in sorted(inv,key=len):chain[S]=max((v+1 for T,v in chain.items() if T<S),default=0)
 ell=max(chain.values());assert ell<=r['mu']; rows=[]
 for o in r['orbits']:
  if o['cover']:
   S=set(o['representative']);core=set.intersection(*({a[x] for x in S} for a in autos));rows.append(dict(dimension=o['dimension'],core_dimension=len(A.basis(frozenset(core))),orbit_size=o['orbit_size']))
 return dict(mu=r['mu'],chief_length=ell,characteristic_subspaces=[sorted(s) for s in inv],covering_cores=rows,structural=structural(A,r))
def class2(out,cmd):
 # Exact rank spectrum of the explicit block construction; lower bound is theoretical.
 rows=[]
 for p in (2,3,5):
  for d in range(2,15):
   m=d//2;k=m.bit_length();blocks=[2**i for i in range(k-1)];blocks.append(m-sum(blocks)); mats=[]
   for coeff in it.product(range(p),repeat=k):
    M=[[0]*d for _ in range(d)];j=0
    for c,b in zip(coeff,blocks):
     for _ in range(b):M[j][j+1]=c;M[j+1][j]=-c;j+=2
    mats.append(rank(M,p,d))
   assert set(mats)==set(range(0,2*m+1,2));rows.append(dict(p=p,d=d,blocks=blocks,ranks=sorted(set(mats)),constructed_dimension=k+1))
 A,r=exact(free2(3,2),out,cmd);assert r['mu']==2;structural(A,r)
 return dict(rank_constructions=rows,exact_mu=r['mu'],minimal_orbits=[o for o in r['orbits'] if o['cover'] and o['dimension']==2])
def higher(out,cmd):
 # Binary quadratic module: exhaustive GL2 action, determinant twist.
 rows=[]
 for p in (2,3,5,7):
  V=list(it.product(range(p),repeat=3));G=[(a,b,c,d) for a,b,c,d in it.product(range(p),repeat=4) if (a*d-b*c)%p]
  def act(g,v):
   a,b,c,d=g;x,y,z=v;D=a*d-b*c
   return tuple(t%p for t in (D*(a*a*x+a*c*y+c*c*z),D*(2*a*b*x+(a*d+b*c)*y+2*c*d*z),D*(b*b*x+b*d*y+d*d*z)))
  unseen=set(V);orbits=[]
  while unseen:
   v=min(unseen);O={act(g,v) for g in G};unseen-=O;orbits.append(O)
  A=Algebra(spec('module',p,3,[])) if p**3<=128 else None
  # All lines and planes via normals, no full algebra enumeration.
  lines={frozenset(tuple(c*x%p for x in v) for c in range(p)) for v in V if any(v)}
  planes={frozenset(v for v in V if sum(a*b for a,b in zip(v,w))%p==0) for w in V if any(w)}
  tau=next(k for k,Ss in [(1,lines),(2,planes),(3,[set(V)])] if any(all(S&O for O in orbits) for S in Ss));assert tau==2
  rows.append(dict(p=p,orbit_sizes=sorted(map(len,orbits)),tau=tau))
 return dict(central_module=rows,scope='central module only; full f24 and imperfect fields not independently checked')
def extensions(out,cmd):
 # Explicit GF(2^d) arithmetic, restriction of scalars bracket identities on basis.
 rows=[]
 for d,poly in [(2,7),(3,11),(4,19)]:
  q=1<<d
  def mul(a,b):
   r=0
   while b:
    if b&1:r^=a
    b>>=1;a<<=1
    if a&q:a^=poly
   return r
  assert all(any(mul(a,b)==1 for b in range(1,q)) for a in range(1,q))
  B=[tuple((1<<j) if i==k else 0 for i in range(5)) for k in range(5) for j in range(d)]
  def br(x,y):return (0,0,mul(x[0],y[1])^mul(x[1],y[0]),mul(x[0],y[2])^mul(x[2],y[0]),mul(x[1],y[2])^mul(x[2],y[1]))
  def bits(v):return [(x>>j)&1 for x in v for j in range(d)]
  for x,y,z in it.combinations(B,3):assert all(a^b^c==0 for a,b,c in zip(br(br(x,y),z),br(br(y,z),x),br(br(z,x),y)))
  D=[br(x,y) for x,y in it.combinations(B,2)];r2=rank(list(map(bits,D)),2,5*d);r3=rank([bits(br(x,y)) for x in B for y in D],2,5*d);assert (r2,r3)==(3*d,2*d)
  rows.append(dict(degree=d,polynomial_bits=poly,dimension=5*d,layers=[5*d-r2,r2-r3,r3],theoretical_mu=3))
 return dict(rows=rows,scope='Jacobi and layer dimensions verified; covering dimension theoretical, not exhaustive')
def semisimple(out,cmd):
 rows=[]
 for p in (3,5):
  A,r=exact(spec(f'sl2_F{p}',p,3,[(0,1,1,2),(0,2,2,-2),(1,2,0,1)]),out/f'F{p}',cmd);rows.append(dict(p=p,mu=r['mu'],aut_order=r['aut_order'],orbits=r['orbits']))
 return dict(rows=rows,scope='finite-field contrasts only; Theorem F characteristic-zero assertions not tested')
def schur(out,cmd):
 # A3 cover dimension 6, exhaustive oracle within vector budget.
 (out/'A3_cover').mkdir(parents=True,exist_ok=True);a=spec('A3_F2',2,3,[]);e=free2(3,2);r=verify(a,e,out/'A3_cover',cmd,600);assert r['mu']==1 and r['mu_cover']==2 and r['multiplier']==3
 # H(2) has nonzero epicenter; compute CE without exhaustive automorphism search.
 A=Algebra(spec('H2_F2',2,5,[(0,1,4,1),(2,3,4,1)]));h=ce(A);assert h['epicenter']==[0,A.e[4]]
 return dict(schur=r,H2_homology=h,H2_quotient_theoretical_mu=1,scope='H2 epicenter computed; quotient bound and larger multiplier examples not independently enumerated')
TASKS=[structural_case,class2,higher,extensions,semisimple,schur]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('task',type=int,choices=range(7));ap.add_argument('--python-only',action='store_true');ap.add_argument('--force',action='store_true');a=ap.parse_args();cmd=None if a.python_only else gap_command();version='Python only';out=ROOT/'results';out.mkdir(exist_ok=True)
 if cmd:
  r=subprocess.run(cmd+['-q','-A','-c',r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'],capture_output=True,text=True,timeout=60);write_json(out/'gap_probe.json',dict(argv=r.args,stdout=r.stdout,stderr=r.stderr,returncode=r.returncode));assert r.returncode==0 and r.stdout.startswith('GAP_VERSION=') and not r.stderr;version=r.stdout.strip()
 rows=[]
 for i in ([a.task] if a.task else range(1,7)):
  d=out/f'{i:02d}';d.mkdir(exist_ok=True);cp=d/'checkpoint.json';fp=hashlib.sha256((version+str(i)).encode()+b''.join(p.read_bytes() for p in sorted((ROOT/'python').glob('*.py')))+(ROOT/'gap/exact.g').read_bytes()).hexdigest()
  try:
   old=json.loads(cp.read_text()) if cp.exists() else {};result=d/'result.json'
   if not a.force and old.get('fingerprint')==fp and old.get('status')=='COMPLETED_SCOPED' and result.exists() and old.get('sha256')==hashlib.sha256(result.read_bytes()).hexdigest():row=old
   else:
    (d/'error.log').unlink(missing_ok=True);result.unlink(missing_ok=True);write_json(result,TASKS[i-1](d,cmd));row=dict(task=i,status='COMPLETED_SCOPED',fingerprint=fp,sha256=hashlib.sha256(result.read_bytes()).hexdigest(),engine=version)
   write_json(cp,row)
  except Exception as e:
   (d/'error.log').write_text(traceback.format_exc());row=dict(task=i,status='FAILED',error=repr(e));write_json(cp,row)
  rows.append(row);print(row,flush=True)
 csvfile(out/'summary.csv',rows,['task','status','engine','error']);write_json(out/'summary.json',rows);package(ROOT,ROOT.parent/f'CLA_Phase3_Results_{a.task}_{time.time_ns()}.zip');return int(any(r['status']=='FAILED' for r in rows))
if __name__=='__main__':sys.exit(main())
