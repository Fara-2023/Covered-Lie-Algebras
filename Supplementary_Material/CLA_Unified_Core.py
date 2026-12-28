"""Unified independent prime-field oracle derived from the archived CLA three-phase sources.
No third-party Python dependencies. GAP is optional and requires the companion exact.g.
None denotes no proper covering subalgebra after a complete enumeration.
Resource-limit exceptions are not nonexistence certificates.
"""
import itertools as it, pathlib, sys, json, os, subprocess, time, traceback, argparse, hashlib, csv, shlex, shutil
ROOT=pathlib.Path(__file__).resolve().parent

"""Independent prime-field exhaustive oracle. No paper formula used in search."""
from itertools import product, combinations
from functools import lru_cache
from collections import Counter
from math import prod

class Limit(Exception): pass

class Algebra:
    def __init__(self, case):
        self.p=case['p']; self.n=case['n']; self.case=case
        p,n=self.p,self.n
        if p<2 or any(p%d==0 for d in range(2,int(p**.5)+1)): raise ValueError("prime fields only")
        if n<0 or p**n>128: raise Limit("vector-space budget (128)")
        self.vec=list(product(range(p),repeat=n)); self.ids={v:i for i,v in enumerate(self.vec)}
        self.N=len(self.vec); self.zero=0
        self.e=[self.ids[tuple(int(i==j) for j in range(n))] for i in range(n)]
        self.tbl={}
        for i,j,k,c in case['brackets']:
            if not 0<=i<j<n or not 0<=k<n: raise ValueError("bad bracket index")
            v=list(self.tbl.get((i,j),(0,)*n)); v[k]=(v[k]+c)%p; self.tbl[i,j]=tuple(v)
        self.add=lru_cache(None)(self.add); self.scale=lru_cache(None)(self.scale); self.br=lru_cache(None)(self.br)
        self.validate()
    def add(self,x,y): return self.ids[tuple((a+b)%self.p for a,b in zip(self.vec[x],self.vec[y]))]
    def scale(self,c,x): return self.ids[tuple(c*a%self.p for a in self.vec[x])]
    def br(self,x,y):
        a,b=self.vec[x],self.vec[y]; z=[0]*self.n
        for (i,j),v in self.tbl.items():
            c=a[i]*b[j]-a[j]*b[i]
            if c:
                for k,t in enumerate(v): z[k]+=c*t
        return self.ids[tuple(t%self.p for t in z)]
    def validate(self):
        for x in self.e:
            assert self.br(x,x)==0
        for x,y,z in combinations(self.e,3):
            assert self.add(self.add(self.br(self.br(x,y),z),self.br(self.br(y,z),x)),self.br(self.br(z,x),y))==0,"Jacobi"
    def extend(self,S,x):
        return frozenset(self.add(y,self.scale(c,x)) for y in S for c in range(self.p))
    def span(self,vs):
        S=frozenset([0])
        for x in vs:
            if x not in S: S=self.extend(S,x)
        return S
    def basis(self,S):
        R=frozenset([0]); B=[]
        for x in sorted(S):
            if x not in R: B.append(x); R=self.extend(R,x)
        assert R==S
        return B
    def image(self,x,cols):
        z=0
        for c,y in zip(self.vec[x],cols): z=self.add(z,self.scale(c,y))
        return z
    def verify(self,cols):
        return len(self.span(cols))==self.N and all(self.br(cols[i],cols[j])==self.image(self.br(self.e[i],self.e[j]),cols) for i,j in combinations(range(self.n),2))
    def automorphisms(self,max_nodes=2_000_000,use_words=True):
        # Only certified identities e_k = c*[e_i,e_j] are used to force images.
        # Every invertible bracket-preserving map must satisfy these identities.
        forced={}
        if use_words:
            for k in range(self.n):
                for i,j in combinations(range(k),2):
                    b=self.br(self.e[i],self.e[j])
                    for c in range(1,self.p):
                        if self.scale(c,b)==self.e[k]: forced[k]=(i,j,c); break
                    if k in forced: break
        out=[]; nodes=0
        def rec(cols,S):
            nonlocal nodes
            k=len(cols)
            if k==self.n:
                if self.verify(cols): out.append(tuple(self.image(x,cols) for x in range(self.N)))
                return
            candidates=[self.scale(forced[k][2],self.br(cols[forced[k][0]],cols[forced[k][1]]))] if k in forced else range(1,self.N)
            for x in candidates:
                nodes+=1
                if nodes>max_nodes: raise Limit("automorphism search node limit")
                if x in S: continue
                D=cols+[x]
                # Check every relation supported on assigned columns.
                if any(not any(self.vec[self.br(self.e[i],self.e[j])][k+1:]) and self.br(D[i],D[j])!=self.image(self.br(self.e[i],self.e[j]),D) for i,j in combinations(range(k+1),2)): continue
                rec(D,self.extend(S,x))
        rec([],frozenset([0]))
        assert len(set(out))==len(out) and tuple(range(self.N)) in out
        return out,nodes
    def subalgebras(self,max_spaces=100000):
        # Enumerate every subspace by adjoining vectors, then closure on basis pairs.
        levels=[{frozenset([0])}]
        for k in range(self.n):
            nxt=set()
            for S in levels[-1]:
                remaining=set(range(self.N))-S
                while remaining:
                    x=min(remaining); T=self.extend(S,x); nxt.add(T); remaining.difference_update(T)
                    if len(nxt)>max_spaces: raise Limit("subspace count limit")
            levels.append(nxt)
        sub=[]
        for k,L in enumerate(levels):
            for S in sorted(L,key=lambda s:tuple(sorted(s))):
                B=self.basis(S)
                if all(self.br(x,y) in S for x,y in combinations(B,2)): sub.append((k,S))
        return levels,sub
    def group_verify(self,autos):
        # Faithful permutations on ALL vectors; greedily generate a subgroup.
        identity=tuple(range(self.N)); known={identity}; generators=[]; target=set(autos)
        for a in autos:
            if a in known: continue
            generators.append(a); frontier=list(known)
            while frontier:
                b=frontier.pop()
                for g in generators:
                    c=tuple(g[i] for i in b)
                    assert c in target,"enumeration not closed"
                    if c not in known: known.add(c); frontier.append(c)
        assert known==target
        return len(generators)
    def run(self):
        autos,nodes=self.automorphisms()
        ng=self.group_verify(autos)
        # Independent unpruned GL enumeration for small enough ambient GL.
        gl=prod(self.N-self.p**i for i in range(self.n))
        cross=False
        if gl<=100000:
            brute=[]
            def rec(cols,S):
                if len(cols)==self.n:
                    if self.verify(cols): brute.append(tuple(self.image(x,cols) for x in range(self.N)))
                else:
                    for x in range(1,self.N):
                        if x not in S: rec(cols+[x],self.extend(S,x))
            rec([],frozenset([0]))
            assert set(brute)==set(autos); cross=True
        levels,sub=self.subalgebras()
        vos,rows=ComputeOrbits(self,autos,sub)
        mu=ComputeCoveringDimension(rows)
        return dict(case=self.case['id'],p=self.p,n=self.n,mu=mu,aut_order=len(autos),aut_nodes=nodes,aut_generators=ng,gl_order=gl,unpruned_gl_verified=cross,subspaces=[len(x) for x in levels],subalgebras=len(sub),vector_orbits=sorted(map(len,vos)),orbits=rows,automorphisms=[list(a) for a in sorted(autos)],status="exact",engine="python")


def ComputeOrbits(self, autos, sub):
    # Vector orbit partition, used to test coverage independently of the union.
    unseen=set(range(self.N)); vos=[]
    while unseen:
        x=min(unseen); O={a[x] for a in autos}; unseen-=O; vos.append(O)
    rows=[]; unseen={S for k,S in sub}
    index={S:k for k,S in sub}
    while unseen:
        S=min(unseen,key=lambda s:(len(s),tuple(sorted(s))))
        O={frozenset(a[x] for x in S) for a in autos}
        assert O<=unseen and all(index[T]==index[S] for T in O)
        unseen-=O; union=set().union(*O)
        hit=all(S&v for v in vos); assert hit==(len(union)==self.N)
        k=index[S]; cover=k<self.n and hit
        rows.append(dict(dimension=k, representative=sorted(S),
                         basis=[list(self.vec[x]) for x in self.basis(S)],
                         orbit_size=len(O), union_size=len(union),
                         cover=cover))
    assert sum(r['orbit_size'] for r in rows)==len(sub)
    return vos, rows

def ComputeCoveringDimension(rows):
    return min((r["dimension"] for r in rows if r["cover"]), default=None)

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
    gap_src=json.dumps(str(ROOT/'gap'/'exact.g'))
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

def case(name,p,n,b): return dict(id=name,p=p,n=n,brackets=b)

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
 A,E=Algebra(base),Algebra(cover); p=A.p;n=A.n; C=ce(A); m=C['multiplier']; assert E.p==p and E.n==n+m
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
 induced,stabilizers,kv=ComputeMultiplierAction(A,E,a,e,proj,K,m)
 M=Algebra(case('kernel',p,m,[])); idx={x:i for i,x in enumerate(kv)}
 acts={tuple(idx[x] for x in f) for f in induced.values()}
 ell,tau,invariant=ComputeModuleBounds(M,acts); capable=len(C['epicenter'])==1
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

def longest_chain(invariant):
    h={}
    for S in sorted(invariant,key=len):
        h[S]=max((v+1 for T,v in h.items() if T<S),default=0)
    return max(h.values(),default=0)

def ComputeCharacteristicChains(L,catalog):
    _,subs=L.subalgebras()
    A=catalog['automorphisms']
    invariant=[S for _,S in subs if all({a[x] for x in S}==S for a in A)]
    return longest_chain(invariant),invariant

def ComputeMultiplierAction(A,E,a,e,proj,K,m):
    section=[E.ids[v+(0,)*m] for v in A.vec]
    induced={}; stabilizers=0; kv=sorted(K)
    for f in e['automorphisms']:
        if {f[x] for x in K}!=K: continue
        stabilizers+=1
        q=tuple(proj[f[x]] for x in section)
        k=tuple(f[x] for x in kv)
        if q in induced: assert induced[q]==k
        induced[q]=k
    assert set(induced)=={tuple(f) for f in a['automorphisms']}
    return induced,stabilizers,kv

def ComputeModuleBounds(M,actions):
    assert actions and tuple(range(M.N)) in actions
    levels,_=M.subalgebras(); invariant=[]; tau=M.n
    for j,L in enumerate(levels):
        for S in L:
            if len({f[x] for f in actions for x in S})==M.N: tau=min(tau,j)
            if all({f[x] for x in S}==S for f in actions): invariant.append(S)
    ell=longest_chain(invariant)
    assert ell<=tau<=M.n
    return ell,tau,invariant

def spec(id,p,n,b,mu=None): return dict(id=id,p=p,n=n,brackets=b,expected=mu)

def free2(d,p): return spec(f'f{d}2_F{p}',p,d+d*(d-1)//2,[(i,j,d+k,1) for k,(i,j) in enumerate(it.combinations(range(d),2))])

def exact(s,out,cmd):
 A=Algebra(s);r=A.run();write_json(out/'python.json',r)
 if cmd:
  g=run_gap(cmd,s,out,600);compare_gap_python(g,r);write_json(out/'gap.json',g)
 return A,r

def structural_case(out,cmd):
 s=spec('H1_A1_F3',3,4,[(0,1,2,1)],3); A,r=exact(s,out,cmd);assert r['mu']==3
 autos=r['automorphisms']; ell,inv=ComputeCharacteristicChains(A,r);assert ell<=r['mu']; rows=[]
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

def spec1(id,p,n,brackets,expected,ref):
    return dict(id=id,p=p,n=n,brackets=brackets,expected=expected,reference=ref)

PHASE1_CASES=[
spec1('zero_F2',2,0,[],None,'definition'),
spec1('A1_F2',2,1,[],None,'definition'),
spec1('A2_F2',2,2,[],1,'Example abelian'),
spec1('A2_F3',3,2,[],1,'Example abelian'),
spec1('A3_F2',2,3,[],1,'Example abelian'),
spec1('H1_F2',2,3,[(0,1,2,1)],2,'C(i), A(vi), B'),
spec1('H1_F3',3,3,[(0,1,2,1)],2,'C(i), A(vi), B'),
spec1('H1_A1_F2',2,4,[(0,1,2,1)],3,'C(ii), B'),
spec1('H1_H1_F2',2,6,[(0,1,2,1),(3,4,5,1)],4,'Theorem B direct-sum example'),
spec1('f23_F2',2,5,[(0,1,2,1),(0,2,3,-1),(1,2,4,-1)],3,'D(ii), E(i), A(v)'),
spec1('filiform4_F2',2,4,[(0,1,2,1),(0,2,3,1)],None,'E(i) negative case'),
spec1('affine2_F3',3,2,[(0,1,1,1)],None,'negative nonnilpotent test'),
]
PHASE2_CASES=[(case('A2_F2',2,2,[]),case('H1_F2',2,3,[(0,1,2,1)])),(case('A2_F3',3,2,[]),case('H1_F3',3,3,[(0,1,2,1)])),(case('H1_F2',2,3,[(0,1,2,1)]),case('f23_F2',2,5,[(0,1,2,1),(0,2,3,1),(1,2,4,1)])),(case('A1_F2',2,1,[]),case('A1_F2',2,1,[])),(case('affine_F3',3,2,[(0,1,1,1)]),case('affine_F3',3,2,[(0,1,1,1)]))]

TASKS=[structural_case,class2,higher,extensions,semisimple,schur]

def Main(out,cmd=None,phases=(1,2,3)):
    out=pathlib.Path(out).resolve(); out.mkdir(parents=True,exist_ok=True)
    # Each completed case has independent output; failures never yield infinity.
    if cmd:
        probe=subprocess.run(cmd+['-q','-A','-c',
            r'Print("GAP_VERSION=", GAPInfo.Version, "\n"); QUIT;'],
            capture_output=True,text=True,timeout=60)
        write_json(out/'gap_probe.json',dict(argv=probe.args,stdout=probe.stdout,
            stderr=probe.stderr,returncode=probe.returncode))
        if probe.returncode or probe.stderr or not probe.stdout.startswith('GAP_VERSION='):
            raise RuntimeError('GAP version probe failed; see gap_probe.json')
    jobs=[]
    if 1 in phases:
        for item in PHASE1_CASES:
            def phase1(d,item=item):
                L,r=exact(item,d,cmd)
                assert r['mu']==item['expected']
                return dict(catalog=r,structural=structural(L,r))
            jobs.append(('phase1/'+item['id'],phase1))
    if 2 in phases:
        for base,cover in PHASE2_CASES:
            jobs.append(('phase2/'+base['id'],lambda d,b=base,e=cover:verify(b,e,d,cmd,600)))
    if 3 in phases:
        for i,task in enumerate(TASKS,1):
            jobs.append((f'phase3/{i:02d}',lambda d,t=task:t(d,cmd)))
    rows=[]
    for name,fn in jobs:
        d=out/name; d.mkdir(parents=True,exist_ok=True)
        try:
            (d/'error.log').unlink(missing_ok=True)
            (d/'result.json').unlink(missing_ok=True)
            result=fn(d); write_json(d/'result.json',result)
            row=dict(case=name,status='COMPLETED_SCOPED',engine='Python+GAP' if cmd else 'Python')
        except Exception:
            atomic(d/'error.log',traceback.format_exc())
            row=dict(case=name,status='FAILED',engine='Python+GAP' if cmd else 'Python')
        write_json(d/'checkpoint.json',row); rows.append(row); print(row,flush=True)
    write_json(out/'summary.json',rows); csvfile(out/'summary.csv',rows,['case','status','engine'])
    return int(any(r['status']=='FAILED' for r in rows))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',default='unified_results')
    ap.add_argument('--phase',type=int,choices=(1,2,3),action='append')
    ap.add_argument('--gap',action='store_true',help='also compare with companion GAP engine')
    a=ap.parse_args()
    sys.exit(Main(a.out,gap_command() if a.gap else None,tuple(a.phase or (1,2,3))))
