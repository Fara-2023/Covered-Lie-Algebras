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
            rows.append(dict(dimension=k,representative=sorted(S),basis=[list(self.vec[x]) for x in self.basis(S)],orbit_size=len(O),union_size=len(union),cover=cover))
        assert sum(r['orbit_size'] for r in rows)==len(sub)
        mu=min((r['dimension'] for r in rows if r['cover']),default=None)
        return dict(case=self.case['id'],p=self.p,n=self.n,mu=mu,aut_order=len(autos),aut_nodes=nodes,aut_generators=ng,gl_order=gl,unpruned_gl_verified=cross,subspaces=[len(x) for x in levels],subalgebras=len(sub),vector_orbits=sorted(map(len,vos)),orbits=rows,automorphisms=[list(a) for a in sorted(autos)],status="exact",engine="python")
