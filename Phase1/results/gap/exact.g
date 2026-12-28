# Exact algorithms over prime fields. Input is an explicit alternating table.
# Coordinates and subspace IDs are lexicographic; IDs in GAP are one-based.
CLAExact := function(p,n,terms,stream,maxNodes,maxSpaces)
 local F,vec,N,zero,e,table,i,j,k,t,br,add,scale,extend,image,forced,
       c,b,aut,nodes,visit,perm,group,allv,levels,sub,dim,piv,positions,
       entries,rows,S,enum,seen,O,U,cover,vOrbits,x,recrow,mu,r,
       check,gl,counts,subs,orbitRows,subSeen,addTable,scaleTable,brTable;
 if not IsPrimeInt(p) then Error("prime fields only"); fi;
 if n<0 or p^n>128 then Error("vector space budget"); fi;
 F:=GF(p);
 # Integer coordinates avoid ambiguous ordering of finite-field elements.
 vec:=Tuples([0..p-1],n); N:=Length(vec); zero:=1;
 e:=List([1..n],i->Position(vec,List([1..n],function(j) if i=j then return 1; else return 0; fi; end)));
 table:=List([1..n],i->List([1..n],j->List([1..n],k->0)));
 for t in terms do
   i:=t[1]+1; j:=t[2]+1; k:=t[3]+1;
   if not (1<=i and i<j and j<=n and 1<=k and k<=n) then Error("bad bracket index"); fi;
   table[i][j][k]:=(table[i][j][k]+t[4]) mod p;
 od;
 add:=function(x,y) return Position(vec,List([1..n],i->(vec[x][i]+vec[y][i]) mod p)); end;
 scale:=function(c,x) return Position(vec,List(vec[x],v->(c*v) mod p)); end;
 br:=function(x,y)
   local z,i,j,k,c;
   z:=List([1..n],k->0);
   for i in [1..n] do for j in [i+1..n] do
     c:=(vec[x][i]*vec[y][j]-vec[x][j]*vec[y][i]) mod p;
     if c<>0 then for k in [1..n] do z[k]:=(z[k]+c*table[i][j][k]) mod p; od; fi;
   od; od;
   return Position(vec,z);
 end;
 # Cache the operation tables: every lookup remains exact.
 addTable:=List([1..N],x->List([1..N],y->add(x,y)));
 scaleTable:=List([0..p-1],c->List([1..N],x->scale(c,x)));
 brTable:=List([1..N],x->List([1..N],y->br(x,y)));
 add:=function(x,y) return addTable[x][y]; end;
 scale:=function(c,x) return scaleTable[(c mod p)+1][x]; end;
 br:=function(x,y) return brTable[x][y]; end;
 for i in [1..n] do
   if br(e[i],e[i])<>zero then Error("alternation"); fi;
   for j in [i+1..n] do for k in [j+1..n] do
     if add(add(br(br(e[i],e[j]),e[k]),br(br(e[j],e[k]),e[i])),br(br(e[k],e[i]),e[j]))<>zero then Error("Jacobi"); fi;
   od; od;
 od;
 extend:=function(S,x)
   local a,y;
   return Set(Concatenation(List([0..p-1],a->List(S,y->add(y,scale(a,x))))));
 end;
 image:=function(x,cols)
   local z,i;
   z:=zero;
   for i in [1..Length(cols)] do z:=add(z,scale(vec[x][i],cols[i])); od;
   return z;
 end;
 # Each forced image is justified by an exact basis bracket identity.
 forced:=List([1..n],i->fail);
 for k in [1..n] do
   for i in [1..k-1] do for j in [i+1..k-1] do
     b:=br(e[i],e[j]);
     for c in [1..p-1] do
       if scale(c,b)=e[k] then forced[k]:=[i,j,c]; fi;
     od;
   od; od;
 od;
 aut:=[]; nodes:=0;
 visit:=function(cols,S)
   local k,opts,x,D,i,j,b,good,f;
   k:=Length(cols)+1;
   if k=n+1 then
     for i in [1..n] do for j in [i+1..n] do
       if br(cols[i],cols[j])<>image(br(e[i],e[j]),cols) then Error("internal bracket check"); fi;
     od; od;
     Add(aut,PermList(List([1..N],x->image(x,cols))));
     return;
   fi;
   f:=forced[k];
   if f=fail then opts:=[2..N]; else opts:=[scale(f[3],br(cols[f[1]],cols[f[2]]))]; fi;
   for x in opts do
     nodes:=nodes+1;
     if nodes>maxNodes then Error("automorphism node budget"); fi;
     if not x in S then
       D:=Concatenation(cols,[x]); good:=true;
       for i in [1..k] do for j in [i+1..k] do
         b:=br(e[i],e[j]);
         if ForAll([k+1..n],i->vec[b][i]=0) and br(D[i],D[j])<>image(b,D) then good:=false; fi;
       od; od;
       if good then visit(D,extend(S,x)); fi;
     fi;
   od;
 end;
 visit([], [zero]);
 if Length(Set(aut))<>Length(aut) or not () in aut then Error("duplicate/missing identity"); fi;
 group:=Group(());
 for perm in aut do if not perm in group then group:=ClosureGroup(group,perm); fi; od;
 if Size(group)<>Length(aut) then Error("automorphisms not exhaustive under closure"); fi;
 # Enumerate all subspaces uniquely by pivot positions and free RREF entries.
 levels:=List([0..n],i->0); sub:=[]; subs:=[]; counts:=List([0..n],i->0);
 for dim in [0..n] do
   for piv in Combinations([1..n],dim) do
     positions:=[];
     for i in [1..dim] do for j in [piv[i]+1..n] do
       if not j in piv then Add(positions,[i,j]); fi;
     od; od;
     if p^Length(positions)>maxSpaces then Error("subspace budget"); fi;
     for entries in Tuples([0..p-1],Length(positions)) do
       levels[dim+1]:=levels[dim+1]+1;
       if levels[dim+1]>maxSpaces then Error("subspace budget"); fi;
       rows:=List([1..dim],i->List([1..n],j->0));
       for i in [1..dim] do rows[i][piv[i]]:=1; od;
       for i in [1..Length(positions)] do rows[positions[i][1]][positions[i][2]]:=entries[i]; od;
       rows:=List(rows,r->Position(vec,r)); S:=[zero];
       for r in rows do S:=extend(S,r); od;
       if ForAll(Combinations(rows,2),r->br(r[1],r[2]) in S) then
         Add(sub,S); Add(subs,[S,dim]); counts[dim+1]:=counts[dim+1]+1;
       fi;
     od;
   od;
 od;
 if Length(Set(sub))<>Length(sub) then Error("duplicate RREF spaces"); fi;
 vOrbits:=Orbits(group,[1..N]); subSeen:=Set(sub); orbitRows:=[]; mu:=fail;
 while Length(subSeen)>0 do
   S:=subSeen[1]; dim:=First(subs,r->r[1]=S)[2];
   O:=Orbit(group,S,OnSets); O:=Set(O);
   if not IsSubset(subSeen,O) then Error("nonpartition of subalgebras"); fi;
   subSeen:=Difference(subSeen,O);
   U:=Union(O);
   cover:=dim<n and Length(U)=N;
   if (Length(U)=N)<>ForAll(vOrbits,r->Length(Intersection(S,r))>0) then Error("coverage mismatch"); fi;
   if cover and (mu=fail or dim<mu) then mu:=dim; fi;
   Add(orbitRows,[dim,List(Minimum(O),x->x-1),Length(O),Length(U),cover]);
 od;
 if Sum(orbitRows,r->r[3])<>Length(sub) then Error("orbit count mismatch"); fi;
 if mu=fail then mu:=-1; fi;
 PrintTo(stream,"META|",[p,n,mu,Size(group),nodes,levels,Length(sub),SortedList(List(vOrbits,Length))],"\n");
 for perm in aut do PrintTo(stream,"AUT|",List([1..N],x->x^perm-1),"\n"); od;
 for r in orbitRows do PrintTo(stream,"ORBIT|",r,"\n"); od;
 PrintTo(stream,"DONE\n");
 return true;
end;
