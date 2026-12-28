# Zero-based indices; [e_i,e_j] = c e_k (terms add).
def case(id,p,n,brackets,expected,ref):
    return dict(id=id,p=p,n=n,brackets=brackets,expected=expected,reference=ref)
CASES=[
case('zero_F2',2,0,[],None,'definition'),
case('A1_F2',2,1,[],None,'definition'),
case('A2_F2',2,2,[],1,'Example abelian'),
case('A2_F3',3,2,[],1,'Example abelian'),
case('A3_F2',2,3,[],1,'Example abelian'),
case('H1_F2',2,3,[(0,1,2,1)],2,'C(i), A(vi), B'),
case('H1_F3',3,3,[(0,1,2,1)],2,'C(i), A(vi), B'),
case('H1_A1_F2',2,4,[(0,1,2,1)],3,'C(ii), B'),
case('H1_H1_F2',2,6,[(0,1,2,1),(3,4,5,1)],4,'Theorem B direct-sum example'),
case('f23_F2',2,5,[(0,1,2,1),(0,2,3,-1),(1,2,4,-1)],3,'D(ii), E(i), A(v)'),
case('filiform4_F2',2,4,[(0,1,2,1),(0,2,3,1)],None,'E(i) negative case'),
case('affine2_F3',3,2,[(0,1,1,1)],None,'negative nonnilpotent test'),
]
