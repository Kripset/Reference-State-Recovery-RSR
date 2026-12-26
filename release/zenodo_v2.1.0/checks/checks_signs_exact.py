"""Exact checks (rational arithmetic, sympy) of two explicit matrices used in Section 3.4 of Paper 1.
No randomness. (1) Length-4 chain: undamped nodes above a saddle block, stable. (2) Star with two leaves:
an undamped root stabilises a saddle centre block."""
import sympy as sp
R=sp.Rational
def hurwitz(B):
    n=B.shape[0]; x=sp.symbols('x'); a=sp.Poly((x*sp.eye(n)+B).det(),x).all_coeffs()  # char poly of A=-B
    H=[]
    for k in range(1,n+1):
        M=sp.zeros(k,k)
        for i in range(k):
            for j in range(k):
                idx=2*(i+1)-(j+1)
                M[i,j]=a[idx] if 0<=idx<=n else 0
        H.append(M.det())
    return a,H
def trailing(B):
    n=B.shape[0]; return [B[v:,v:].det() for v in range(n)]
B1=sp.Matrix([[R('-0.168'),R('4.49'),0,0],[R('-1.916'),R('-0.483'),R('0.659'),0],[0,R('-3.23'),0,R('4.858')],[0,0,R('-3.206'),R('3.384')]])
a,H=hurwitz(B1); T=trailing(B1)
print('(1) chain: Hurwitz determinants',[sp.nsimplify(h) for h in H],'all >0:',all(h>0 for h in H),' a_n>0:',a[-1]>0)
print('    trailing minors',[float(t) for t in T],' 2-cycles',[float(B1[v,v+1]*B1[v+1,v]) for v in range(3)])
print('    eigenvalues of A=-B',[complex(sp.N(e,6)) for e in (-B1).eigenvals()])
S=sp.Matrix([[0,1,0,0],[R(13,2),R(27,10),2,R(63,10)],[0,R(-53,10),R(-6,5),0],[0,R(-1,2),0,R(2,5)]])
a,H=hurwitz(S)
print('(2) star: Hurwitz determinants',H,'all >0:',all(h>0 for h in H),' a4 =',a[-1])
print('    centre block det S[1:,1:] =',S[1:,1:].det(),' det S =',S.det(),' leaf 2-cycles',S[1,2]*S[2,1],S[1,3]*S[3,1],' root 2-cycle',S[0,1]*S[1,0])
