# Numerical data for the example of Part IV (automorphism C = [[2,1],[1,1]] = B^2)
import numpy as np, itertools, math
phi=(1+5**0.5)/2
C=np.array([[2,1],[1,1]]); B=np.array([[1,1],[1,0]])
assert (B@B==C).all()
w,v=np.linalg.eigh(C); print("eig C",w, "phi^2",phi**2,"phi^-2",phi**-2)
print("2 log phi",2*math.log(phi))
rho0=1/5; L=phi**2; r0=rho0/(2*L); dstar=r0/2; astar=rho0/2
lam0=phi**-2
print("r0",r0,"delta*",dstar,"alpha*",astar,"beta*",dstar/2**0.5, "3alpha*/(1-lam0)",3*astar/(1-lam0))
bstar=dstar/2**0.5
for lp in (0.5,0.6,0.45):
    e0=min((lp-lam0)/3,(1-lp)*bstar/12)
    print("lambda'",lp,"eps0",e0,"first",(lp-lam0)/3,"second",(1-lp)*bstar/12,"gamma",math.log(1/lp)/math.log(L), "3/(1-lp)",3/(1-lp))
print("1/(480 sqrt2 phi^2)",1/(480*2**0.5*phi**2))
# 3-symbol SFT for sigma^2 on golden mean shift: symbols 11,12,21
A=np.array([[1,1],[1,0]])
syms=[(1,1),(1,2),(2,1)]
AC=np.array([[A[s[1]-1,t[0]-1] for t in syms] for s in syms])
print(AC); print("eig A_C",np.linalg.eigvals(AC)); print("phi^-4",phi**-4)
# volume of Bowen ball K_n = {v: |C^k v|<=eps, 0<=k<n}: Monte Carlo check of 2 phi^2 eps^2 <= area*phi^{2n} <= 4 phi^2 eps^2
rng=np.random.default_rng(0)
eps=0.2
for n in (1,2,3,5,8):
    lu=phi**2
    # sample in bounding box |u|<=eps*lu^{-(n-1)}, |s|<=eps
    N=400000
    u=(rng.random(N)*2-1)*eps*lu**(-(n-1)); s=(rng.random(N)*2-1)*eps
    ok=np.ones(N,bool)
    for k in range(n):
        ok&= (lu**(2*k)*u**2+lu**(-2*k)*s**2)<=eps**2
    area=ok.mean()*4*eps**2*lu**(-(n-1))
    print(n, area*phi**(2*n)/(phi**2*eps**2), "(should be in [2,4])")
print("1/(1+phi^2)",1/(1+phi**2))
print("4 sqrt(log(4/3))",4*math.sqrt(math.log(4/3)),"log(4/3)/4",math.log(4/3)/4)

# ---------------------------------------------------------------------------------------------
# Proposition 6.4 (periodic points of f_C) and Figure 6: exact integer computations.
from fractions import Fraction
def matpow(M,n):
    R=[[1,0],[0,1]]
    for _ in range(n): R=[[R[0][0]*M[0][0]+R[0][1]*M[1][0], R[0][0]*M[0][1]+R[0][1]*M[1][1]],
                          [R[1][0]*M[0][0]+R[1][1]*M[1][0], R[1][0]*M[0][1]+R[1][1]*M[1][1]]]
    return R
def det2(M): return M[0][0]*M[1][1]-M[0][1]*M[1][0]
Cl=[[2,1],[1,1]]; Bl=[[1,1],[1,0]]
print("|det(B - I)| =",abs(det2([[0,1],[1,-1]])),"  |det(B^2 - I)| = |det(C - I)| =",abs(det2([[1,1],[1,0]])))
ACl=[[1,1,1],[1,1,0],[1,1,1]]
def trpow3(M,n):
    R=[[int(i==j) for j in range(3)] for i in range(3)]
    for _ in range(n): R=[[sum(R[i][k]*M[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return sum(R[i][i] for i in range(3))
def count_fixed(M):
    # number of x in [0,1)^2 with M x in Z^2, by counting the integer points of M([0,1)^2)
    import itertools
    a,b,c,d=M[0][0],M[0][1],M[1][0],M[1][1]; D=a*d-b*c
    xs=[0,a,b,a+b]; ys=[0,c,d,c+d]
    cnt=0
    for k1 in range(min(xs)-1,max(xs)+2):
        for k2 in range(min(ys)-1,max(ys)+2):
            # x = M^{-1} k, check 0 <= x < 1 exactly
            x1=Fraction(d*k1-b*k2,D); x2=Fraction(-c*k1+a*k2,D)
            if 0<=x1<1 and 0<=x2<1: cnt+=1
    return cnt
print(" n   N_n=|det(C^n-I)|  brute force  tr(A_C^n)  difference  log10|e^{-nh}N_n-1|  log10|e^{-nh}tr-1|")
for n in range(1,13):
    Cn=matpow(Cl,n); M=[[Cn[0][0]-1,Cn[0][1]],[Cn[1][0],Cn[1][1]-1]]
    N=abs(det2(M)); tr=trpow3(ACl,n)
    bf=count_fixed(M) if n<=6 else None
    e1=abs(N/phi**(2*n)-1); e2=abs(tr/phi**(2*n)-1)
    print("%2d %14d %12s %12d %8d %14.3f %14.3f"%(n,N,bf,tr,tr-N,math.log10(e1),math.log10(e2)))
    assert tr-N==2 and (bf is None or bf==N)
    assert abs(N-(phi**(2*n)+phi**(-2*n)-2))<1e-6*N
print("Proposition 6.4(a) and the data of Figure 6 confirmed.")
