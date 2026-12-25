# C*_11 고정밀: 대칭 매개변수 a,b (원 0), c,d (원 2), e (원 5), r
import mpmath as mp, numpy as np, json
mp.mp.dps=60
def circ(A,B,C):
    ax,ay=A; bx,by=B; cx,cy=C
    d=2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by))
    ux=((ax*ax+ay*ay)*(by-cy)+(bx*bx+by*by)*(cy-ay)+(cx*cx+cy*cy)*(ay-by))/d
    uy=((ax*ax+ay*ay)*(cx-bx)+(bx*bx+by*by)*(ax-cx)+(cx*cx+cy*cy)*(bx-ax))/d
    return (ux,uy)
def bis(A,B,ax,v):
    o=1-ax; t=((A[o]**2-B[o]**2)+(v-A[ax])**2-(v-B[ax])**2)/(2*(A[o]-B[o])); p=[0,0]; p[ax]=v; p[o]=t; return p
def centers(a,b,c,d,e):
    h=mp.mpf(1)/2
    C=[(a,b),(1-a,b),(c,d),(1-c,d),(h,h),(e,h),(1-e,h),(c,1-d),(1-c,1-d),(1-a,1-b),(a,1-b)]
    return C
def dist(P,Q): return mp.sqrt((P[0]-Q[0])**2+(P[1]-Q[1])**2)
def eqs(a,b,c,d,e,r):
    C=centers(a,b,c,d,e)
    q=circ(C[0],C[4],C[6]); f1=dist(q,C[0])-r
    q=bis(C[0],C[1],1,0); f2=dist(q,C[0])-r
    q=bis(C[0],C[2],1,0); f3=dist(q,C[0])-r
    q=bis(C[2],C[6],0,0); f4=dist(q,C[2])-r
    f5=dist((0,0),C[2])-r
    q=bis(C[3],C[5],0,1); f6=dist(q,C[5])-r  # 대칭 확인용(= f4)
    return [f1,f2,f3,f4,f5]
X=np.load('b11_1_sorted.npy')
x0=[X[0,0],X[0,1],X[2,0],X[2,1],X[5,0]]
# 5 equations in 6 unknowns -> need stationarity; first try: is family 1-dim? solve with r as unknown plus corner
f=lambda a,b,c,d,e,r: eqs(a,b,c,d,e,r)
r0=0.2125160164931845
# 6th: we test both: (A) corner included -> 5 eq; unknowns 6 => underdetermined. Count again.
print([mp.nstr(v,5) for v in eqs(*[mp.mpf(t) for t in x0],mp.mpf(r0))])

def F4(x): return eqs(*x, mp.mpf(0))[:4]   # f_k + 0 = 거리값 (r 빼기 전)
def grad(k,x):
    g=[]
    for i in range(5):
        def fi(t,i=i):
            y=list(x); y[i]=t; return F4(y)[k]
        g.append(mp.diff(fi,x[i]))
    return g
def system(*z):
    x=list(z[:5]); r=z[5]; mu=z[6:10]
    F=F4(x); out=[F[k]-r for k in range(4)]
    G=[grad(k,x) for k in range(4)]
    for i in range(5): out.append(sum(mu[k]*G[k][i] for k in range(4)))
    out.append(sum(mu)-1)
    return out
z0=[mp.mpf(t) for t in x0]+[mp.mpf(r0)]+[mp.mpf(0.25)]*4
mp.mp.dps=40
sol=mp.findroot(system,z0,tol=1e-30,maxsteps=50)
x=list(sol[:5]); r=sol[5]; mu=sol[6:10]
print("r* =",mp.nstr(r,35)); print("x",[mp.nstr(t,25) for t in x]); print("mu",[mp.nstr(t,10) for t in mu])
C=centers(*x)
print("corner slack r - |c2| =", mp.nstr(r-dist((0,0),C[2]),10))
json.dump({'x':[str(t) for t in x],'r':str(r),'mu':[str(t) for t in mu]},open('cstar11_hp.json','w'))
