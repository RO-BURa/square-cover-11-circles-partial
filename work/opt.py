# 같은 원 n개로 단위 정사각형 덮기: 수치 최적화 (후보 구조 고정 + SLSQP 반복)
import numpy as np, sys, itertools
from scipy.optimize import minimize

SIDES = [(0,0.0),(0,1.0),(1,0.0),(1,1.0)]  # (축, 값): x=0, x=1, y=0, y=1
CORNERS = np.array([[0,0],[1,0],[0,1],[1,1]],float)

def circ(a,b,c):
    ax,ay=a; bx,by=b; cx,cy=c
    d=2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by))
    if abs(d)<1e-14: return None
    ux=((ax*ax+ay*ay)*(by-cy)+(bx*bx+by*by)*(cy-ay)+(cx*cx+cy*cy)*(ay-by))/d
    uy=((ax*ax+ay*ay)*(cx-bx)+(bx*bx+by*by)*(ax-cx)+(cx*cx+cy*cy)*(bx-ax))/d
    return np.array([ux,uy])

def bis_side(a,b,ax,v):
    # 점 p (p[ax]=v) 중 |p-a|=|p-b|
    o=1-ax
    da=a[o]-b[o]
    if abs(da)<1e-14: return None
    # (t-a_o)^2+(v-a_ax)^2 = (t-b_o)^2+(v-b_ax)^2
    t=((a[o]**2-b[o]**2)+(v-a[ax])**2-(v-b[ax])**2)/(2*da)
    p=np.zeros(2); p[ax]=v; p[o]=t
    return p

def structure(X, tol=1e-9):
    n=len(X); S=[]
    for i,j,k in itertools.combinations(range(n),3):
        q=circ(X[i],X[j],X[k])
        if q is None or q.min()<-tol or q.max()>1+tol: continue
        R=np.linalg.norm(q-X[i]); d=np.linalg.norm(X-q,axis=1)
        if d.min()<R-tol: continue
        S.append(('T',(i,j,k),R,q))
    for i,j in itertools.combinations(range(n),2):
        for s,(ax,v) in enumerate(SIDES):
            q=bis_side(X[i],X[j],ax,v)
            if q is None or q.min()<-tol or q.max()>1+tol: continue
            R=np.linalg.norm(q-X[i]); d=np.linalg.norm(X-q,axis=1)
            if d.min()<R-tol: continue
            S.append(('B',(i,j,s),R,q))
    for c,q in enumerate(CORNERS):
        d=np.linalg.norm(X-q,axis=1); i=int(d.argmin())
        S.append(('C',(i,c),d[i],q))
    return S

def covrad(X):
    return max(s[2] for s in structure(X))

def fval(X,s):
    t,idx=s[0],s[1]
    if t=='T':
        i,j,k=idx; q=circ(X[i],X[j],X[k])
        if q is None: return 10.0
        return np.linalg.norm(q-X[i])
    if t=='B':
        i,j,si=idx; ax,v=SIDES[si]; q=bis_side(X[i],X[j],ax,v)
        if q is None: return 10.0
        return np.linalg.norm(q-X[i])
    i,c=idx; return np.linalg.norm(CORNERS[c]-X[i])

def polish(X, iters=30):
    n=len(X); best=covrad(X); Xb=X.copy()
    for it in range(iters):
        S=structure(X,tol=1e-6)
        S=[s for s in S if s[2]>best-0.05]
        z0=np.concatenate([X.ravel(),[covrad(X)]])
        cons=[{'type':'ineq','fun':(lambda z,s=s: z[-1]-fval(z[:-1].reshape(n,2),s))} for s in S]
        res=minimize(lambda z:z[-1],z0,method='SLSQP',constraints=cons,
                     bounds=[(0,1)]*(2*n)+[(0,1)],options={'maxiter':300,'ftol':1e-15})
        Xn=res.x[:-1].reshape(n,2); r=covrad(Xn)
        if r<best-1e-13: best=r; Xb=Xn.copy(); X=Xn
        else:
            break
    return Xb,best

if __name__=='__main__':
    n=int(sys.argv[1]); trials=int(sys.argv[2]); seed=int(sys.argv[3])
    rng=np.random.default_rng(seed); best=9; out=sys.argv[4]
    for t in range(trials):
        X=rng.random((n,2))
        # 간단한 Lloyd 비슷한 초기화
        G=rng.random((4000,2))
        for _ in range(30):
            a=np.argmin(((G[:,None,:]-X[None])**2).sum(-1),1)
            for i in range(n):
                if (a==i).any(): X[i]=G[a==i].mean(0)
        X,r=polish(X)
        X,r=polish(X)
        if r<best-1e-12:
            best=r; np.save(out,X)
        print(t,f"{r:.13f}",f"best {best:.13f}",flush=True)
