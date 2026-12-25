# 고정 점 집합 P (C* 의 임계점) 에 대한 덮기 반지름을 C* 근처에서 줄일 수 있는가?
import numpy as np, sys, itertools
sys.path.insert(0,'.')
from opt import *
from scipy.optimize import minimize
X=np.load(sys.argv[1]); n=len(X); r=covrad(X)
S=structure(X,1e-7); act=[s for s in S if s[2]>r-1e-7]
P=np.array([s[3] for s in act])
def radP(x):
    Y=x.reshape(n,2); D=np.sqrt(((P[:,None,:]-Y[None])**2).sum(-1)); return D.min(1).max()
x0=X.ravel(); print("radP(C*)-r",radP(x0)-r)
best=radP(x0); rng=np.random.default_rng(0)
for t in range(200):
    # 배정 무작위 고정 후 매끈한 문제: 각 점은 배정된 원으로
    asg=[]
    for q in P:
        d=np.linalg.norm(X-q,axis=1); cand=np.where(d<r+1e-6)[0]; asg.append(rng.choice(cand))
    cons=[{'type':'ineq','fun':(lambda z,k=k,i=i: z[-1]**2-((P[k]-z[2*i:2*i+2])**2).sum())} for k,i in enumerate(asg)]
    z0=np.r_[x0+rng.normal(0,1e-3,2*n),r]
    res=minimize(lambda z:z[-1],z0,constraints=cons,method='SLSQP',bounds=[(0,1)]*(2*n)+[(0,1)],options={'maxiter':200,'ftol':1e-14})
    v=radP(res.x[:-1]); dist=np.abs(res.x[:-1]-x0).max()
    if v<best-1e-12: best=v; print(t,"radP",v,"r*-radP",r-v,"maxshift",dist)
print("best radP - r*", best-r)
