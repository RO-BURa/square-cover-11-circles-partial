import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
from scipy.optimize import linprog
X=np.load('b10_sorted.npy'); n=10
# 정확한 3-4-3 으로 보정
r=(4*np.sqrt(3)-3)/18; h=np.sqrt(r*r-1/36)
for i,x in enumerate(X):
    X[i]=[round(x[0]*6)/6, (h if x[1]<0.3 else (0.5 if x[1]<0.7 else 1-h))]
print(X, covrad(X)-r)
S=structure(X,1e-7); act=[s for s in S if s[2]>r-1e-7]
for s in act: print(s[0],s[1],np.round(s[3],4))
def F(x): Y=x.reshape(n,2); return np.array([fval(Y,s) for s in act])
x0=X.ravel(); hh=1e-7
J=np.array([(F(x0+hh*e)-F(x0-hh*e))/(2*hh) for e in np.eye(2*n)]).T
G=[]
for i in range(2*n):
    if x0[i]<1e-9: G.append(-np.eye(2*n)[i])
    if x0[i]>1-1e-9: G.append(np.eye(2*n)[i])
G=np.array(G); m=len(act); q=len(G)
print("active",m,"bounds",q, "rank J",np.linalg.matrix_rank(J,1e-6),"rank [J;G]",np.linalg.matrix_rank(np.vstack([J,G]),1e-6))
# max t s.t. lam>=t, sum lam=1, J^T lam + G^T nu = 0
A_eq=np.hstack([np.vstack([J.T,np.ones((1,m))]), np.vstack([G.T,np.zeros((1,q))]), np.zeros((2*n+1,1))])
b_eq=np.r_[np.zeros(2*n),1]
A_ub=np.hstack([-np.eye(m),np.zeros((m,q)),np.ones((m,1))])
res=linprog(np.r_[np.zeros(m+q),-1],A_eq=A_eq,b_eq=b_eq,A_ub=A_ub,b_ub=np.zeros(m),bounds=[(0,None)]*(m+q)+[(None,None)])
print(res.status,"max min lambda",res.x[-1]); print(np.round(res.x[:m],4), np.round(res.x[m:m+q],4))
np.save('cstar10_exact.npy',X)
sup=[]
for k in range(m):
    c=np.zeros(m+q+1); c[k]=-1
    A_ub2=np.zeros((0,m+q+1))
    rr=linprog(c,A_eq=A_eq,b_eq=b_eq,bounds=[(0,None)]*(m+q)+[(0,0)])
    if rr.status==0 and -rr.fun>1e-9: sup.append(k)
supb=[]
for k in range(q):
    c=np.zeros(m+q+1); c[m+k]=-1
    rr=linprog(c,A_eq=A_eq,b_eq=b_eq,bounds=[(0,None)]*(m+q)+[(0,0)])
    if rr.status==0 and -rr.fun>1e-9: supb.append(k)
print("support items",sup,[act[k][:2] for k in sup]); print("support bounds",supb)
E=np.vstack([J[sup]]+([G[supb]] if supb else []))
print("rank of equality part",np.linalg.matrix_rank(E,1e-6),"-> lineality-ish dim",2*n-np.linalg.matrix_rank(E,1e-6))
