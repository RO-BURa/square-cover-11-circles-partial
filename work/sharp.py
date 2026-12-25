# 임계 원뿔 {u : ∇f_k·u ≤ 0 (활성 항목 전부), 경계 위 중심은 안쪽으로만} 이 {0} 인지 LP 로 확인
import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
from scipy.optimize import linprog
X=np.load(sys.argv[1]); n=len(X); r=covrad(X)
S=structure(X,1e-6); act=[s for s in S if s[2]>r-1e-6]
def F(x): Y=x.reshape(n,2); return np.array([fval(Y,s) for s in act])
x0=X.ravel(); h=1e-7
J=np.array([(F(x0+h*e)-F(x0-h*e))/(2*h) for e in np.eye(2*n)]).T
A=[list(J)]; A=J.copy(); b=np.zeros(len(act))
rows=[];bs=[]
for i in range(2*n):
    if x0[i]<1e-7: rows.append(-np.eye(2*n)[i])   # u_i >= 0
    if x0[i]>1-1e-7: rows.append(np.eye(2*n)[i])  # u_i <= 0
A_ub=np.vstack([J]+([np.array(rows)] if rows else [])); b_ub=np.zeros(A_ub.shape[0])
mx=0
for i in range(2*n):
  for sgn in [1,-1]:
    c=np.zeros(2*n); c[i]=-sgn
    res=linprog(c,A_ub=A_ub,b_ub=b_ub,bounds=[(-1,1)]*(2*n))
    mx=max(mx,-res.fun)
print(len(act),"active, bound rows",len(rows),"max |u_i| in critical cone:",mx)
