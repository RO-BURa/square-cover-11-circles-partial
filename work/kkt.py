import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
from scipy.optimize import linprog
X=np.load(sys.argv[1]); n=len(X); r=covrad(X)
S=structure(X,1e-6); act=[s for s in S if s[2]>r-1e-6]
print(len(act),"active")
def F(x): Y=x.reshape(n,2); return np.array([fval(Y,s) for s in act])
x0=X.ravel(); h=1e-6
J=np.array([(F(x0+h*e)-F(x0-h*e))/(2*h) for e in np.eye(2*n)]).T
sv=np.linalg.svd(J,compute_uv=False); print("sv",np.round(sv,6))
m=len(act)
U,s_,Vt=np.linalg.svd(J)
lam=U[:,-1]; lam=lam/lam.sum(); print("lambda",np.round(lam,5), "resid",np.linalg.norm(J.T@lam))
rank=(s_>1e-6).sum(); N=Vt[rank:].T; print("rank",rank,"null dim",N.shape[1])
def L(x): return lam@F(x)
h=1e-4
H=np.zeros((2*n,2*n)); E=np.eye(2*n)*h
for i in range(2*n):
  for j in range(i,2*n):
    H[i,j]=H[j,i]=(L(x0+E[i]+E[j])-L(x0+E[i]-E[j])-L(x0-E[i]+E[j])+L(x0-E[i]-E[j]))/(4*h*h)
print("eig H on null", np.round(np.linalg.eigvalsh(N.T@H@N),6))
print("eig H full", np.round(np.linalg.eigvalsh(H),4))
for s in act: print(s[0],s[1])
