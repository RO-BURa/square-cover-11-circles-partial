# 국소 보조정리 반경 추정: 공 안 무작위 점에서 L(14항목)의 헤세 최소 고윳값, 구조 여유
import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
X=np.load('b11_1_sorted.npy'); n=11; r=covrad(X)
S=structure(X,1e-6); act=[s for s in S if s[2]>r-1e-6 and s[0]!='C']
def F(x): Y=x.reshape(n,2); return np.array([fval(Y,s) for s in act])
x0=X.ravel(); h=1e-6
J=np.array([(F(x0+h*e)-F(x0-h*e))/(2*h) for e in np.eye(2*n)]).T
U,s_,Vt=np.linalg.svd(J); lam=U[:,-1]; lam/=lam.sum(); print(np.round(lam,5), s_[-2:])
def H(x,h=1e-4):
  E=np.eye(2*n)*h; L=lambda y: lam@F(y); M=np.zeros((2*n,2*n))
  for i in range(2*n):
    for j in range(i,2*n):
      M[i,j]=M[j,i]=(L(x+E[i]+E[j])-L(x+E[i]-E[j])-L(x-E[i]+E[j])+L(x-E[i]-E[j]))/(4*h*h)
  return M
rng=np.random.default_rng(0)
for d in [0.005,0.01,0.02,0.04]:
  mins=[]
  for t in range(6):
    u=rng.uniform(-d,d,2*n); mins.append(np.linalg.eigvalsh(H(x0+u)).min())
  print(d,np.round(min(mins),4))
