import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
X=np.load('b11_1_sorted.npy'); n=11; r=covrad(X)
S=structure(X,1e-6); act=[s for s in S if s[2]>r-1e-6 and s[0]!='C']
def F(x): Y=x.reshape(n,2); return np.array([fval(Y,s) for s in act])
x0=X.ravel(); h=1e-6
J=np.array([(F(x0+h*e)-F(x0-h*e))/(2*h) for e in np.eye(2*n)]).T
U,s_,Vt=np.linalg.svd(J); lam=U[:,-1]; lam/=lam.sum()
def Hk(x,k,h=1e-4):
  E=np.eye(2*n)*h; f=lambda y: fval(y.reshape(n,2),act[k]); M=np.zeros((2*n,2*n))
  for i in range(2*n):
    for j in range(i,2*n):
      M[i,j]=M[j,i]=(f(x+E[i]+E[j])-f(x+E[i]-E[j])-f(x-E[i]+E[j])+f(x-E[i]-E[j]))/(4*h*h)
  return M
H0=[Hk(x0,k) for k in range(len(act))]
HL0=sum(lam[k]*H0[k] for k in range(len(act)))
print("mu0",np.linalg.eigvalsh(HL0).min(), "norm",np.linalg.norm(HL0,2))
rng=np.random.default_rng(1)
for d in [0.002,0.005,0.01]:
  worst=0; wk=np.zeros(len(act))
  for t in range(4):
    u=rng.choice([-d,d],2*n); Hs=[Hk(x0+u,k) for k in range(len(act))]
    worst=max(worst,np.linalg.norm(sum(lam[k]*(Hs[k]-H0[k]) for k in range(len(act))),2))
    wk=np.maximum(wk,[np.linalg.norm(Hs[k]-H0[k],2) for k in range(len(act))])
  print(d,"|dH_L|",round(worst,4),"per item max",np.round(wk,3), "sum lam*|dHk|",round(float(lam@wk),4))
