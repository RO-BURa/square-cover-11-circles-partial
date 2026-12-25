import numpy as np, sys
sys.path.insert(0,'.')
from opt import *
X=np.load(sys.argv[1]); r=covrad(X); print("r",repr(r))
o=np.lexsort((X[:,0],X[:,1])); X=X[o]
for i,x in enumerate(X): print(i,x)
S=structure(X,1e-7)
act=[s for s in S if s[2]>r-1e-8]
print(len(act),"active")
for s in act: print(s[0],s[1],s[3])
np.save(sys.argv[1].replace('.npy','_sorted.npy'),X)
