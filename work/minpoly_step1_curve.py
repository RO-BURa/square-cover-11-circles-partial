import sympy as sp, time
c,d,b,u,q,r=sp.symbols('c d b u q r')
R=sp.Rational
qq=(R(1,2)+b)/2-(c-R(1,4))*(u-R(1,4)-c)/(2*(b-R(1,2)))
E4=(u/2-R(1,4))**2+(qq-R(1,2))**2-r**2
N=sp.numer(sp.together(E4))
N=sp.expand(N)
t=time.time()
# eliminate u via u^2 = 2d-3r^2+4c^2-1/4, b via b^2=r^2-(1/4-c)^2, d via d^2=r^2-c^2
def elim(P,var,rel):
    return sp.expand(sp.resultant(P,var**2-rel,var))
P=elim(N,u,2*d-3*r**2+4*c**2-R(1,4)); print('u',time.time()-t,flush=True)
P=elim(P,b,r**2-(R(1,4)-c)**2); print('b',time.time()-t,flush=True)
P=elim(P,d,r**2-c**2); print('d',time.time()-t,flush=True)
P=sp.factor_list(P)
print([ (sp.Poly(f,c,r).total_degree(),m) for f,m in P[1]],flush=True)
import pickle; pickle.dump(P,open('Pcr.pkl','wb'))
