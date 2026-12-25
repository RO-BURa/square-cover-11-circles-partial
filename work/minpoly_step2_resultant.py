import sympy as sp, pickle, time
c,r,s=sp.symbols('c r s')
F=pickle.load(open('F.pkl','rb'))
Pp=sp.Poly(F,c,r)
odd=[m for m in Pp.monoms() if m[1]%2]
print('odd r monomials',len(odd), 'terms', len(Pp.monoms()))
G=sp.expand(F.subs(r,sp.sqrt(s))) if not odd else None
if G is not None:
    print('deg c',sp.Poly(G,c).degree(),'deg s',sp.Poly(G,s).degree())
    pickle.dump(G,open('G.pkl','wb'))
    t=time.time()
    Rs=sp.resultant(G,sp.diff(G,c),c)
    print('resultant time',time.time()-t, flush=True)
    pickle.dump(Rs,open('Rs.pkl','wb'))
    fl=sp.factor_list(Rs)
    print([(sp.Poly(f,s).degree(),m) for f,m in fl[1]],flush=True)
    pickle.dump(fl,open('Rsf.pkl','wb'))
