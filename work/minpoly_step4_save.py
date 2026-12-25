import sympy as sp, pickle
s,r=sp.symbols('s r')
fl=pickle.load(open('Rsf.pkl','rb'))
f=[f for f,m in fl[1] if sp.Poly(f,s).degree()==44][0]
p=sp.Poly(f,s); p=sp.Poly(p.as_expr()/sp.gcd_list(p.all_coeffs()),s)
co=p.all_coeffs(); print('max coeff digits',max(len(str(abs(int(x)))) for x in co),'lead',co[0])
q=sp.factor_list(p.as_expr().subs(s,r**2)); print([(sp.Poly(g,r).degree(),m) for g,m in q[1]])
open('minpoly_s.txt','w').write(str(p.as_expr()))
pickle.dump(p,open('P44.pkl','wb'))
