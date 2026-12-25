import sympy as sp, pickle, mpmath as mp
s=sp.symbols('s')
fl=pickle.load(open('Rsf.pkl','rb'))
mp.mp.dps=420
rs=mp.mpf(open('/mnt/project-files/square-cover-11/work/cstar11_400digits.txt').read().split('\n')[5].split()[1])
S=rs*rs
for f,m in fl[1]:
    p=sp.Poly(f,s); co=[mp.mpf(int(x)) if x.is_Integer else mp.mpf(sp.Rational(x).p)/sp.Rational(x).q for x in p.all_coeffs()]
    v=mp.polyval(co,S); sc=max(abs(x) for x in co)
    print(p.degree(), mp.nstr(v/sc,5))
