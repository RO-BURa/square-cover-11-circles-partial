# C*_11 과 라그랑주 승수의 존재·유일성: 대칭 축소 계(10원)에 Krawczyk 검사 (구간 산술)
# 미지수 z = (a,b,c,d,e, r, mu1..mu4)
#   원 0=(a,b), 1=(1-a,b), 2=(c,d), 3=(1-c,d), 4=(1/2,1/2), 5=(e,1/2), 6=(1-e,1/2), 7=(c,1-d), 8=(1-c,1-d), 9=(1-a,1-b), 10=(a,1-b)
#   F_k(x) = r (k = T(0,4,6), B(0,1;y=0), B(0,2;y=0), B(2,6;x=0)),  sum mu_k grad F_k = 0,  sum mu_k = 1
import sys, json, mpmath as mp
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from hd import HD, f_T, f_B
iv = mp.iv
mp.mp.dps = 50; iv.dps = 50

def Fk(x, ctx):
    a, b, c, d, e = x
    h = 0.5
    C0 = (a, b); C1 = (1-a, b); C2 = (c, d); C4 = (x[0].const(h), x[0].const(h)); C6 = (1-e, x[0].const(h))
    return [f_T(C0, C4, C6), f_B(C0, C1, 2), f_B(C0, C2, 2), f_B(C2, C6, 0)]

def evalHD(xv, ctx):
    xs = [HD.var(xv[i], i, 5, ctx) for i in range(5)]
    return Fk(xs, ctx)

def F(z, ctx):
    x = z[:5]; r = z[5]; mu = z[6:10]
    fs = evalHD(x, ctx)
    out = [fs[k].v - r for k in range(4)]
    for i in range(5):
        out.append(sum(mu[k]*fs[k].g[i] for k in range(4)))
    out.append(sum(mu) - 1)
    return out

def J(z, ctx):
    x = z[:5]; mu = z[6:10]
    fs = evalHD(x, ctx)
    M = [[ctx.mpf(0)]*10 for _ in range(10)]
    for k in range(4):
        for j in range(5): M[k][j] = fs[k].g[j]
        M[k][5] = ctx.mpf(-1)
    for i in range(5):
        for j in range(5): M[4+i][j] = sum(mu[k]*fs[k].h[i][j] for k in range(4))
        for k in range(4): M[4+i][6+k] = fs[k].g[i]
    for k in range(4): M[9][6+k] = ctx.mpf(1)
    return M

if __name__ == '__main__':
    base = __file__.rsplit('/', 2)[0]
    hp = json.load(open(base + '/work/cstar11_hp.json'))
    z0 = [mp.mpf(s) for s in hp['x']] + [mp.mpf(hp['r'])] + [mp.mpf(s) for s in hp['mu']]
    # Newton 정밀화 (점 산술)
    for it in range(8):
        Fz = F(z0, mp); Jz = mp.matrix(J(z0, mp))
        dz = mp.lu_solve(Jz, mp.matrix(Fz))
        z0 = [z0[i] - dz[i] for i in range(10)]
    print('residual', mp.nstr(max(abs(v) for v in F(z0, mp)), 5))
    Y = mp.inverse(mp.matrix(J(z0, mp)))
    rad = mp.mpf('1e-30')
    Z = [iv.mpf([z0[i]-rad, z0[i]+rad]) for i in range(10)]
    Fz0 = F([iv.mpf(v) for v in z0], iv)
    JZ = J(Z, iv)
    ok = True; K = []
    for i in range(10):
        s = iv.mpf(z0[i])
        s -= sum(iv.mpf(Y[i, j]) * Fz0[j] for j in range(10))
        for j in range(10):
            m = (iv.mpf(1) if i == j else iv.mpf(0)) - sum(iv.mpf(Y[i, k]) * JZ[k][j] for k in range(10))
            s += m * (Z[j] - z0[j])
        K.append(s)
        if not (s.a > Z[i].a and s.b < Z[i].b): ok = False
    print('Krawczyk K ⊂ int Z :', ok)
    names = ['a', 'b', 'c', 'd', 'e', 'r', 'mu_T', 'mu_Bmid', 'mu_B02', 'mu_B26']
    for i in range(10): print(names[i], mp.nstr(z0[i], 45), ' width', mp.nstr(K[i].delta, 3))
    json.dump({'z': [mp.nstr(v, 48) for v in z0], 'rad': '1e-30', 'krawczyk_ok': ok,
               'K': [[mp.nstr(k.a, 48), mp.nstr(k.b, 48)] for k in K]},
              open(base + '/work/cstar11_krawczyk.json', 'w'), indent=1)
