# n = 11 국소 보조정리 (구간 산술)
# 상자 B(δ) = {C : |c_i - c*_i|_∞ ≤ δ} 위에서
#  (1) 14개 항목(보로노이 꼭짓점 4개, 경계점 10개)마다 그 점 q_k(C) 가 정사각형 안에 있고, q_k 에서 가장 가까운 중심이
#      항목의 중심들임 → 덮는 반지름 ≥ f_k(C)
#  (2) L(C) = Σ λ_k f_k(C) (λ = 정확한 라그랑주 승수, Krawczyk 상자) 의 헤세가 B(δ) 에서 양의 정부호
# 를 확인한다. 그러면 ∇L(C*) = 0 이므로 B(δ) 에서 덮는 반지름 ≥ max f_k ≥ L(C) ≥ L(C*) = r*, 등호는 C = C* 뿐.
import sys, json, mpmath as mp
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from hd import HD, f_T, f_B
iv = mp.iv; iv.dps = 30; mp.mp.dps = 30
def LO(x): return mp.mpf(x._mpi_[0])
def HI(x): return mp.mpf(x._mpi_[1])
base = __file__.rsplit('/', 2)[0]
K = json.load(open(base + '/work/cstar11_krawczyk.json'))
assert K['krawczyk_ok']
def _p(t): return mp.mpf(t.strip('[]').split(',')[0])
Kz = [iv.mpf([_p(lo) - mp.mpf('1e-45'), _p(hi) + mp.mpf('1e-45')]) for lo, hi in K['K']]
a, b, c, d, e, r = Kz[:6]; mu = Kz[6:]
h = iv.mpf(0.5)
CS = [(a, b), (1-a, b), (c, d), (1-c, d), (h, h), (e, h), (1-e, h), (c, 1-d), (1-c, 1-d), (1-a, 1-b), (a, 1-b)]
# 항목: ('T', (i,j,k)) 또는 ('B', (i,j,side)), 계급 번호
ITEMS = [('T', (0, 4, 6), 0), ('T', (1, 4, 5), 0), ('T', (4, 5, 9), 0), ('T', (4, 6, 10), 0),
         ('B', (0, 1, 2), 1), ('B', (9, 10, 3), 1),
         ('B', (0, 2, 2), 2), ('B', (1, 3, 2), 2), ('B', (7, 10, 3), 2), ('B', (8, 9, 3), 2),
         ('B', (2, 6, 0), 3), ('B', (3, 5, 1), 3), ('B', (5, 8, 1), 3), ('B', (6, 7, 0), 3)]
CSIZE = [4, 2, 4, 4]

def ivpoint_T(A, B, C):
    ax, ay = A; bx, by = B; cx, cy = C
    dd = 2*(ax*(by-cy)+bx*(cy-ay)+cx*(ay-by))
    ux = ((ax*ax+ay*ay)*(by-cy)+(bx*bx+by*by)*(cy-ay)+(cx*cx+cy*cy)*(ay-by))/dd
    uy = ((ax*ax+ay*ay)*(cx-bx)+(bx*bx+by*by)*(ax-cx)+(cx*cx+cy*cy)*(bx-ax))/dd
    return (ux, uy), dd

def ivpoint_B(A, B, side):
    ax, v = [(0, 0), (0, 1), (1, 0), (1, 1)][side]
    o = 1-ax
    t = ((A[o]*A[o]-B[o]*B[o]) + (A[ax]-v)**2 - (B[ax]-v)**2) / (2*(A[o]-B[o]))
    p = [None, None]; p[ax] = iv.mpf(v); p[o] = t
    return tuple(p)

def T_offset(A, B, C):
    ux, uy = B[0]-A[0], B[1]-A[1]; vx, vy = C[0]-A[0], C[1]-A[1]
    D = 2*(ux*vy - uy*vx); uu = ux*ux+uy*uy; vv = vx*vx+vy*vy
    return ((vy*uu - uy*vv)/D, (ux*vv - vx*uu)/D), D

def B_point(A, B, side):
    ax, v = [(0, 0), (0, 1), (1, 0), (1, 1)][side]
    o = 1-ax
    t = ((A[o]*A[o]-B[o]*B[o]) + (A[ax]-v)*(A[ax]-v) - (B[ax]-v)*(B[ax]-v)) / (2*(A[o]-B[o]))
    p = [None, None]; p[ax] = A[0].const(v); p[o] = t
    return p

def mvf(fun, cen, box, cpt, delta):
    """평균값 형식: fun(C*) + Σ ∂fun(B)·[-δ,δ]  (fun 은 HD 목록을 받아 HD 를 돌려줌)"""
    m = 2*len(cen)
    Xb = []; Xp = []
    for t, ci in enumerate(cen):
        Xb += [HD.var(box[ci][0], 2*t, m, iv), HD.var(box[ci][1], 2*t+1, m, iv)]
        Xp += [HD.var(cpt[ci][0], 2*t, m, iv), HD.var(cpt[ci][1], 2*t+1, m, iv)]
    fb = fun([(Xb[2*t], Xb[2*t+1]) for t in range(len(cen))])
    fp = fun([(Xp[2*t], Xp[2*t+1]) for t in range(len(cen))])
    dl = iv.mpf([-delta, delta])
    return fp.v + sum(fb.g[i]*dl for i in range(m))

def check(delta, hess=True):
    dl = iv.mpf([-delta, delta])
    box = [(x+dl, y+dl) for (x, y) in CS]
    cpt = CS
    n = 11
    margin = []
    for typ, idx, cl in ITEMS:
        own = list(idx[:3]) if typ == 'T' else list(idx[:2])
        if typ == 'T':
            Dv = mvf(lambda P: T_offset(*P)[1], own, box, cpt, delta)
            if not (LO(Dv) > 0 or HI(Dv) < 0): return False, 'cross sign', idx
            for k in range(2):
                qk = mvf(lambda P, k=k: P[0][k] + T_offset(*P)[0][k], own, box, cpt, delta)
                if not (LO(qk) >= 0 and HI(qk) <= 1): return False, 'q outside', idx
            for l in range(n):
                if l in own: continue
                def g(P):
                    o, _ = T_offset(P[0], P[1], P[2]); wx, wy = P[3][0]-P[0][0], P[3][1]-P[0][1]
                    return wx*wx + wy*wy - 2*(o[0]*wx + o[1]*wy)
                gv = mvf(g, own+[l], box, cpt, delta)
                if not LO(gv) > 0: return False, 'other closer', (idx, l)
                margin.append(float(LO(gv)))
        else:
            side = idx[2]
            ax = [0, 0, 1, 1][side]; o_ = 1-ax
            tv = mvf(lambda P: B_point(P[0], P[1], side)[o_], own, box, cpt, delta)
            if not (LO(tv) >= 0 and HI(tv) <= 1): return False, 'q outside', idx
            for l in range(n):
                if l in own: continue
                def g(P):
                    p = B_point(P[0], P[1], side)
                    d1 = (p[0]-P[2][0])*(p[0]-P[2][0]) + (p[1]-P[2][1])*(p[1]-P[2][1])
                    d0 = (p[0]-P[0][0])*(p[0]-P[0][0]) + (p[1]-P[0][1])*(p[1]-P[0][1])
                    return d1 - d0
                gv = mvf(g, own+[l], box, cpt, delta)
                if not LO(gv) > 0: return False, 'other closer', (idx, l)
                margin.append(float(LO(gv)))
    if not hess: return True, min(margin)
    # (2) 헤세
    H = [[iv.mpf(0)]*22 for _ in range(22)]
    for typ, idx, cl in ITEMS:
        lam = mu[cl] / CSIZE[cl]
        cen = list(idx[:3]) if typ == 'T' else list(idx[:2])
        m = 2*len(cen)
        vars_ = []
        for t, ci in enumerate(cen):
            vars_.append(HD.var(box[ci][0], 2*t, m, iv)); vars_.append(HD.var(box[ci][1], 2*t+1, m, iv))
        P = [(vars_[2*t], vars_[2*t+1]) for t in range(len(cen))]
        f = f_T(*P) if typ == 'T' else f_B(P[0], P[1], idx[2])
        gi = []
        for ci in cen: gi += [2*ci, 2*ci+1]
        for u in range(m):
            for w in range(m):
                H[gi[u]][gi[w]] += lam * f.h[u][w]
    Mid = [[Fr(str((LO(H[i][j])+HI(H[i][j]))/2)) for j in range(22)] for i in range(22)]
    Rad2 = sum((Fr(str(HI(H[i][j])))-Fr(str(LO(H[i][j]))))**2 / 4 for i in range(22) for j in range(22))
    # ‖R‖_2 ≤ ‖R‖_F ; s ≥ ‖R‖_F (위로 반올림)
    s = Fr(str(mp.mpf(mp.sqrt(mp.mpf(Rad2.numerator)/Rad2.denominator) * (1+mp.mpf('1e-20'))))) + Fr(1, 10**25)
    A = [[Mid[i][j] - (s if i == j else 0) for j in range(22)] for i in range(22)]
    # 정확 유리수 Cholesky (LDL)
    import copy
    A = copy.deepcopy(A)
    dmin = None
    for k in range(22):
        if A[k][k] <= 0: return False, 'not PD', (k, float(s))
        dmin = A[k][k] if dmin is None else min(dmin, A[k][k])
        for i in range(k+1, 22):
            f_ = A[i][k] / A[k][k]
            for j in range(k+1, 22): A[i][j] -= f_ * A[k][j]
    return True, float(s), min(margin)

if __name__ == '__main__':
    for dstr in [a for a in sys.argv[1:] if a!='nohess']:
        print(dstr, check(mp.mpf(dstr), hess=('nohess' not in sys.argv)), flush=True)


def hess_taylor(delta):
    """H(C) ∈ H(C*) + Σ_m T(B)[·,·,m]·[-δ,δ] ;  H(C*) 는 Krawczyk 상자에서, T 는 상자 B(δ) 에서 3계 자동미분.
    ‖R‖₂ ≤ 최대 행합 으로 놓고 Mid(H*) - s I 의 정확 유리수 Cholesky 로 양의 정부호 확인."""
    from hd import HD3
    dl = iv.mpf([-delta, delta])
    box = [(x+dl, y+dl) for (x, y) in CS]
    H = [[iv.mpf(0)]*22 for _ in range(22)]
    Rm = [[mp.mpf(0)]*22 for _ in range(22)]
    for typ, idx, cl in ITEMS:
        lam = mu[cl] / CSIZE[cl]; lamhi = HI(lam)
        cen = list(idx[:3]) if typ == 'T' else list(idx[:2]); m = 2*len(cen)
        def ev(bx, cls):
            V = []
            for t, ci in enumerate(cen):
                V += [cls.var(bx[ci][0], 2*t, m, iv), cls.var(bx[ci][1], 2*t+1, m, iv)]
            P = [(V[2*t], V[2*t+1]) for t in range(len(cen))]
            return f_T(*P) if typ == 'T' else f_B(P[0], P[1], idx[2])
        f0 = ev(CS, HD)          # C* 에서 헤세
        f3 = ev(box, HD3)        # 상자에서 3계
        gi = []
        for ci in cen: gi += [2*ci, 2*ci+1]
        for u in range(m):
            for w in range(m):
                H[gi[u]][gi[w]] += lam * f0.h[u][w]
                Rm[gi[u]][gi[w]] += lamhi * sum(max(abs(LO(f3.t[u][w][q])), abs(HI(f3.t[u][w][q]))) for q in range(m)) * delta
    Mid = [[Fr(str((LO(H[i][j])+HI(H[i][j]))/2)) for j in range(22)] for i in range(22)]
    rows = [sum(Rm[i][j] + (HI(H[i][j])-LO(H[i][j]))/2 for j in range(22)) for i in range(22)]
    s = Fr(str(max(rows)*(1+mp.mpf('1e-15')))) + Fr(1, 10**20)
    A = [[Mid[i][j] - (s if i == j else 0) for j in range(22)] for i in range(22)]
    for k in range(22):
        if A[k][k] <= 0: return False, float(s)
        for i in range(k+1, 22):
            f_ = A[i][k] / A[k][k]
            for j in range(k+1, 22): A[i][j] -= f_ * A[k][j]
    return True, float(s)
