# 위쪽 한계: C* (Krawczyk 상자 안의 정확한 해)가 반지름 r* 로 단위 정사각형을 덮음을 구간 산술로 확인.
# 유한 점 집합의 덮는 반지름 = 정사각형 안의 보로노이 꼭짓점, 보로노이 변과 정사각형 변의 교점, 정사각형 꼭짓점에서
# 가장 가까운 중심까지 거리의 최댓값. 모든 후보를 나열해
#   (a) 정사각형 밖이거나, (b) 다른 중심이 확실히 더 가깝거나 (보로노이 후보 아님), (c) 값 < r* 이 확실하거나,
#   (d) 활성 항목(값 = r* 가 방정식으로 정확히 성립)임
# 을 보인다. 정사각형 꼭짓점 4개는 정확히 r* (PROOF.md 의 정류 조건 논증)이며 여기서 구간으로 |값 - r*| 이 극히 작음을 함께 출력.
import sys, json, itertools, mpmath as mp
iv = mp.iv; iv.dps = 50; mp.mp.dps = 50
base = __file__.rsplit('/', 2)[0]
K = json.load(open(base + '/work/cstar11_krawczyk.json'))
def _p(t): return mp.mpf(t.strip('[]').split(',')[0])
Kz = [iv.mpf([_p(lo) - mp.mpf('1e-48'), _p(hi) + mp.mpf('1e-48')]) for lo, hi in K['K']]
a, b, c, d, e, r = Kz[:6]
h = iv.mpf(1)/2
C = [(a, b), (1-a, b), (c, d), (1-c, d), (h, h), (e, h), (1-e, h), (c, 1-d), (1-c, 1-d), (1-a, 1-b), (a, 1-b)]
def LO(x): return mp.mpf(x._mpi_[0])
def HI(x): return mp.mpf(x._mpi_[1])
def d2(P, Q): return (P[0]-Q[0])**2 + (P[1]-Q[1])**2
ACT_T = {(0, 4, 6), (1, 4, 5), (4, 5, 9), (4, 6, 10)}
ACT_B = {(0, 1, 2), (9, 10, 3), (0, 2, 2), (1, 3, 2), (7, 10, 3), (8, 9, 3), (2, 6, 0), (3, 5, 1), (5, 8, 1), (6, 7, 0)}
r2 = r*r
stats = {'outside': 0, 'notvor': 0, 'less': 0, 'active': 0, 'fail': 0}
maxless = mp.mpf(0)
def judge(q, own, key, active):
    global maxless
    if HI(q[0]) < 0 or LO(q[0]) > 1 or HI(q[1]) < 0 or LO(q[1]) > 1:
        stats['outside'] += 1; return
    R2 = d2(q, C[own[0]])
    for l in range(11):
        if l in own: continue
        if HI(d2(q, C[l])) < LO(R2): stats['notvor'] += 1; return
    if active:
        stats['active'] += 1; return
    if HI(R2) < LO(r2):
        stats['less'] += 1; maxless = max(maxless, HI(R2)); return
    stats['fail'] += 1; print('FAIL', key, q, R2)
for i, j, k in itertools.combinations(range(11), 3):
    A, B, Cc = C[i], C[j], C[k]
    dd = 2*(A[0]*(B[1]-Cc[1]) + B[0]*(Cc[1]-A[1]) + Cc[0]*(A[1]-B[1]))
    if LO(dd) <= 0 <= HI(dd):
        # 세 점이 한 직선 위: 외심 없음 (구간이 0 을 포함하면 실패로 처리)
        # 구조적으로 정확히 한 직선 위인 세 쌍 (중심 대칭 쌍 + 원 4, 또는 y=1/2 위의 4,5,6): 외심 없음
        if (i, j, k) in {(0, 4, 9), (1, 4, 10), (2, 4, 8), (3, 4, 7), (4, 5, 6)}: stats['outside'] += 1; continue
        stats['fail'] += 1; print('collinear?', i, j, k); continue
    ux = ((A[0]**2+A[1]**2)*(B[1]-Cc[1]) + (B[0]**2+B[1]**2)*(Cc[1]-A[1]) + (Cc[0]**2+Cc[1]**2)*(A[1]-B[1]))/dd
    uy = ((A[0]**2+A[1]**2)*(Cc[0]-B[0]) + (B[0]**2+B[1]**2)*(A[0]-Cc[0]) + (Cc[0]**2+Cc[1]**2)*(B[0]-A[0]))/dd
    judge((ux, uy), [i, j, k], ('T', i, j, k), (i, j, k) in ACT_T)
for i, j in itertools.combinations(range(11), 2):
    for side, (ax, v) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]):
        o = 1-ax; A, B = C[i], C[j]
        den = 2*(A[o]-B[o])
        if LO(den) <= 0 <= HI(den):
            # 이등분선이 변과 평행: 교점 없음. 정확히 평행인지(대칭쌍) 확인
            continue_ok = (HI(abs(den)) < mp.mpf('1e-40'))
            if continue_ok: stats['outside'] += 1; continue
            stats['fail'] += 1; print('parallel?', i, j, side); continue
        t = ((A[o]**2 - B[o]**2) + (A[ax]-v)**2 - (B[ax]-v)**2)/den
        q = [None, None]; q[ax] = iv.mpf(v); q[o] = t
        judge(tuple(q), [i, j], ('B', i, j, side), (i, j, side) in ACT_B)
for ci, Q in enumerate([(0, 0), (1, 0), (0, 1), (1, 1)]):
    Q = (iv.mpf(Q[0]), iv.mpf(Q[1]))
    ds = [d2(Q, C[l]) for l in range(11)]
    m = min(range(11), key=lambda l: LO(ds[l]))
    others = [l for l in range(11) if l != m]
    assert all(LO(ds[l]) > HI(ds[m]) for l in others)
    print('corner', ci, 'nearest', m, '|d - r*| <', mp.nstr(max(abs(HI(ds[m]) - LO(r2)), abs(HI(r2) - LO(ds[m]))), 3))
print(stats, 'max non-active value^2 =', mp.nstr(maxless, 12), ' r*^2 =', mp.nstr(LO(r2), 12))
print('UPPER OK' if stats['fail'] == 0 else 'UPPER FAILED')
