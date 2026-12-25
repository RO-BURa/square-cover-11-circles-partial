# 2계 전진 자동미분 (값, 기울기, 헤세) — mpmath 구간(iv) 또는 mpf 위에서
import mpmath as mp
iv = mp.iv

class HD:
    __slots__ = ('v', 'g', 'h', 'n', 'ctx')
    def __init__(self, v, g, h, ctx):
        self.v = v; self.g = g; self.h = h; self.n = len(g); self.ctx = ctx
    @staticmethod
    def var(val, i, n, ctx):
        z = ctx.mpf(0)
        g = [z]*n; g[i] = ctx.mpf(1)
        h = [[z]*n for _ in range(n)]
        return HD(ctx.convert(val) if ctx is iv else ctx.mpf(val), g, h, ctx)
    def const(self, c):
        z = self.ctx.mpf(0); n = self.n
        return HD(self.ctx.convert(c) if self.ctx is iv else self.ctx.mpf(c), [z]*n, [[z]*n for _ in range(n)], self.ctx)
    def _w(self, o):
        return o if isinstance(o, HD) else self.const(o)
    def __add__(self, o):
        o = self._w(o); n = self.n
        return HD(self.v+o.v, [self.g[i]+o.g[i] for i in range(n)], [[self.h[i][j]+o.h[i][j] for j in range(n)] for i in range(n)], self.ctx)
    __radd__ = __add__
    def __neg__(self):
        n = self.n
        return HD(-self.v, [-x for x in self.g], [[-self.h[i][j] for j in range(n)] for i in range(n)], self.ctx)
    def __sub__(self, o): return self + (-self._w(o))
    def __rsub__(self, o): return self._w(o) + (-self)
    def __mul__(self, o):
        o = self._w(o); n = self.n; a, b = self.v, o.v
        g = [a*o.g[i] + b*self.g[i] for i in range(n)]
        h = [[a*o.h[i][j] + b*self.h[i][j] + self.g[i]*o.g[j] + self.g[j]*o.g[i] for j in range(n)] for i in range(n)]
        return HD(a*b, g, h, self.ctx)
    __rmul__ = __mul__
    def _unary(self, f0, f1, f2):
        n = self.n
        g = [f1*self.g[i] for i in range(n)]
        h = [[f1*self.h[i][j] + f2*self.g[i]*self.g[j] for j in range(n)] for i in range(n)]
        return HD(f0, g, h, self.ctx)
    def recip(self):
        a = self.v; inv = 1/a
        return self._unary(inv, -inv*inv, 2*inv*inv*inv)
    def __truediv__(self, o):
        o = self._w(o); return self * o.recip()
    def __rtruediv__(self, o): return self._w(o) * self.recip()
    def sqrt(self):
        s = self.ctx.sqrt(self.v)
        return self._unary(s, 1/(2*s), -1/(4*s*self.v))

# 덮기 함수들 (원 중심 좌표를 받아 값)
def f_T(A, B, C):
    # 외접원 반지름 = |AB||BC||CA| / (2|cross|), cross 부호는 상자 안에서 일정해야 함
    abx, aby = B[0]-A[0], B[1]-A[1]
    acx, acy = C[0]-A[0], C[1]-A[1]
    bcx, bcy = C[0]-B[0], C[1]-B[1]
    cr = abx*acy - aby*acx
    num2 = (abx*abx+aby*aby)*(acx*acx+acy*acy)*(bcx*bcx+bcy*bcy)
    return (num2/(4*cr*cr)).sqrt()

def f_B(A, B, side):
    # side: 0:x=0, 1:x=1, 2:y=0, 3:y=1 ; A,B 의 수직이등분선과 변의 교점에서 A 까지 거리
    ax, v = [(0, 0), (0, 1), (1, 0), (1, 1)][side]
    o = 1-ax
    t = ((A[o]*A[o]-B[o]*B[o]) + (A[ax]-v)*(A[ax]-v) - (B[ax]-v)*(B[ax]-v)) / (2*(A[o]-B[o]))
    d1 = t - A[o]; d2 = A[ax] - v
    return (d1*d1 + d2*d2).sqrt()


class HD3:
    """3계 전진 자동미분: 값 v, 기울기 g[i], 헤세 h[i][j], 3계 t[i][j][k]"""
    __slots__ = ('v', 'g', 'h', 't', 'n', 'ctx')
    def __init__(self, v, g, h, t, ctx):
        self.v, self.g, self.h, self.t, self.n, self.ctx = v, g, h, t, len(g), ctx
    @staticmethod
    def zeros(n, ctx):
        z = ctx.mpf(0)
        return [z]*n, [[z]*n for _ in range(n)], [[[z]*n for _ in range(n)] for _ in range(n)]
    @staticmethod
    def var(val, i, n, ctx):
        g, h, t = HD3.zeros(n, ctx); g = list(g); g[i] = ctx.mpf(1)
        return HD3(ctx.convert(val) if ctx is iv else ctx.mpf(val), g, h, t, ctx)
    def const(self, c):
        g, h, t = HD3.zeros(self.n, self.ctx)
        return HD3(self.ctx.convert(c) if self.ctx is iv else self.ctx.mpf(c), g, h, t, self.ctx)
    def _w(self, o): return o if isinstance(o, HD3) else self.const(o)
    def __add__(self, o):
        o = self._w(o); n = self.n; R = range(n)
        return HD3(self.v+o.v, [self.g[i]+o.g[i] for i in R], [[self.h[i][j]+o.h[i][j] for j in R] for i in R],
                   [[[self.t[i][j][k]+o.t[i][j][k] for k in R] for j in R] for i in R], self.ctx)
    __radd__ = __add__
    def __neg__(self):
        n = self.n; R = range(n)
        return HD3(-self.v, [-x for x in self.g], [[-self.h[i][j] for j in R] for i in R], [[[-self.t[i][j][k] for k in R] for j in R] for i in R], self.ctx)
    def __sub__(self, o): return self + (-self._w(o))
    def __rsub__(self, o): return self._w(o) + (-self)
    def __mul__(self, o):
        o = self._w(o); n = self.n; R = range(n); a, b = self, o
        v = a.v*b.v
        g = [a.v*b.g[i] + b.v*a.g[i] for i in R]
        h = [[a.v*b.h[i][j] + b.v*a.h[i][j] + a.g[i]*b.g[j] + a.g[j]*b.g[i] for j in R] for i in R]
        t = [[[a.v*b.t[i][j][k] + b.v*a.t[i][j][k]
               + a.g[i]*b.h[j][k] + a.g[j]*b.h[i][k] + a.g[k]*b.h[i][j]
               + b.g[i]*a.h[j][k] + b.g[j]*a.h[i][k] + b.g[k]*a.h[i][j] for k in R] for j in R] for i in R]
        return HD3(v, g, h, t, self.ctx)
    __rmul__ = __mul__
    def _unary(self, p0, p1, p2, p3):
        f = self; n = self.n; R = range(n)
        g = [p1*f.g[i] for i in R]
        h = [[p1*f.h[i][j] + p2*f.g[i]*f.g[j] for j in R] for i in R]
        t = [[[p1*f.t[i][j][k] + p2*(f.h[i][j]*f.g[k] + f.h[i][k]*f.g[j] + f.h[j][k]*f.g[i]) + p3*f.g[i]*f.g[j]*f.g[k]
               for k in R] for j in R] for i in R]
        return HD3(p0, g, h, t, self.ctx)
    def recip(self):
        x = self.v; i1 = 1/x; i2 = i1*i1
        return self._unary(i1, -i2, 2*i2*i1, -6*i2*i2)
    def __truediv__(self, o): return self * self._w(o).recip()
    def __rtruediv__(self, o): return self._w(o) * self.recip()
    def sqrt(self):
        x = self.v; s = self.ctx.sqrt(x)
        return self._unary(s, 1/(2*s), -1/(4*s*x), 3/(8*s*x*x))
