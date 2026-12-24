# Exact rational arithmetic at random points: the identities in the proof of the proposition on the numbers z_i (Section 6).
# f = 1 - L - X, L = la r^2, X = x r^(1-n), W = 2L - (n-1)X. Functions are Taylor series at a point r0 (a square, so that r^(1/2) is rational).
# usage: python3 check_identities.py     The control (n-7 replaced by n-6) must fail.
import sys, random
from fractions import Fraction as F
K = 6
def mul(*us):
    a = us[0]
    for v in us[1:]: a = [sum(a[i]*v[k-i] for i in range(k+1)) for k in range(K+1)]
    return a
def add(*us): return [sum(c) for c in zip(*us)]
def sc(k, u): return [F(k)*c for c in u]
def rec(u):
    v = [1/u[0]]
    for k in range(1, K+1): v.append(-sum(u[i]*v[k-i] for i in range(1, k+1))/u[0])
    return v
def der(u): return [(k+1)*u[k+1] for k in range(K)]+[F(0)]          # the last coefficients are lost: only low orders are compared
def same(u, v, order): return all(u[k] == v[k] for k in range(order+1))
def point(rnd, control):
    root = F(rnd.randint(3, 9), rnd.randint(2, 5)); r0 = root**2
    la = F(rnd.randint(1, 9), rnd.randint(50, 90)); x = F(rnd.randint(1, 9), rnd.randint(5, 9)); n = rnd.randint(4, 16)
    def rpow(a):                                                      # a integer or half-integer
        a = F(a); c = [root**int(2*a)]
        for k in range(K): c.append(c[-1]*(a-k)/((k+1)*r0))
        return c
    out = {}
    one = [F(1)]+[F(0)]*K
    def fun(n, x):
        L = sc(la, rpow(2)); X = sc(x, rpow(1-n)); return L, X, add(one, sc(-1, L), sc(-1, X))
    L, X, f = fun(n, x)
    if f[0] == 0: return point(rnd, control)
    v0 = mul(rpow(n-2), f)
    out['v0'] = same(sc(-1, der(mul(rpow(2-n), der(v0)))), mul(rpow(-2), add(sc(2*(n-1), one), sc(-n, f))), 2) and same(mul(v0, rec(mul(rpow(n), f))), rpow(-2), 2)
    # a solution y of (r^n f y')' + 2(n-1) r^(n-2) y = 0 with random y(r0), y'(r0)
    A = mul(rpow(n), f); iA = rec(A); y = [F(rnd.randint(1, 9)), F(rnd.randint(-9, 9))]+[F(0)]*(K-1); flux0 = A[0]*y[1]
    for _ in range(K):
        q = sc(-2*(n-1), mul(rpow(n-2), y)); flux = [flux0]+[q[k]/(k+1) for k in range(K)]
        yp = mul(flux, iA); y = [y[0]]+[yp[k]/(k+1) for k in range(K)]
    G = mul(rpow(2), der(y)); f2 = mul(f, f)
    lhs = add(der(mul(rpow(n-2), f2, der(G))), sc(n, mul(rpow(n-4), f2, G)))
    out['equation for G'] = same(lhs, [F(0)]*(K+1), 2)
    def NN(n, f, P):
        g = rec(mul(f, f)); return add(der(mul(rpow(4-n), g, der(P))), sc(n, mul(rpow(2-n), g, P)))
    m = F(n-3, 2); W = add(sc(2, L), sc(-(n-1), X))
    left = mul(f2, rpow(n-2-m), NN(n, f, mul(rpow(m), f2)))
    right = add(sc(-F((n-1)*(n-9), 4), f2), sc(n-(6 if control else 7), mul(W, f)), sc(-2, mul(W, W)), sc(-2*(n-1)*(n+1), mul(X, f)))
    out['N P, general n'] = same(left, right, 2)
    out['last bracket'] = F((n-7)**2, 8)-F((n-1)*(n-9), 4) == -F(n*n-6*n-31, 8)
    L, X, f = fun(9, x)
    if f[0] == 0: return point(rnd, control)
    h = add(one, sc(-1, L)); f2 = mul(f, f)
    left = mul(rpow(4), f2, NN(9, f, mul(rpow(3), f2, h)))
    right = mul(X, add(sc(-8, mul(L, L)), sc(36, mul(h, L)), sc(28, mul(X, L)), sc(-176, mul(h, h)), sc(48, mul(h, X))))
    out['N P, n = 9'] = same(left, right, 2)
    out['square'] = same(add(sc(-8, mul(L, L)), sc(64, mul(h, L)), sc(-128, mul(h, h))), sc(-8, mul(add(L, sc(-4, h)), add(L, sc(-4, h)))), K)
    y = add(rpow(-4), sc(-6*la, rpow(-2)), sc(6*la*la, one)); f = add(one, sc(-1, L))
    out['solution without mass, n = 9'] = same(add(der(mul(rpow(9), f, der(y))), sc(16, mul(rpow(7), y))), [F(0)]*(K+1), 3)
    # linear coefficients of the reduced equations on S^p x S^q: second derivatives of R_S at b = y = 0, times r^2
    N = rnd.randint(1, 6); p = 2*N+1; q = rnd.randint(2, 9); n = p+q
    bb = F(n-1, p-1)*(16*N*(N+1)-32*N*(N+1)**2); yy = F(n-1, p-1)*p*(p-1)*F(4, p*p)+q*(n-1)*F(4, q*q)
    out['linearisation'] = (-bb/(2*p*(p-1)) == F(2*(n-1)*(p+1), p-1)) and (yy/(2*(F(1, p)+F(1, q))) == 2*(n-1))
    return out
rnd = random.Random(12); tot = {}; k = 60
for _ in range(k):
    for a, b in point(rnd, False).items(): tot[a] = tot.get(a, 0)+b
for a in tot: print(a, tot[a], "of", k)
ctrl = sum(point(rnd, True)['N P, general n'] for _ in range(20)); print("control: accepted", ctrl, "of 20 (must be 0)")
good = all(v == k for v in tot.values()) and ctrl == 0
print("RESULT check_identities", "PASSED" if good else "FAILED"); sys.exit(0 if good else 1)
