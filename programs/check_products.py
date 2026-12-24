# Exact check of the reduced equations of Section 6: vacuum holes with horizon S^p x S^q, p = 2N+1, in which S^p rotates with equal
# angular momenta. A series solution with random data is inserted into all components of Ric = (2 Lambda/n) g at one point, n = p+q,
# in explicit coordinates t, r, psi, x_1..x_2N, u_1..u_q. Arithmetic modulo two primes.
# usage: python3 check_products.py            all components must be zero
#        python3 check_products.py control    the coefficient 8N in the equation for b is changed to 9N: components must be wrong
import sys, random
CONTROL = len(sys.argv) > 1

def run(N, q, P, seed):
    rnd = random.Random(seed)
    R = lambda: rnd.randrange(2, P-2)
    inv = lambda x: pow(x % P, P-2, P)
    half = inv(2)
    p = 2*N+1; n = p+q; D = n+2
    r0, B0, Y0, b1, y1, w0, j, La, s0, g0 = [R() for _ in range(10)]   # B0 = e^b, Y0 = e^(2y/(pq)) at the point
    rp2 = (p-1)*inv(n-1) % P; rq2 = (q-1)*inv(n-1) % P
    # Taylor series c0 + c1 d + c2 d^2 in d = r - r0
    def mul(*us):
        a = us[0]
        for v in us[1:]:
            a = [a[0]*v[0] % P, (a[0]*v[1]+a[1]*v[0]) % P, (a[0]*v[2]+a[1]*v[1]+a[2]*v[0]) % P]
        return a
    def add(*us): return [sum(c) % P for c in zip(*us)]
    def sc(k, u): return [k*c % P for c in u]
    def rec(u):
        i = inv(u[0]); return [i, -u[1]*i*i % P, (u[1]*u[1]*i*i*i-u[2]*i*i) % P]
    def power(x, k): return pow(x, k, P) if k >= 0 else inv(pow(x, -k, P))
    def rpow(k): return [power(r0, k), k*power(r0, k-1) % P, k*(k-1)*half*power(r0, k-2) % P]
    kap = 2*inv(p*q) % P
    def ex(cb, cy, b, y):   # exp(cb*b + cy*2y/(pq)); b, y are given without their constant terms
        e = [0, (cb*b[1]+cy*kap*y[1]) % P, (cb*b[2]+cy*kap*y[2]) % P]
        return sc(power(B0, cb)*power(Y0, cy), [1, e[1], (e[2]+e[1]*e[1]*half) % P])
    c8 = 9 if CONTROL else 8
    def rhs(b, y, s, bp, yp):
        base = lambda u, v: add(sc(4*N*(N+1)*u, ex(-2, -q, b, y)), sc(-2*N*v, ex(-4*(N+1), -q, b, y)))
        pre = sc(n-1, rpow(-2)); ip = inv(p-1)
        RS = mul(pre, add(sc(ip, base(1, 1)), sc(q, ex(0, p, b, y))))
        RSb = mul(pre, sc(ip, base(-2, -4*(N+1))))
        RSy = mul(pre, add(sc(-2*inv(p)*ip, base(1, 1)), sc(2, ex(0, p, b, y))))
        ep = ex(4*N, -q, b, y)
        Om = sc(j*j*inv(4*rp2), mul(ep, rpow(-n-2)))
        sp = mul(s, sc(inv(n), rpow(1)), add(sc(p*(p-1), mul(bp, bp)), sc(inv(p)+inv(q), mul(yp, yp))))
        G1 = sc(inv(n), mul(s, add(mul(rpow(n), add(RS, [-2*La, 0, 0])), sc(-2, Om))))
        B1 = sc(inv(2*p*(p-1)), mul(s, add(sc(-1, mul(rpow(n), RSb)), sc(c8*N, Om))))
        Y1 = sc(inv(2*(inv(p)+inv(q))), mul(s, add(sc(-1, mul(rpow(n), RSy)), sc(-4*inv(p), Om))))
        wp = sc(j*inv(rp2), mul(s, ep, rpow(-n-2)))
        return sp, G1, B1, Y1, wp
    b = [0, b1, 0]; y = [0, y1, 0]; s = [s0, 0, 0]; bp = [b1, 0, 0]; yp = [y1, 0, 0]
    for _ in range(3):
        sp, G1, B1, Y1, wp = rhs(b, y, s, bp, yp)
        s = [s0, sp[0], sp[1]*half % P]
        g = mul([power(r0, n-1)*g0 % P, G1[0], G1[1]*half % P], rpow(1-n))
        k = mul(rpow(n), g)
        b2 = (B1[0]-k[1]*b1)*inv(k[0]) % P; y2 = (Y1[0]-k[1]*y1)*inv(k[0]) % P
        bp = [b1, b2, 0]; yp = [y1, y2, 0]; b = [0, b1, b2*half % P]; y = [0, y1, y2*half % P]
    w = [w0, wp[0], wp[1]*half % P]
    f = mul(g, rec(s))
    # functions of all coordinates up to second order: (value, gradient, half of the second derivatives)
    I = range(D)
    def Z(): return (0, [0]*D, [[0]*D for _ in I])
    def lift(u):
        v = Z(); v[1][1] = u[1]; v[2][1][1] = u[2]; return (u[0], v[1], v[2])
    def pm(u, v):
        return (u[0]*v[0] % P, [(u[0]*v[1][i]+v[0]*u[1][i]) % P for i in I],
                [[(u[0]*v[2][i][k]+v[0]*u[2][i][k]+half*(u[1][i]*v[1][k]+u[1][k]*v[1][i])) % P for k in I] for i in I])
    def pa(u, v):
        return ((u[0]+v[0]) % P, [(x+z) % P for x, z in zip(u[1], v[1])], [[(x+z) % P for x, z in zip(c, d)] for c, d in zip(u[2], v[2])])
    def ks(k, u): return (k*u[0] % P, [k*x % P for x in u[1]], [[k*x % P for x in c] for c in u[2]])
    one = (1, [0]*D, [[0]*D for _ in I])
    def coord(i, c=1):
        v = Z(); v[1][i] = c % P; return v
    X = range(3, 3+2*N); U = range(3+2*N, D)
    # round S^p: with x in C^N, eta = d psi + (x dy - y dx), dSigma^2 = (1-|x|^2) dx^2 - (x.dx)^2 - eta_0^2 up to third order
    eta0 = [Z() for _ in I]
    for i in X:
        eta0[i] = coord(i+1, -1) if (i-3) % 2 == 0 else coord(i-1, 1)
    xx = Z()
    for i in X: xx[2][i][i] = 1
    uu = Z()
    for i in U: uu[2][i][i] = 1
    Sig = [[Z() for _ in I] for _ in I]
    for i in X:
        for k in X:
            t = ks(-1, pa(pm(coord(i), coord(k)), pm(eta0[i], eta0[k])))
            Sig[i][k] = pa(t, pa(one, ks(-1, xx))) if i == k else t
    e = [eta0[i] for i in I]; e[2] = one; e[0] = lift(sc(-1, w))
    A = lift(sc(rp2, mul(rpow(2), ex(2, q, b, y)))); B = lift(sc(rp2, mul(rpow(2), ex(-4*N, q, b, y)))); C = lift(sc(rq2, mul(rpow(2), ex(0, -p, b, y))))
    met = [[pa(pm(A, Sig[i][k]), pm(B, pm(e[i], e[k]))) for k in I] for i in I]
    met[0][0] = pa(met[0][0], lift(sc(-1, mul(f, s, s)))); met[1][1] = pa(met[1][1], lift(rec(f)))
    conf = pa(one, ks(-half, uu))                                       # unit S^q: (1+|u|^2/4)^(-2) du^2
    for i in U: met[i][i] = pa(met[i][i], pm(C, conf))
    G = [[met[i][k][0] for k in I] for i in I]
    d1 = [[[met[i][k][1][l] for k in I] for i in I] for l in I]
    d2 = [[[[2*met[i][k][2][l][m] % P for k in I] for i in I] for m in I] for l in I]
    M = [G[i][:]+[int(i == k) for k in I] for i in I]                  # inverse metric
    for c in I:
        z = next(i for i in range(c, D) if M[i][c] % P); M[c], M[z] = M[z], M[c]
        v = inv(M[c][c]); M[c] = [x*v % P for x in M[c]]
        for i in I:
            if i != c and M[i][c]:
                q0 = M[i][c]; M[i] = [(x-q0*z0) % P for x, z0 in zip(M[i], M[c])]
    H = [M[i][D:] for i in I]
    low = [[[half*(d1[a][m][c]+d1[c][m][a]-d1[m][a][c]) % P for c in I] for a in I] for m in I]
    up = [[[sum(H[i][m]*low[m][a][c] for m in I if H[i][m]) % P for c in I] for a in I] for i in I]
    def dup(l, i, a, c):
        return sum(H[i][m]*(half*(d2[l][a][m][c]+d2[l][c][m][a]-d2[l][m][a][c])-sum(d1[l][m][z]*up[z][a][c] for z in I if d1[l][m][z])) for m in I if H[i][m]) % P
    tr = [sum(up[i][i][k] for i in I) % P for k in I]
    bad = 0
    for a in I:
        for c in range(a, D):
            v = sum(dup(i, i, a, c)-dup(a, i, i, c) for i in I)+sum(tr[m]*up[m][a][c] for m in I)-sum(up[i][a][m]*up[m][i][c] for i in I for m in I)
            bad += (v-2*La*inv(n)*G[a][c]) % P != 0
    return bad

tot = 0; runs = 0; quiet = 0
for P in (2**61-1, 2**31-1):
    for N, q in ((1, 2), (1, 3), (2, 2), (1, 5), (2, 3), (3, 2)):
        for seed in (5, 6):
            bad = run(N, q, P, 100*seed+10*N+q); tot += bad; runs += 1; quiet += bad == 0
            print("prime", P, "p", 2*N+1, "q", q, "D", 2*N+3+q, "seed", seed, "wrong components:", bad, flush=True)
good = quiet == 0 if CONTROL else tot == 0
print("RESULT check_products", "control," if CONTROL else "", runs, "runs, wrong components:", tot, "PASSED" if good else "FAILED")
sys.exit(0 if good else 1)
