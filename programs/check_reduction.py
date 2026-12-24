# Exact check of the reduced equations (E, w, s, g, b, a) of the paper: rotating charged holes with equal angular momenta, D = 2N+3, N = 1..4.
# A series solution with random data is inserted into all components of the Einstein-Maxwell equations at one point,
# in explicit coordinates t, r, psi, x_1..x_2N of the circle bundle over CP^N. Arithmetic modulo two primes.
# usage: python3 check_reduction.py            all components must be zero
#        python3 check_reduction.py control    one coefficient of the equation for b is changed: components must be wrong
import sys, random
CONTROL = len(sys.argv) > 1
def isprime(m):
    d, r = m-1, 0
    while d % 2 == 0: d//=2; r+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,m)
        if x in (1,m-1): continue
        for _ in range(r-1):
            x = x*x % m
            if x == m-1: break
        else: return False
    return True
def run(N, P, seed):
    rnd = random.Random(seed); R = lambda: rnd.randrange(2,P-2); inv = lambda x: pow(x%P,P-2,P); half = inv(2)
    n = 2*N+1; D = n+2
    # series in rho = r-r0, three Taylor coefficients c0+c1 rho+c2 rho^2
    def mul(u,v): return [u[0]*v[0]%P,(u[0]*v[1]+u[1]*v[0])%P,(u[0]*v[2]+u[1]*v[1]+u[2]*v[0])%P]
    def add(*us): return [sum(c)%P for c in zip(*us)]
    def sc(k,u): return [k*c%P for c in u]
    def rec(u): i=inv(u[0]); return [i, -u[1]*i*i%P, (u[1]*u[1]*i*i*i-u[2]*i*i)%P]
    r0,X,b1,a0,a1,w0,ph0,p,j,La,s0,g0 = [R() for _ in range(12)]
    rr=[r0,1,0]
    def rpow(k): return [pow(r0,k,P) if k>=0 else inv(pow(r0,-k,P)), k*(pow(r0,k-1,P) if k>=1 else inv(pow(r0,1-k,P)))%P, k*(k-1)*half*(pow(r0,k-2,P) if k>=2 else inv(pow(r0,2-k,P)))%P]
    def ex(c,b): # e^{c b}
        X0 = pow(X,c,P) if c>=0 else inv(pow(X,-c,P)); e=[0,c*b[1]%P,c*b[2]%P]
        return mul([X0,0,0],[1,e[1],(e[2]+e[1]*e[1]*half)%P])
    def rhs(b,a,s,g,bp,ap):
        y = add(sc(4*p,a),[j,0,0]); e4=ex(4*N,b); y2=mul(y,y)
        RS = mul(rpow(-2),add(sc(4*N*(N+1),ex(-2,b)),sc(-2*N,ex(-4*(N+1),b))))
        sp = mul(s,add(sc(n-1,mul(rr,mul(bp,bp))),sc(2*inv(n),mul(rpow(-1),mul(e4,mul(ap,ap))))))
        W = add(mul(rpow(n),add(RS,[-2*La,0,0])),sc(-half,mul(e4,mul(y2,rpow(-n-2)))),sc(-2*p*p,rpow(-n)),sc(-8*N,mul(ex(-4,b),mul(mul(a,a),rpow(n-4)))))
        G1 = sc(inv(n),mul(s,W))                                   # (r^{n-1} g)'
        c8 = 8 if not CONTROL else 9
        B1 = add(mul(s,add(sc(2*(N+1)*inv(n),mul(rpow(n-2),add(ex(-2,b),sc(-1,ex(-4*(N+1),b))))),sc(half*inv(n),mul(e4,mul(y2,rpow(-n-2)))),sc(-c8*inv(n),mul(rpow(n-4),mul(ex(-4,b),mul(a,a)))))),
                 sc(2*inv(n),mul(g,mul(rpow(n-2),mul(e4,mul(ap,ap))))))
        A1 = mul(s,add(sc(4*N,mul(rpow(n-4),mul(ex(-4,b),a))),sc(p,mul(e4,mul(y,rpow(-n-2))))))
        wp = mul(s,mul(y,mul(ex(4*N,b),rpow(-n-2))))
        return sp,G1,B1,A1,wp
    b=[0,b1,0]; a=[a0,a1,0]; s=[s0,0,0]; g=[g0,0,0]      # b0 = 0 in the exponent, X carries e^{b0}
    bp=[b1,0,0]; ap=[a1,0,0]
    for it in range(3):
        sp,G1,B1,A1,wp = rhs(b,a,s,g,bp,ap)
        s=[s0,sp[0],sp[1]*half%P]
        # r^{n-1} g = Gam ; Gam' = G1
        Gam=[rpow(n-1)[0]*g0%P,G1[0],G1[1]*half%P]; g=mul(Gam,rpow(1-n))
        q1=mul(rpow(n),g); bp1=(B1[0]-q1[1]*b1)*inv(q1[0])%P; bp=[b1,bp1,0]; b=[0,b1,bp1*half%P]
        q2=mul(mul(rpow(n-2),ex(4*N,b)),g); ap1=(A1[0]-q2[1]*a1)*inv(q2[0])%P; ap=[a1,ap1,0]; a=[a0,a1,ap1*half%P]
    w=[w0,wp[0],wp[1]*half%P]
    E=sc(p,mul(s,rpow(-n))); php=add(E,sc(-1,mul(w,ap))); ph=[ph0,php[0],php[1]*half%P]
    f=mul(g,rec(s))
    # polynomials of degree 2 in x^mu (coordinates t,r,psi,x1..x2N); (c,lin,quad) with quad symmetric, value = c+lin x+ x quad x
    Z=lambda:(0,[0]*D,[[0]*D for _ in range(D)])
    def S(u): v=Z(); l=v[1]; l[1]=u[1]; v[2][1][1]=u[2]; return (u[0],l,v[2])
    def pm(u,v):
        q=[[ (u[0]*v[2][i][k]+v[0]*u[2][i][k]+half*(u[1][i]*v[1][k]+u[1][k]*v[1][i]))%P for k in range(D)] for i in range(D)]
        return (u[0]*v[0]%P,[(u[0]*v[1][i]+v[0]*u[1][i])%P for i in range(D)],q)
    def pa(u,v): return ((u[0]+v[0])%P,[(x+y)%P for x,y in zip(u[1],v[1])],[[(x+y)%P for x,y in zip(q,z)] for q,z in zip(u[2],v[2])])
    def coord(i,c=1): v=Z(); v[1][i]=c%P; return v
    one=(1,[0]*D,[[0]*D for _ in range(D)])
    I=range(D); XI=range(3,D)
    J=lambda i: (i+1,1) if (i-3)%2==0 else (i-1,-1)     # d eta = 2 J: A = sum x dy - y dx
    eta=[Z() for _ in I]; eta[2]=one
    for i in XI: k,sg=J(i); eta[i]=coord(k,-sg)          # coefficient of dx is -y, of dy is +x
    zz=Z()
    for i in XI: zz[2][i][i]=1
    xdx=[Z() for _ in I]
    for i in XI: xdx[i]=coord(i)
    et0=[eta[i] if i>=3 else Z() for i in I]
    Sig=[[Z() for _ in I] for _ in I]
    neg=lambda u:(-u[0]%P,[-x%P for x in u[1]],[[-x%P for x in q] for q in u[2]])
    for i in XI:
        for k in XI:
            t=neg(pa(pm(xdx[i],xdx[k]),pm(et0[i],et0[k])))
            if i==k: t=pa(t,pa(one,neg(zz)))
            Sig[i][k]=t
    ew=[eta[i] for i in I]; ew[0]=S(sc(-1,w))
    U=S(mul(rpow(2),ex(2,b))); B2=S(mul(rpow(2),ex(-4*N,b)))
    g_=[[pa(pm(U,Sig[i][k]),pm(B2,pm(ew[i],ew[k]))) for k in I] for i in I]
    g_[0][0]=pa(g_[0][0],S(sc(-1,mul(f,mul(s,s))))); g_[1][1]=pa(g_[1][1],S(rec(f)))
    A=[pm(S(a),eta[i]) for i in I]; A[0]=S(ph)
    G=[[g_[i][k][0] for k in I] for i in I]
    d=[[[g_[i][k][1][l] for k in I] for i in I] for l in I]
    dd=[[[[2*g_[i][k][2][l][m]%P for k in I] for i in I] for m in I] for l in I]
    # inverse metric
    M=[G[i][:]+[int(i==k) for k in I] for i in I]
    for c in I:
        pv=next(i for i in range(c,D) if M[i][c]%P); M[c],M[pv]=M[pv],M[c]; iv=inv(M[c][c]); M[c]=[x*iv%P for x in M[c]]
        for i in I:
            if i!=c and M[i][c]: q=M[i][c]; M[i]=[(x-q*y)%P for x,y in zip(M[i],M[c])]
    H=[M[i][D:] for i in I]
    Gl=[[[half*(d[j_][m][k]+d[k][m][j_]-d[m][j_][k])%P for k in I] for j_ in I] for m in I]      # Gamma_{m,jk}
    Gu=[[[sum(H[i][m]*Gl[m][j_][k] for m in I)%P for k in I] for j_ in I] for i in I]
    # d_l Gamma^i_jk = H^{im}( d_l Gamma_{m,jk} - d_l g_{mb} Gamma^b_jk )
    def dG(l,i,j_,k): return sum(H[i][m]*(half*(dd[l][j_][m][k]+dd[l][k][m][j_]-dd[l][m][j_][k])-sum(d[l][m][b_]*Gu[b_][j_][k] for b_ in I)) for m in I if H[i][m])%P
    tr=[sum(Gu[i][i][k] for i in I)%P for k in I]
    Ric=[[0]*D for _ in I]
    for x in I:
        for y in range(x,D):
            v=sum(dG(i,i,x,y)-dG(x,i,i,y) for i in I)+sum(tr[m]*Gu[m][x][y] for m in I)-sum(Gu[i][x][m]*Gu[m][i][y] for i in I for m in I)
            Ric[x][y]=Ric[y][x]=v%P
    F=[[(A[v][1][u]-A[u][1][v])%P for v in I] for u in I]
    dF=[[[2*(A[v][2][l][u]-A[u][2][l][v])%P for v in I] for u in I] for l in I]
    Fu=[[sum(F[u][m]*H[m][v] for m in I)%P for v in I] for u in I]             # F_u^v
    FF=[[sum(Fu[u][m]*F[v][m] for m in I)%P for v in I] for u in I]
    F2=sum(H[u][v]*FF[u][v] for u in I for v in I)%P
    bad=0
    for u in I:
        for v in range(u,D):
            bad += (Ric[u][v]-2*La*inv(n)*G[u][v]-2*FF[u][v]+F2*inv(n)*G[u][v])%P!=0
    badm=0
    for v in I:
        t=0
        for m in I:
            for l in I:
                if H[m][l]: t+=H[m][l]*(dF[l][m][v]-sum(Gu[q][l][m]*F[q][v]+Gu[q][l][v]*F[m][q] for q in I))
        badm += t%P!=0
    return bad,badm
tot=0
for P in (2**61-1, 2**31-1):
    assert isprime(P)
    for N in (1,2,3,4):
        for seed in (11,12):
            r=run(N,P,seed*N); tot+=sum(r); print("p",P,"N",N,"D",2*N+3,"seed",seed,"wrong Einstein, Maxwell components:",r,flush=True)
good = (tot > 0) if CONTROL else (tot == 0)
print("RESULT check_reduction", "control," if CONTROL else "", "wrong components in all runs:", tot, "PASSED" if good else "FAILED")
sys.exit(0 if good else 1)
