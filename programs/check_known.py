# Known solutions as a test: the rotating vacuum holes with equal angular momenta and a cosmological constant of either sign
# (Hawking, Hunter, Taylor-Robinson; Gibbons, Lu, Page, Pope), D = 2N+3, N = 1..4, inserted into the reduced equations. 40 digits. Needs mpmath.
import sys
from mpmath import mp, mpf, diff, sqrt, log
mp.dps=40; worst=mpf(0)
for N in (1,2,3,4):
    n=2*N+1
    for (m,a,lam,x0) in ((mpf('0.3'),mpf('0.2'),mpf('0.05'),mpf('1.7')),(mpf('0.4'),mpf('0.5'),mpf('-0.3'),mpf('1.9')),(mpf('0.7'),mpf('0.9'),mpf('0.11'),mpf('2.3'))):
        h=lambda x:1+2*m*a*a/x**(2*N+2)
        fx=lambda x:1-lam*x*x-2*m*(1+lam*a*a)/x**(2*N)+2*m*a*a/x**(2*N+2)
        Om=lambda x:2*m*a/(x**(2*N+2)*h(x))
        r=lambda x:x*h(x)**(mpf(1)/(2*n)); rp=lambda x:diff(r,x); D=lambda q:(lambda x:diff(q,x)/rp(x))
        b=lambda x:log(x/r(x)); f=lambda x:fx(x)*rp(x)**2; s=lambda x:sqrt(fx(x)/h(x))/sqrt(f(x)); g=lambda x:s(x)*f(x)
        from mpmath import exp
        j=D(Om)(x0)*r(x0)**(n+2)*exp(-4*N*b(x0))/s(x0)
        Lam=lam*n*(n+1)/2
        R=r(x0); bb=b(x0); ss=s(x0)
        RS=(4*N*(N+1)*exp(-2*bb)-2*N*exp(-4*(N+1)*bb))/R**2
        W=R**n*(RS-2*Lam)-exp(4*N*bb)*j*j/(2*R**(n+2))
        e=[D(lambda x:r(x)**(n+2)*exp(-4*N*b(x))*D(Om)(x)/s(x))(x0),
           D(s)(x0)/ss-(n-1)*R*D(b)(x0)**2,
           n*D(lambda x:r(x)**(n-1)*g(x))(x0)-ss*W,
           D(lambda x:r(x)**n*g(x)*D(b)(x))(x0)-ss*(mpf(2*(N+1))/n*R**(n-2)*(exp(-2*bb)-exp(-4*(N+1)*bb))+exp(4*N*bb)*j*j/(2*n*R**(n+2)))]
        w=max(abs(q) for q in e); worst=max(worst,w); print("N",N,"residuals",[mp.nstr(q,3) for q in e],"j",mp.nstr(j,5))
good = worst < mpf(10)**(-30)
print("RESULT check_known largest residual", mp.nstr(worst,3), "PASSED" if good else "FAILED")
sys.exit(0 if good else 1)
