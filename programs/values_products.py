# Floating point, not a proof: the numbers z_i of Section 6, -(r^n f y')' = z r^(n-2) y with y bounded at both horizons,
# f = 1 - la r^2 - x r^(1-n), r_h = 1, rho = r_h/r_c. Galerkin method with Legendre polynomials in log r. Needs numpy.
import sys
import numpy as np
from numpy.polynomial import legendre as Lg
def z(n,rho,K=60):
    c=1/rho; x=(1-c**-2)/(1-c**(-n-1)); la=1-x      # f(1)=0, f(c)=0
    x=(c**2-1)/(c**2-c**(1-n)); la=1-x
    L=np.log(c); t,w=Lg.leggauss(400); X=(t+1)*L/2; r=np.exp(X); f=1-la*r**2-x*r**(1-n)
    V=Lg.legvander(t,K); dV=np.array([Lg.legval(t,Lg.legder([0]*k+[1])) if k else 0*t for k in range(K+1)]).T*2/L
    W=w*L/2*r**(n-1)
    A=(dV*(W*f)[:,None]).T@dV; B=(V*W[:,None]).T@V
    s=1/np.sqrt(np.diag(B)); A=A*s*s[:,None]; B=B*s*s[:,None]
    e,Q=np.linalg.eigh(B); ok=e>1e-11; T=Q[:,ok]/np.sqrt(e[ok]); 
    return np.linalg.eigvalsh(T.T@A@T)[:4]
worst=9
for n in (4,5,6,7,8,9,10,12):
    out=[]
    for rho in (0.1,0.2,0.4,0.6,0.8,0.95,0.99):
        e=z(n,rho); out.append("%.3f/%.3f"%(e[1]/(2*n-2),e[2]/(2*n-2))); worst=min(worst,1-e[1]/(2*n-2))
    print("n",n,"z1/(2n-2), z2/(2n-2) at rho=.1 .2 .4 .6 .8 .95 .99:",*out)
print("RESULT values_products smallest 1 - z1/(2n-2):", worst, "PASSED" if worst > 0 else "FAILED")
sys.exit(0 if worst > 0 else 1)
