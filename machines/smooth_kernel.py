"""Certified low-frequency bounds for arXiv:2510.21636v2 Eqs 98-103.
No numerical full-spectrum claim. kappa0=1, T=r; frequency units 1/T.
"""
from math import gcd

def rat(n,d):
    g=gcd(n,d);return str(n//g)+'/'+str(d//g)

# Exact lower bound for exp(-x) at x=i/16 via alternating Taylor at 1/16
# and multiplication of positive lower bounds on a fixed binary grid.
S=1<<48
N=16
# 1 - x + x^2/2 - x^3/6 is a lower bound at x=1/16.
e0=S*(6*N**3-6*N**2+3*N-1)//(6*N**3)
E=[S]
for i in range(256):E.append(E[-1]*e0//S)

# Approximate exp(-i theta) with certified complex error <= 2^-20
# Taylor remainder theta^25/25! <= 6^25/25! < 2^-18 for |theta|<=6;
# use order 36 for ample margin. Fixed-point errors bounded by 2^-20.
def phase(n,d):
    assert 0<=n<=6*d
    # Evaluate Taylor on exact rational theta, then round each term to grid.
    re=im=0
    num=den=1
    for j in range(37):
        term=S*num//den
        if j%4==0:re+=term
        elif j%4==1:im-=term
        elif j%4==2:re-=term
        else:im+=term
        num*=n;den*=d*(j+1)
    return re,im
# Remainder of complex exponential in real theta <= theta^37/37!.
fact=1
for j in range(1,38):fact*=j
assert (1<<22)*6**37<fact and 74*(1<<22)<S

# Source kernel positive mass = 1/2. Transformed coordinates:
# transition z=2T(1/(-x/T)-1/(-y/T)), t=1+y/T; z>=0, 0<=t<=1.
# density T exp(-z)[1-(1+z(1-t)/(2T))^-2].
# past z=2T(T/(-x)-1), w=2T(-y/T-1), density
# (1/2) exp(-z-w)[1-(1+z/(2T))^-2].
# In both regions use lower cell weights; total missing mass is bounded
# exactly by 1/2 minus sum. Fourier phase uses left corners.

def estimate(T,p,q): # p,q integer multiples of 1/(4T)
    a=2*T;M=0;re=im=0
    # z in [0,8], t in [0,1], w in [0,8].
    K=64
    for i in range(8*N):
        for j in range(K):
            d=N*K*a; n=d+i*(K-j-1)
            wt=T*E[i+1]*(n*n-d*d)//(n*n*N*K)
            # theta=(p*(1-t)/(1+z*(1-t)/a)+q*(1-t))/4
            dd=d+i*(K-j)
            nn=(K-j)*(p*d+q*dd)
            x,y=phase(nn,4*K*dd)
            M+=wt;re+=wt*x//S;im+=wt*y//S
        d=N*a;n=d+i
        for j in range(8*N):
            wt=E[i+j+2]*(n*n-d*d)//(2*n*n*N*N)
            # theta=(p/(1+z/a)+q*(1+w/a))/4
            nn=p*d*d+q*(d+j)*n
            x,y=phase(nn,4*d*n)
            M+=wt;re+=wt*x//S;im+=wt*y//S
    assert M<=S//2
    # transition phase variation <= (p+q)/(4K)+p/(4Na);
    # past <= (p+q)/(4Na). Use sum as a common upper bound.
    errnum=(p+q)*N*a+(2*p+q)*K
    errden=4*K*N*a
    # Per component: missing mass + phase error + conservative rounding.
    err=S//2-M+(M*errnum+errden-1)//errden+(M+(1<<20)-1)//(1<<20)+2*(8*N)*(K+8*N)
    # Fourier convention +i(omega*x+nu*y), so negative phase for x,y<0.
    print(f'FOURIER|T={T}|p={p}|q={q}|mass_lower_2p48={M}|real_lo={re-err}|real_hi={re+err}|imag_lo={im-err}|imag_hi={im+err}')
    assert re+err>=0 and im-err<=0

for T in (1,8,32):
    b=4*T+1
    # |Ghat|>=1/4 on omega,nu in [0,1/b]. Integrate [1/(2b),1/b]^2.
    lower=rat(113**2,576*355**2*b*b)
    upper=rat(4*T+1,16*T*T)
    print(f'COUNT|T_over_kappa={T}|strict_lower={lower}|upper={upper}')
    estimate(T,1,1)
    estimate(T,2,1)
print('SCOPE|actual_quadratic_kernel=YES|six_complex_enclosures=PASS|full_frequency_integral=OPEN')
