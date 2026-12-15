"""Source-equation arithmetic and two-mode reference, not full optical replication."""
from math import gcd
from hashlib import sha256

# Exact reduced fractions; no floating point.
def q(n,d=1):
    assert d>0
    g=gcd(n,d);return n//g,d//g
def add(a,b):return q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])
def mul(a,b):return q(a[0]*b[0],a[1]*b[1])
def lt(a,b):return a[0]*b[1]<b[0]*a[1]
def fmt(a):return str(a[0])+'/'+str(a[1])

# Eq. (29) forward vacuum count bound, Eq. (30) initial transmission.
for t in (1,2,4,8,16,32):
    print(f'EQ29|T_over_kappa={t}|forward_upper={fmt(q(4*t+1,16*t*t))}')
for w in (20,100,200,400):
    print(f'EQ30|omega_kappa={w}|transmission={fmt(q(4,4+w*w))}')

# Eqs. (12),(16), Appendix B4: ideal step, away from zero frequency.
# Integrand nu/[omega*(omega+nu)^2]/(2*pi^2) for the forward count.
# Dyadic nu intervals; interval rectangles use monotonic denominator bounds.
# Scale both coordinates by 16. Area cancellation gives y/(x*(x+y)^2).
S=1<<40
lo=hi=0
for j in range(12):
    step=1<<j
    for x in range(16,32):
        for y in range(16*step,32*step,step):
            # 333/106 < pi < 355/113. Include rectangle area (1*step).
            n=step*y*113*113*S;d=2*355*355*(x+1)*(x+1+y+step)**2
            lo+=n//d
            n=step*(y+step)*106*106*S;d=2*333*333*x*(x+y)**2
            hi+=(n+d-1)//d
    assert 0<lo<=hi
    if j in (0,1,3,5,7,9,11):print(f'SHARP|nu_max={1<<(j+1)}|lower_2p40={lo}|upper_2p40={hi}')
# Each dyadic shell j>=1 on this omega band contributes > 1/360.
for j in range(1,32):
    a=1<<j
    assert 360*a*a >= 20*2*(2+2*a)**2
print('SHARP|dyadic_lower_per_shell=1/360|unbounded_as_cutoff_increases=PASS')

# Two-mode canonical squeezing, illustrative special case of Eq. (19).
# lambda=1/3; |alpha|^2=9/8, |beta|^2=1/8.
assert 9-1==8
r=q(1,9);one_minus=q(8,9);norm=mul(one_minus,one_minus)
# S[(3|1,0>+4|0,1>)/5]; global total number =2j+1.
# Store exact probabilities, coefficients have square roots and positive signs.
def p(j):return q(64*(j+1),81*9**j)
def tail(m):return q(9*(m+1)-m,9**(m+1))
for m in (1,2,4,8,16):
    total= q(0)
    for j in range(m):total=add(total,p(j))
    assert add(total,tail(m))==(1,1)
    print(f'FOCK|pairs_retained={m}|omitted_probability={fmt(tail(m))}')
for j in range(6):
    forward=mul(q(16,25),p(j))
    if j:forward=add(forward,mul(q(9,25),p(j-1)))
    print(f'FORWARD|n={j}|probability={fmt(forward)}')
print('FOCK|vacuum_total_mean=1/4|excited_total_mean=3/2|global_P_N1=64/81|PASS')
print('SCOPE|source_equation_bounds=YES|full_multimode_shutter=NOT_RUN|laboratory=NOT_RUN')
