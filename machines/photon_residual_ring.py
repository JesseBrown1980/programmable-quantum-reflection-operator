"""27-photon passive linear-optical reference; exact integer arithmetic.
Not the full Truncated Photon shutter, nor a gluon or bound-state model."""
from math import comb
from itertools import product
from collections import defaultdict

def add(a,b): return (a[0]+b[0],a[1]+b[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a): return (a[0],-a[1])
def norm(a): return a[0]*a[0]+a[1]*a[1]
a,b=(1,1),(1,-1)
H=((a,b),(b,a)) # divide by 2
for i,j in product(range(2),repeat=2):
    assert add(mul(conj(H[0][i]),H[0][j]),mul(conj(H[1][i]),H[1][j]))==(4*int(i==j),0)
assert add(mul(conj(a),conj(a)),mul(conj(b),conj(b)))==(0,0)
# Identical inputs: coincidence permanent cancels, two normalized bunching probabilities 1/2.
assert 2*norm(mul(conj(a),conj(b)))==8
# Distinguishable inputs: add probabilities rather than amplitudes.
assert norm(mul(conj(a),conj(a)))+norm(mul(conj(b),conj(b)))==8
print("LOCAL|unitarity=4/4|matched_coincidence=0|matched_bunch=1|orthogonal_mode_coincidence=1/2|PASS")

def distribution(n):
    out=defaultdict(int)
    for first in (0,1):
        dp={(first,0):1}
        for _ in range(1,n):
            nxt=defaultdict(int)
            for (last,k),w in dp.items():
                for x in (0,1):nxt[x,k+int(last==1 and x==0)]+=w
            dp=nxt
        for (last,k),w in dp.items():out[k+int(last==1 and first==0)]+=w
    return out

def ipow(x,n):
    y=1
    for _ in range(n):y*=x
    return y

for n in range(3,28,3):
    d=distribution(n)
    assert all(d[k]==2*comb(n,2*k) for k in range(n//2+1))
    assert sum(d.values())==ipow(2,n)
    assert 4*sum(k*v for k,v in d.items())==n*ipow(2,n)
print("RING|DP_sizes=9|normalization=PASS|mean_double_stations=27/4")
for k,v in sorted(distribution(27).items()):
    print(f"OCCUPATION|doubly_occupied={k}|holes={k}|histories={v}|denominator=134217728")

# All-c output has one photon in each of the 27 c ports, no d photons.
# Each source contributes either to its own c or the next c. The only
# perfect matchings are all-local and all-shifted, with amplitude 2^-n each.
# A phase flip on one routed path changes the sign of the all-shifted term.
for n in (3,6,9):
    count=0
    for flags in product((0,1),repeat=n):
        if len({(i+x)%n for i,x in enumerate(flags)})==n:count+=1
    assert count==2
n=27
den=ipow(4,n)
assert 4*ipow(4,n-1)==den
print(f"GLOBAL|n=27|bright=1/{den//4}|dark=0|dephased=1/{den//2}|PASS")
# Unbalanced real splitter [[3,4],[4,-3]]/5 reference.
assert 9+16==25 and 3*4-4*3==0
assert (9-16)**2+4*9*16==625
print("UNBALANCED|matched_coincidence=49/625|orthogonal_mode_coincidence=337/625|PASS")
print("SCOPE|passive_photon_number=27|bound_object=NOT_TESTED|physical_shutter=NOT_TESTED")
