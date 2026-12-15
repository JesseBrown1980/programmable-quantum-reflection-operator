"""Exact reversible in-flight interventions on the inherited Z3 split frame."""
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
from pathlib import Path
with redirect_stdout(StringIO()):
    import three_box_gauge as g

B,I,F=g.B,g.I,g.F
basis=[[(int(i==j),0) for i in range(27)] for j in range(27)]

def gate(v,k,inverse=False):
    if k<10:
        phase=(3,4 if inverse else -4)
        return [g.mul(a,phase if f[k] else (5,0)) for a,f in zip(v,F)],5
    j=k-10
    phase=(-2,-4 if inverse else 4)
    return [g.add(g.scale(a,15),g.mul(phase,g.sm(v[I[s[:j]+(t,)+s[j+1:]]] for t in range(3)))) for s,a in zip(B,v)],15

def sequence(v,ks,inverse=False):
    d=1
    for k in ks:
        v,factor=gate(v,k,inverse)
        d*=factor
    return v,d

def mirror(v,j,mode):
    if mode=='phase':
        return [g.scale(a,-1 if s[j] else 1) for a,s in zip(v,B)]
    return [v[I[s[:j]+((-s[j])%3,)+s[j+1:]]] for s in B]

def remote(v,j):
    # Full two-register reduced density numerator, not only diagonal marginals.
    rest=[k for k in range(3) if k!=j]
    pairs=[s for s in B if s[j]==0]
    def put(s,t): return I[s[:j]+(t,)+s[j+1:]]
    return [g.sm(g.mul(v[put(a,t)],g.conj(v[put(b,t)])) for t in range(3)) for a in pairs for b in pairs]

def compare(v,w): return g.rat(g.norm(g.dot(v,w)),g.norm2(v)*g.norm2(w))

def prob(v,j): return g.rat(sum(g.norm(a) for a,s in zip(v,B) if s[j]),g.norm2(v))

for k in range(13):
    cols=[gate(v,k)[0] for v in basis]
    d=gate(basis[0],k)[1]
    assert all(g.dot(a,b)==(d*d*int(i==j),0) for i,a in enumerate(cols) for j,b in enumerate(cols))
    for v,w in zip(basis,cols):
        back,_=gate(w,k,True)
        assert back==[g.scale(a,d*d) for a in v]
for v in basis:
    w,d=sequence(v,range(13))
    assert w==g.frame(v) and d==g.D
print('SOURCE|basis=27|stages=13|inner_products=9477|inverse_basis=351|PASS')
rows=[]; amps=[]; changed=0; checks=0
for name,start in [('localized',basis[I[(1,0,0)]]),('entangled',[(int(a==b and c==0),0) for a,b,c in B])]:
    base,D=sequence(start,range(13))
    for cut in range(14):
        partial,d=sequence(start,range(cut))
        back,b=sequence(partial,range(cut-1,-1,-1),True)
        assert b==d and back==[g.scale(a,d*d) for a in start]
        for j in range(3):
            for mode in ('flux','phase'):
                edited=mirror(partial,j,mode)
                assert g.norm2(edited)==g.norm2(partial)
                assert mirror(edited,j,mode)==partial
                assert remote(edited,j)==remote(partial,j)
                final,e=sequence(edited,range(cut,13))
                assert d*e==D and g.norm2(final)==g.norm2(base)
                assert all(g.physical(f) for a,f in zip(final,F) if a!=(0,0))
                overlap=compare(base,final)
                changed+=int(overlap!='1/1');checks+=1
                rows.append('|'.join([name,str(cut),str(j),mode,overlap,prob(final,2),prob(base,2)]))
                for i,a in enumerate(final): amps.append(f'{name}|{cut}|{j}|{mode}|{i}|{a[0]}|{a[1]}|{g.norm2(final)}')
print(f'MIRROR|branches={checks}|changed_rays={changed}|remote_density=PASS|involution=PASS|norm=PASS|Gauss=PASS|echo=28/28')
print('input|cut|register|mirror|fidelity_to_control|P_C|control_P_C')
for row in rows: print(row)
p=Path(__file__).with_name('digital_mirror_amplitudes.txt');p.write_text('\n'.join(amps)+'\n')
print('ROWS_SHA256|'+sha256(('\n'.join(rows)+'\n').encode()).hexdigest())
print('AMPLITUDES_SHA256|'+sha256(p.read_bytes()).hexdigest())
