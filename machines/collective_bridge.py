"""Integer-only state/event registry and ternary quantum jumps."""
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
from math import gcd
from pathlib import Path
with redirect_stdout(StringIO()):
    import digital_mirror as m
g=m.g

def ray(v):
    pivot=next(a for a in v if a!=(0,0))
    w=[g.mul(a,g.conj(pivot)) for a in v]
    d=0
    for a,b in w: d=gcd(gcd(d,a),b)
    return tuple((a//d,b//d) for a,b in w)

def payload(v):
    return '\n'.join(f'{i}|{a}|{b}' for i,(a,b) in enumerate(ray(v)))+'\n'
def digest(s): return sha256(s.encode('ascii')).hexdigest()
def event(parent,cut,op,v):
    return f'parent={parent}|cut={cut}|operator={op}|state={digest(payload(v))}'
def apply(cols,v):
    return [g.sm(g.mul(c[i],a) for c,a in zip(cols,v)) for i in range(27)]
def compose(a,b): return [apply(a,c) for c in b]
U=[g.frame(v) for v in m.basis]
J=U
checks=0
for n in (1,3,9):
    for v in m.basis:
        w=v
        for _ in range(n):w=g.frame(w)
        assert apply(J,v)==w
        checks+=1
    if n!=9:J=compose(J,compose(J,J))
print(f'JUMP|basis_comparisons={checks}|powers=1,3,9|PASS')
start=m.basis[m.I[(1,0,0)]]
pre,_=m.sequence(start,range(12));ref=m.mirror(pre,1,'phase')
assert [g.norm(a) for a in pre]==[g.norm(a) for a in ref]
assert payload(pre)!=payload(ref)
assert payload(pre)==payload([g.mul(a,(0,7)) for a in pre])
assert m.remote(pre,1)==m.remote(ref,1)
parent=digest(payload(start))
a=event(parent,12,'identity',pre);b=event(parent,12,'phase-B',ref)
assert digest(a)!=digest(b)
assert digest(b)!=digest(event(parent,11,'phase-B',ref))
assert digest(b)!=digest(event('0'*64,12,'phase-B',ref))
final,_=m.sequence(ref,range(12,13))
control=g.frame(start)
assert m.compare(final,control)=='841/2025'
# Three complete subsequent frames, jump may be used only after the event.
J3=compose(U,compose(U,U))
w=final
for _ in range(3):w=g.frame(w)
assert apply(J3,final)==w
assert ray(apply(J3,control))!=ray(w)
print('METATAG|global_phase_invariance=PASS|equal_probability_shadow_distinct_ray=PASS|remote_density=PASS|event_mutations=2/2|segmented_jump=PASS')
record='\n'.join([a,b,'state_before='+digest(payload(pre)),'state_after='+digest(payload(ref)),'event='+digest(b)])+'\n'
Path(__file__).with_name('collective_events.hbp').write_text(record)
print('EVENTS_SHA256|'+digest(record))
