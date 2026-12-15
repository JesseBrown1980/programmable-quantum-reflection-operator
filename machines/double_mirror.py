"""Two programmable mirrors, exact inherited Z3 frame, no floating arithmetic."""
from contextlib import redirect_stdout
from io import StringIO
from hashlib import sha256
from pathlib import Path
from itertools import product
with redirect_stdout(StringIO()):
    import digital_mirror as m

g=m.g
choices=list(product(range(3),('flux','phase')))
rows=[]
counts={}
for name,start in [('localized',m.basis[m.I[(1,0,0)]]),('entangled',[(int(a==b and c==0),0) for a,b,c in m.B])]:
    base,D=m.sequence(start,range(13))
    for k in range(14):
        pre,d=m.sequence(start,range(k))
        for l in range(k,14):
            for j,mode in choices:
                first=m.mirror(pre,j,mode)
                mid,e=m.sequence(first,range(k,l))
                for h,kind in choices:
                    second=m.mirror(mid,h,kind)
                    assert g.norm2(second)==g.norm2(mid)
                    assert m.remote(second,h)==m.remote(mid,h)
                    final,f=m.sequence(second,range(l,13))
                    assert d*e*f==D and g.norm2(final)==g.norm2(base)
                    F=m.compare(base,final)
                    same=(j,mode)==(h,kind)
                    if same and k==l: assert final==base
                    key=(name,'same' if same else 'different')
                    count=counts.setdefault(key,[0,0]);count[0]+=1;count[1]+=int(F=='1/1')
                    rows.append('|'.join(map(str,[name,k,l,j,mode,h,kind,F,m.prob(final,2)])))
                # A transported inverse mirror undoes first mirror across the intervening gates.
                back,b=m.sequence(mid,range(l-1,k-1,-1),True)
                assert b==e
                undo=m.mirror(back,j,mode)
                echo,c=m.sequence(undo,range(k,13))
                assert echo==[g.scale(a,e*e) for a in base] and d*c==D
for key,count in sorted(counts.items()):print('PAIR|'+ '|'.join(key)+'|trials='+str(count[0])+'|restored_rays='+str(count[1]))
assert len(rows)==7560
print('PAIR|branches=7560|coincident_same=168|transported_echo=1260|norm_and_remote=PASS')
# Compare a bare same mirror at the same cut versus separated across a noncommuting gate.
start=m.basis[m.I[(1,0,0)]];base,_=m.sequence(start,range(13))
for k,l in [(11,11),(11,12),(12,13)]:
    v,_=m.sequence(start,range(k));v=m.mirror(v,1,'phase');v,_=m.sequence(v,range(k,l));v=m.mirror(v,1,'phase');v,_=m.sequence(v,range(l,13))
    print(f'EXAMPLE|cuts={k},{l}|F={m.compare(base,v)}')
    for n in range(1,5):
        v=g.frame(v); control,_=m.sequence(start,range(13))
        for _ in range(n):control=g.frame(control)
        print(f'DELAY|cuts={k},{l}|frame={n}|C={m.prob(v,2)}|control={m.prob(control,2)}')
p=Path(__file__).with_name('double_mirror_rows.txt');p.write_text('\n'.join(rows)+'\n')
print('ROWS_SHA256|'+sha256(p.read_bytes()).hexdigest())
