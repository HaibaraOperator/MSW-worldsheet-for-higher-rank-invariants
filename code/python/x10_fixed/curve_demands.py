"""After rebuilding calculation.zip, pass its X10-precise/fixed directory.

Trace the missing curve inputs in the 96 pre-existing evaluations. The
five one-input cases are also run at 0, 1, -1 and 2 as sensitivity tests.
The outputs are written to the supplied build directory.
"""
import sys
from pathlib import Path
if len(sys.argv)!=2:raise SystemExit('Pass the rebuilt X10-precise/fixed directory.')
folder=Path(sys.argv[1]).resolve()
if not (folder/'degree25.csv').is_file():raise SystemExit('Run the period-enabled rebuild first.')
sys.path.insert(0,str(folder))
from common import OUT,F,triplekey,emit,ground,floor
from geometric_recursion import sign
from multi_square import table
from long_group import extended
from collections import Counter
import endpoint_branch as ep

assert OUT==folder
ep.initialize()
A={(int(t['d']),int(t['i'])):int(t['Pplus'])for t in table('fixedgeo_curves.csv')}
V=extended()
M={triplekey(t):int(t['Omega'])for t in table('fixedgv_poles.csv')if t['Omega']}
for t in table('fixedgeo_poles.csv'):
    if t['state']=='input':
        r,d,j=triplekey(t)
        ep.a.rank_two_ends.FIXED_WEIGHTS[r,d,j-floor(ground(r,d))]=sign(r,d)*F(t['bar_Omega'])
ep.a.rank_two_ends.wt.cache_clear()

class Demand(dict):
    def __getitem__(self,k):
        if k not in A:need.add(k)
        return super().__getitem__(k)

D=Demand(A|V)
record=[];singles=[];freq=Counter()
for t in table('fixedgeo_missing.csv'):
    key=triplekey(t)
    need=set()
    m=t['method']
    x=ep.eval_one(key,m,D)
    assert x==M[key] and need
    assert t['first_missing'] in {str(h)for h in need}
    freq.update(need)
    for d in sorted({d for d,i in need}):
        v=sorted(i for l,i in need if l==d)
        record.append((*key,m,len(need),d,len(v),min(v),max(v),' '.join(map(str,v))))
    if len(need)==1:
        h,=need
        def f(z):
            return ep.eval_one(key,m,A|{h:z})
        c=f(0);a=f(1)-c
        assert f(-1)==c-a and f(2)==c+2*a and x==c+a*V[h]
        singles.append((*key,m,*h,c,a,V[h],x))
assert len(singles)==5 and len(freq)==1193 and sum(freq.values())==16476
assert freq[4,10]==90
emit('curve_demands.csv','r d j method total D count minimum maximum losses',record)
emit('curve_single.csv','r d j method D loss at_zero unit_change Pplus via_period',singles)
print(len(freq),'distinct supplemental inputs across',len(table('fixedgeo_missing.csv')),'requests')
for q in singles:print(q)
