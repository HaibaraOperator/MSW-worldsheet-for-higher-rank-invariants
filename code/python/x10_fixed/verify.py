"""Independent checks of the published X10 data. Python 3.10+, standard library."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd
import csv
import gzip
import json
from coefficients import DATA, rows, key, factors, leading, template, specialize


def csv_rows(name):
    with (DATA / f'{name}.csv').open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def numeric(p):
    return not set(p) - {'1'}


def put(t, name, value):
    if value:
        t[name] = t.get(name,0) + value
        if not t[name]:
            del t[name]


def inspect_branch(branch, stem):
    inputs = template(branch)
    seen = set()
    table = csv_rows(stem+'_poles')
    poles = {key(t):t for t in table}
    assert len(poles) == len(table) == 970
    stats = Counter()
    fixed = Counter()
    retained = {}
    pivots = {}
    for row in rows(branch):
        r,d,j = k = key(row)
        assert 1 <= r <= 10 and 0 <= d <= r//2 and 0 <= j <= 64 and k not in seen
        seen.add(k)
        power = leading(r,d)+j
        assert F(row['q_power']) == power and (k in poles) == (power < 0)
        # Recompute Euler characteristic, quotient flux and rational covers
        # from the divided D4, D2 and Euler charges, independently of charge.py.
        c = F(r*r,2)-d
        charge = int(c-F(r,2))
        euler = F(r**3+17*r,6)-F(r*d,2)+F(d*d,2*r)-power-F(r**3+34*r,24)
        assert euler.denominator == 1
        omega = {k:int(v) for k,v in row['Omega'].items()}
        bar = {k:F(v) for k,v in row['bar_Omega'].items()}
        if omega=={'1':0}: omega.clear()
        if bar=={'1':0}: bar.clear()
        assert all(omega.values()) and all(bar.values())
        for term in omega:
            parts = factors(term)
            assert sum(e for _,_,e in parts)<=2
            assert all(z in inputs for _,z,_ in parts)
            inputs_seen = {n for _,n,_ in parts}
            assert all(int(name.split('_')[1])<=r for name in inputs_seen)
        if r<=5:
            retained[k] = omega
        check = omega.copy()
        for m in range(2,r+1):
            if gcd(r,charge,int(euler)) % m:
                continue
            a = r//m
            b = (a*(a-1)//2 - charge//m) % a
            b = min(b,a-b)
            j0 = power/m-leading(a,b)
            assert j0.denominator == 1
            if j0 >= 0:
                for tag,n in retained[a,b,int(j0)].items():
                    put(check, tag, F(n,m*m))
        assert check == bar, k
        fixed[r] += numeric(omega)
        if power >= 0:
            assert row['state']=='ordinary'
            continue
        t = poles[k]
        assert int(t['mu']) == -d % r and int(t['chi']) == euler
        assert F(t['q_power']) == power and F(t['q1']) == c
        assert F(t['E']) == power + F(r**3+34*r,24)
        if numeric(omega):
            assert numeric(bar) and row['state']==t['state']=='input'
            assert F(t['bar_Omega']) == bar.get('1',0)
            assert int(t['Omega']) == omega.get('1',0)
            assert F(t['bar_Omega'])-int(t['Omega']) == F(t['known_cover'])
            stats[r,'known'] += 1
            stats[r,'zero'] += int(t['Omega']) == 0
            if j < (r-1)*d*(r-d)//(2*r):
                assert int(t['Omega'])==0
        else:
            assert not t['Omega'] and not t['bar_Omega']
            if row['state']=='free':
                assert t['state']=='free' and omega=={f'Omega_{r}_{d}_{j}':1}
                assert t['measurement'] in inputs
            elif row['state']=='dependent':
                assert t['state']=='dependent' and r not in pivots
                pivots[r] = k
            else:
                assert branch in ('gv_open','gv130') and row['state']=='affine'
                assert k in ((4,2,6),(4,2,7)) or (branch=='gv_open' and k==(4,0,8))
        stats[r,'polar'] += 1
    assert len(seen)==2275 and len(poles)==970
    assert set(pivots)==({6,7,8,9,10} if branch in ('gv','fixedgeo') else {4,6,7,8,9,10})
    rank_table = csv_rows({'gv':'fixedgv','fixedgeo':'fixedgeo','gv_open':'refined','gv130':'constrained','geometric':'extended','endpoint':'endpoint'}[branch]+'_ranks')
    assert len(rank_table)==10
    for t in rank_table:
        r = int(t['r'])
        assert int(t['polar'])==stats[r,'polar']
        assert int(t['free'])==sum(int(z.split('_')[1])==r for z in inputs)
        if branch in ('gv_open','gv130'):
            assert int(t['numerical'])==stats[r,'known'] and int(t['fixed_to64'])==fixed[r]
        else:
            assert int(t['known'])==stats[r,'known'] and int(t['zero'])==stats[r,'zero']
    for t in csv_rows(stem+'_ranges'):
        r,d = int(t['r']),int(t['d'])
        last = max(j for a,b,j in poles if (a,b)==(r,d))
        holes = [j for j in range(last+1) if not poles[r,d,j]['Omega']]
        first = min(holes,default=last+1)
        assert (int(t['last_polar_j']),int(t['through_j'])) == (last,first-1)
        assert t['first_unknown_j']==(str(first) if holes else '')
        assert t['further_known']==','.join(str(j) for j in range(first,last+1) if j not in holes)
    counts = tuple(sum(stats[r,name] for r in range(1,11)) for name in ('known','zero'))
    print(branch, *counts, 'known and zero,', len(inputs), 'free,', sum(fixed.values()), 'fixed through grade 64')
    return poles


def compare(geom, gv):
    changes = {key(t):t for t in csv_rows('new_poles')}
    counts = Counter()
    for k,g in geom.items():
        v = gv[k]
        if k not in changes:
            assert g['Omega']==v['Omega']
            counts['inherited'] += bool(g['Omega'])
            continue
        t = changes[k]
        assert g['Omega']==t['geometric_Omega'] and v['Omega']==t['GV_Omega']
        assert v['bar_Omega']==t['GV_bar_Omega'] and v['Omega']
        comparison = ('same' if g['Omega']==v['Omega'] else 'different' if g['Omega'] else 'GV only')
        assert t['comparison']==comparison
        counts[comparison]+=1
    assert counts['inherited']==299
    for t in csv_rows('pieces'):
        k = key(t)
        assert sum(F(v) for v in t['GV_parts'].split(','))==int(gv[k]['Omega'])
        if t['geometric_parts']:
            assert sum(F(v) for v in t['geometric_parts'].split(','))==int(geom[k]['Omega'])
    curves = csv_rows('curve_check')
    assert len(curves)==163 and sum(int(t['difference'])!=0 for t in curves)==6
    print('Common start and additional predictions', dict(counts))


def check_endpoint(old, new, gv):
    from math import comb
    additions={key(t) for t in csv_rows('new_poles')}
    comps=csv_rows('endpoint_comparison')
    changed={key(t):t for t in csv_rows('endpoint_shifts')}
    covered={k for k in new if new[k]['Omega']}
    prior={k for k in old if old[k]['Omega']}
    assert prior<=covered and len(covered-additions)==299
    assert set(changed)=={k for k in prior if old[k]['Omega']!=new[k]['Omega']}
    assert len(comps)==len(covered&additions) and {key(t) for t in comps}==covered&additions
    for k in covered-additions:
        assert gv[k]['Omega']==new[k]['Omega']==old[k]['Omega']
    for k,t in changed.items():
        assert int(t['difference'])==int(new[k]['Omega'])-int(old[k]['Omega'])
    for t in comps:
        k=key(t)
        assert (old[k]['Omega'],new[k]['Omega'],gv[k]['Omega'])==(t['earlier_geometry'],t['endpoint'],t['GV'])
        assert int(t['difference'])==int(t['GV'])-int(t['endpoint'])
        assert int(t['cubic_effect'])==int(t['replace_cubic'])-int(t['endpoint'])
        assert int(t['residual'])==int(t['GV'])-int(t['replace_cubic'])==0
    for t in csv_rows('endpoint_tests'):
        assert int(t['fixed'])==int(t['via_period']) and not int(t['difference'])
    curves={(int(t['d']),int(t['i'])):int(t['Pplus']) for t in csv_rows('endpoint_curves')}
    for t in csv_rows('endpoint_curve_check'):
        d,i=int(t['d']),int(t['i'])
        assert curves[d,i]==int(t['endpoint'])
        assert int(t['GV'])-int(t['endpoint'])==int(t['difference'])
        assert int(t['GV'])-int(t['replace_cubic'])==int(t['residual'])==0
    terms=csv_rows('terminal_four_terms')
    kernels={int(t['i']):int(t['kernel']) for t in csv_rows('terminal_kernel')}
    charge,=csv_rows('terminal_four_charge')
    assert [F(t['q']) for t in terms]==[F(i,16) for i in (49,25,17,9)]
    parts=[int(t['signed']) for t in terms]
    assert parts==[int(charge['row'+str(i)]) for i in range(1,5)]
    assert -comb(11,2)*kernels[1]==int(charge['repeated'])
    assert sum(parts)+int(charge['repeated'])==int(charge['Omega'])==int(new[4,1,5]['Omega'])==154401569088
    assert new[4,1,5]['q_power']==charge['exponent']
    tri={int(t['chi']):t for t in csv_rows('terminal_relation')}
    y=int(tri[5]['rank_zero'])
    p=231200
    assert int(tri[5]['rank_one'])==y//2+5*p
    assert int(tri[5]['rank_minus_one'])==y-5*p
    assert int(tri[5]['dual_rank_one'])==y-5*p-288*int(tri[6]['rank_minus_one'])
    print('Endpoint vs previous geometry',len(covered-prior),'additional,',len(changed),'revised. With GV',
          sum(bool(int(t['difference'])) for t in comps),'differences, zero after cubic replacement.')


def sections():
    from math import comb
    for stem in ('equal_sections_ranks','cubic_six_ranks'):
        group=defaultdict(dict)
        for t in csv_rows(stem):
            h=int(t.get('h',2))
            N=int(t['N'])
            r=int(t['R'])
            v=F(t['polynomial'])
            assert v==F(t['correction'])+F(t['terminal'])
            group[h,N][r]=v
        for (h,N),row in group.items():
            assert set(row)==set(range(-h,2*h+1))
            for j in range(N):
                assert sum(c*comb(r+h,j)*(-1)**(r+h-j)for r,c in row.items()if r+h>=j)==0
    neg,=csv_rows('cubic_six_negative')
    pairs=csv_rows('cubic_six_pairs')
    assert sum(F(t['flag_half'])for t in pairs)==int(neg['flag'])
    assert sum(int(neg[k])for k in ('base','special','flag'))==int(neg['Rminus2'])
    for t in csv_rows('width_three_grass'):
        n,H=int(t['n']),int(t['sections'])
        assert all(comb(H,n-r)==int(t[name]) for r,name in
                   ((0,'R0'),(1,'R1'),(-1,'Rminus1'),(3,'R3'),(-3,'Rminus3'))
                   if 0<=n-r<=H)
        z,x,y=map(int,(t['R0'],t['R3'],t['Rminus3']))
        assert 3*int(t['R1'])==2*z+10*x-5*y and 3*int(t['Rminus1'])==2*z-5*x+10*y
    for t in csv_rows('width_three_extensions'):
        assert sum(int(t[k])for k in ('reverse','split','kernel'))-int(t['excluded'])==6
    curves={(int(t['d']),int(t['i'])):int(t['Pplus']) for t in csv_rows('endpoint_curves')}
    for row in csv_rows('cubic_six_totals'):
        j=int(row['loss'])
        assert int(row['Pplus'])==curves[3,j]==int(row['W'])-int(row['flags'])-int(row['marks'])
    assert curves[3,6]==-163511575952096
    hits={(int(t['D']),int(t['loss'])):int(t['fixed'])for t in csv_rows('endpoint_tests')}
    for t in csv_rows('equal_sections'):
        k=int(t['D']),int(t['loss'])
        assert int(t['positive'])+int(t['short'])==int(t['W'])
        if k in hits:assert int(t['W'])==hits[k]
        else:assert k[0]==1 and int(t['W'])==int(t['control'])
    print('Section identities and cubic inversion verified. Ordinary comparisons',len(hits))


def check_rank_four(gv):
    for D in (24,25,26):
        cases = csv_rows(f'pencil_{D}_solve')
        for row in cases:
            j,d = int(row['j']),int(row['d'])
            assert D==int(row['D']) and int(row['lowest_genus'])+int(row['loss'])==D*(D+1)//2+1
            low,same,aux,k = (F(row[z]) for z in ('lower','same','auxiliary','diagonal'))
            value = (low-same-aux)/k
            assert value==F(row['residue'])
            assert (-1)**(d+1)*value==F(row['bar_Omega'])==F(row['cover'])+F(row['Omega'])
            if gv[4,d,j]['Omega']:
                assert F(row['Omega'])==int(gv[4,d,j]['Omega'])
            elif D==26:
                scenario = int(row['scenario_x'])
                if j==6:
                    assert F(row['Omega'])==scenario
                else:
                    assert j==7 and 47*F(row['Omega'])+12480*scenario==-983275511095444505
    for row in csv_rows('pencil_23_25'):
        assert F(row['recovered'])==int(gv[4,1,int(row['j'])]['Omega'])
    assert [x for x in range(47) if (983275511095444505+12480*x)%47==0]==[31]
    terms = {key(t):t['Omega'] for t in rows('gv130') if t['r']==4 and F(t['q_power'])<0}
    for a,t in [(0,0), (17,-7), (-2,11)]:
        values = {'Omega_4_0_8':a,'t_4_2_6':t}
        def at(d,j):
            p = specialize(terms[4,d,j],values)
            assert numeric(p)
            return p.get('1',0)
        x,y = at(2,6),at(2,7)
        assert x==31+47*t and 12480*x+47*y==-983275511095444505
        assert at(1,8)+2*at(0,8)+16*x-4*y==-215998260217575856
    B, = csv_rows('degree26_next_constraint')
    h, a, b, w = (int(B[x]) for x in ('constant','coeff_A','coeff_t','W'))
    assert (a,b,w)==(-1012,39238648,14467428)
    assert gcd(-a,b)==4 and (h-w)%4==0
    assert gcd(-a//4,b//4)==1
    assert [t for t in range(253) if (w-h-b*t)%a==0]==[17]
    for row in csv_rows('degree26_next_tests'):
        A,t = int(row['A']),int(row['t'])
        assert int(row['calculated_W'])==h+a*A+b*t==w+int(row['minus_fixed'])
    new = template('gv_open')
    assert new == (template('gv130')-{'Omega_4_0_8','t_4_2_6'}) | {'s_4_2_6'}
    count = 0
    for left,right in zip(rows('gv130'),rows('gv_open'),strict=True):
        assert key(left)==key(right)
        if left['Omega']==right['Omega'] and left['bar_Omega']==right['bar_Omega']:
            continue
        count += any('s_4_2_6' in term for term in right['Omega'])
        # Degrees at most two, hence agreement at three points certifies the identity.
        for s in (-3,0,2):
            t=17+253*s
            A=-124283798415507620+9809662*s
            assert w==h+a*A+b*t
            for field in ('Omega','bar_Omega'):
                x = specialize(left[field], {'Omega_4_0_8':A,'t_4_2_6':t})
                y = specialize(right[field], {'s_4_2_6':s})
                assert x==y,(key(left),field,s)
    assert count==sum(int(row['parameter_to64']) for row in csv_rows('refined_ranks'))
    print('Rank-four equations and integral substitution verified in all',count,'affected formulas.')


def check_inverse():
    """Check the published sparse left inverse by exact forward multiplication."""
    matrices = defaultdict(lambda:defaultdict(Counter))
    labels = defaultdict(dict)
    for t in csv_rows('inversion_matrix'):
        r,i,j = int(t['r']),int(t['row']),int(t['column'])
        assert j<=i
        labels[r][i] = f"{t['d']}_{t['j']}"
        matrices[r][i][j] += int(t['signed_coefficient'])
    n = 0
    with gzip.open(DATA/'inversion_inverse.jsonl.gz','rt') as handle:
        inverse = {}
        for line in handle:
            z = json.loads(line)
            inverse[z['r'],f"{z['d']}_{z['j']}"] = {k:F(v) for k,v in z['from_B'].items()}
    for r,block in matrices.items():
        for i,row in block.items():
            assert abs(row[i])>=12
            result = {}
            for j,v in row.items():
                for label,c in inverse[r,labels[r][j]].items():
                    put(result,label,c*v)
            assert result=={labels[r][i]:1}, (r,i)
            n+=1
    assert n==len(inverse)==859
    print('All 859 rows of the square inverse verified.')


def closing(old,geo,gv):
    from math import comb
    traces=csv_rows('closure_comparison')
    t0={key(t):t for t in traces}
    known=lambda d:{k:int(t['Omega']) for k,t in d.items()if t['Omega']}
    G,V,P=map(known,(geo,gv,old))
    assert len(G)==508 and len(V)==616 and G.keys()<=V.keys()
    assert len(t0)==len(G)-299 and len(traces)==len(t0)
    assert {k for k,v in G.items()if V[k]!=v}=={k for k,t in t0.items()if int(t['difference'])}
    for k,t in t0.items():
        assert int(t['fixedgeo'])==G[k] and int(t['GV'])==V[k]
        assert int(t['earlier_cubic'])+int(t['reflection_effect'])==G[k]
        assert int(t['difference'])==V[k]-G[k]==0
    diff={key(t):t for t in csv_rows('closure_updates')}
    assert set(diff)=={k for k in V if V[k]!=P.get(k)}
    assert all(V[k]==int(t['Omega'])and str(P.get(k,''))==t['previous']for k,t in diff.items())
    assert [len([k for k in Q if k[0]==4])for Q in (G,V)]==[26,26]
    totals=defaultdict(F)
    for t in csv_rows('next5_terms'):
        totals[key(t),int(t['orientation'])]+=F(t['value'])
    assert len(totals)==12
    for t in csv_rows('next5_poles'):
        k=key(t)
        r,d,j=k
        h=int(t['h'])
        assert int(t['N'])==19-j and h==19+d-j
        assert F(t['primary'])==totals[k,d]==totals[k,5-d]
        assert h*F(t['residual'])+comb(h,2)*F(t['systems'])==F(t['pairs'])
        assert int(t['smaller'])==(11*12*45+21*3*3 if (d,j)==(2,9) else 0)
        assert int(t['terminal'])==(13*comb(10,6) if (d,j)==(2,9) else 0)
        assert G[k]==V[k]==int(t['Omega'])==sum(F(t[f])for f in ('primary','middle','pairs','smaller','terminal'))
    m,a,b=27,3,F(21,4)
    assert m**3*a**4*F(1,2)+4*m*m*a*a*b+4*m*b*b==F(3751677,4)
    assert dict((int(t['j']),F(t['kernel'])) for t in csv_rows('multi_gv_poles')if t['r']=='10')=={j:(F(3751677,4)if j==37 else 0)for j in range(31,38)}
    m=11
    d11=F(9*m*m,2)+2*m*F(21,4)
    assert d11==660==int(next(t['W']for t in csv_rows('fixedgeo_ordinary')if (t['D'],t['i'])==('11','31')))
    assert int(next(t['Pplus']for t in csv_rows('fixedgeo_curves')if (t['d'],t['i'])==('11','31')))==340553777900343062485163081131970179
    assert all(G[k]==V[k]for k in [(7,3,12),(9,2,21),(10,0,29),(10,1,26)])
    assert int(csv_rows('reflection_nine')[-1]['W'])==-10576467180720722
    for t in csv_rows('fold_seven'):
        assert G[key(t)]==int(t['Omega'])
        sign0=1 if t['d']=='1' else -1
        assert sum(F(t[z]) for z in ('singles','repeated','terminal'))*sign0==F(t['bar_Omega'])==G[key(t)]+F(t['cover'])
    for t in csv_rows('fold_adjacent'):
        a=int(t['A'])
        assert int(t['middle'])==-8937514379034651743-22*a
        assert int(t['Z'])==-114567955439811576-2*a
        assert int(t['target'])==int(csv_rows('fold_middle')[0]['bar_Omega'])
        assert int(t['residual'])==int(t['middle'])-int(t['target'])
        assert bool(int(t['residual']))==(a!=G[4,0,8])
    for t in csv_rows('fold_five_poles'):
        assert V[key(t)]==int(t['Omega'])==F(t['terminal'])+F(t['earlier'])
    for t in csv_rows('fold_m4')+csv_rows('fold_five_m4'):
        assert F(t['M'])==F(t['reflected'])+F(t['T'])-F(t['T_opposite'])==F(t['earlier'])+F(t['stripped'])
    for stem,H in [('multi_geo_',G),('multi_gv_',V)]:
        flags={key(t):t for t in csv_rows(stem+'flags')}
        for t in csv_rows(stem+'poles'):
            a=flags[key(t)]
            assert F(t['correction'])==F(a['two'])-F(a['repeated'])
            assert F(a['repeated'])==(2*int(a['M'])-int(a['marks']))*(2*F(a['one'])-F(a['double_sum']))
            bar=-sum(F(t[z])for z in ('earlier','equal','correction','kernel','terminal'))
            assert bar==F(t['bar_Omega'])==H[key(t)]+F(t['cover'])
            assert H[key(t)]==int(t['Omega'])
        coeff=defaultdict(dict)
        for t in csv_rows(stem+'basis'):
            coeff[int(t['deficit'])][int(t['n'])]=F(t['multiplier'])
        for t in csv_rows(stem+'ranks'):
            e,N,R=(int(t[k])for k in ('deficit','N','R'))
            assert N==18-e
            z=sum(v*comb(N,n-R) for n,v in coeff[e].items() if 0<=n-R<=N)
            assert z==F(t['polynomial'])==F(t['terminal'])+F(t['correction'])
    assert int(diff[5,2,5]['difference'])==-6
    for name,n0 in [('higher_15',6),('higher_23',5)]:
        tests=csv_rows(name)
        assert len(tests)==n0 and all(int(t['W'])==int(t['via_period']) and int(t['residual'])==0 for t in tests)
        if name=='higher_23':
            assert all(G[5,2,int(t['grade'])]==int(t['Omega_5_2']) for t in tests)
    for name in ('higher_five_poles','higher_charge_poles','four_next_charge'):
        for t in csv_rows(name):
            assert G[key(t)]==V[key(t)]==int(t['Omega'])
            if 'short'in t:
                assert F(t['terminal'])+F(t['short'])==F(t['bar_Omega'])==int(t['Omega'])+F(t['cover'])
    coeff=defaultdict(dict)
    for t in csv_rows('higher_five_basis'):
        coeff[int(t['deficit'])][int(t['n'])]=F(t['multiplier'])
    for t in csv_rows('higher_five_ranks'):
        e,N,R=(int(t[k]) for k in ('deficit','N','R'))
        L=sum(v*comb(N,n-R) for n,v in coeff[e].items()if 0<=n-R<=N)
        assert L==F(t['polynomial'])==F(t['terminal'])+F(t['correction'])
    assert int(diff[10,2,35]['difference'])==2442*int(diff[4,2,5]['difference'])
    curves={(int(t['d']),int(t['i'])):int(t['Pplus'])for t in csv_rows('fixedgeo_curves')}
    for t in csv_rows('closure_curve_check'):
        d,i=int(t['d']),int(t['i'])
        assert curves[d,i]==int(t['fixedgeo'])
        assert int(t['GV'])-curves[d,i]==int(t['difference'])
        if d==3 and 6<=i<=50:assert int(t['reflection_effect'])==1440*(i-6)
        assert int(t['GV'])==int(t['earlier_cubic'])+int(t['reflection_effect'])==curves[d,i]
    assert sum(bool(int(t['reflection_effect']))for t in traces)==47
    for t in csv_rows('reflection_cubic'):
        assert F(t['Pplus'])==curves[3,int(t['loss'])]==F(t['reflected'])+F(t['primitive'])+F(t['triple'])+F(t['products'])-F(t['reflected_products'])
    for t in csv_rows('reflection_rank_two'):
        assert int(t['M'])==int(t['chi'])*int(t['P3'])+int(t['unit_lower'])+int(t['kernel'])+int(t['terminal'])
        if t['predicted']:assert int(t['M'])==int(t['predicted'])
    for stem,D in [('square_geo_poles',G),('square_gv_poles',V)]:
        for t in csv_rows(stem):
            assert D[key(t)]==int(t['Omega'])==int(t['earlier'])-int(t['general'])-int(t['special'])-int(t['proper'])
    for t in csv_rows('seventh_poles'):
        assert int(t['last'])==comb(int(t['h']),2)*int(t['systems'])
        assert G[key(t)]==V[key(t)]==int(t['Omega'])==int(t['earlier'])+int(t['middle'])+int(t['last'])
    for t in csv_rows('seventh_check'):
        assert int(t['via_period'])==int(t['W']) and int(t['residual'])==0
        assert V[5,2,7]==int(t['Omega_5_2'])
    for t in csv_rows('seventh_26'):
        assert sum(int(v)for k,v in t.items()if k.startswith('x'))==int(t['via_period'])==int(t['fixed'])
        assert int(t['residual'])==0
    assert len(csv_rows('square_tests'))==8 and all(int(t['predicted'])==int(t['via_period']) and int(t['residual'])==0 for t in csv_rows('square_tests'))
    test={(int(t['D']),int(t['loss'])):int(t['via_period'])for t in csv_rows('closure_tests')}
    for t in csv_rows('fixedgeo_ordinary'):
        k=int(t['D']),int(t['i'])
        assert test[k]==int(t['W']) and int(t['inverted'])==(k in curves)
    p=defaultdict(dict)
    for t in csv_rows('equal_next_basis'):
        h,e,N,n=(int(t[k])for k in ('h','deficit','N','n'))
        assert N==3*h-e
        p[h,e][n]=F(t['multiplier'])
    terms={}
    for t in csv_rows('equal_next_ranks'):
        h,e,N,r=(int(t[k])for k in ('h','deficit','N','R'))
        y=sum(v*comb(N,n-r)for n,v in p[h,e].items() if 0<=n-r<=N)
        assert y==F(t['polynomial'])==F(t['terminal'])+F(t['correction'])
        terms[h,e,r]=F(t['terminal'])
    for t in csv_rows('equal_next_curves'):
        h,e,d,j=map(int,(t['h'],t['deficit'],t['D'],t['loss']))
        assert terms[h,e,1]+F(t['short'])==test[d,j]==int(t['W'])
    for t in csv_rows('equal_next_middle'):
        k=key(t)
        assert V[k]==G[k]==int(t['Omega'])
        assert -(terms[4,int(t['deficit']),0]+F(t['short']))==F(t['bar_Omega'])==V[k]+F(t['cover'])
    M,X,Y=[V[4,2,j]for j in (5,6,7)]
    A,Z=V[4,0,8],V[4,1,8]
    assert 12480*X+47*Y+1662521*(M-700207172341)==-983275511095444505
    prev={int(t['g']):int(t['GV_at_x0'])for t in csv_rows('degree26_boundary_affine')}
    period={(int(t['d']),int(t['g'])):int(t['GV'])for t in csv_rows('period130')}
    for t in csv_rows('closure_middle'):
        m,x=map(int,(t['M'],t['X']))
        assert 12480*x+47*F(t['inverted_Y'])+1662521*(m-700207172341)==-983275511095444505
        assert int(t['n130'])==period[26,130]
        assert int(t['n131'])==prev[131]-12838*(m-700207172341)-48*x
        assert int(t['n132'])==prev[132]+49*(m-700207172341)
    for t in csv_rows('closure_gv'):
        g=int(t['g'])
        delta={132:49*(M-700207172341),131:-12838*(M-700207172341)-48*X}.get(g,0)
        assert int(t['GV'])-prev[g]==int(t['delta'])==delta
    for t in csv_rows('closure_26')+csv_rows('closure_crosscheck'):
        d,j=int(t['d']),int(t['j'])
        assert F(t['Omega'])==V[4,d,j] and F(t['bar_Omega'])==F(gv[4,d,j]['bar_Omega'])
        assert F(t['lower'])-F(t['same'])-F(t['auxiliary'])==F(t['diagonal'])*F(t['residue'])
    target=int(csv_rows('degree26_next_count')[0]['W'])
    assert A*2+Z==-114567955439811576
    assert -269120334225768902572-1012*A==target==14467428
    for t in csv_rows('closure_adjacent'):
        a=int(t['A'])
        assert int(t['Z'])+2*a==2*A+Z
        assert int(t['W223'])-target==int(t['residual'])==-1012*(a-A)
        assert int(t['W224'])==-8191040766+281376*(a-A)
    lookup={key(t):t for t in rows('gv') if int(t['r'])<=4}
    checked=set()
    with gzip.open(DATA/'closure_rank4_j256.csv.gz','rt',encoding='ascii')as f:
        for t in csv.DictReader(f):
            r,d,j=k=key(t)
            assert k not in checked and r==4 and 0<=d<=2 and 0<=j<=256
            checked.add(k)
            y=F(t['bar_Omega']);x=int(t['Omega'])
            assert F(t['q_power'])==leading(r,d)+j
            assert y==x+F(t['cover'])==F(t['modular'])+F(t['mock'])
            assert F(t['mock'])==sum(F(t['term_'+k])for k in ('13','22','112','1111'))
            if j<=64:
                assert y==F(lookup[k]['bar_Omega'].get('1',0)) and x==int(lookup[k]['Omega'].get('1',0))
    assert len(checked)==771
    print('Rank 4, all 26 poles and 771 Jacobi coefficients. Fixed and GV differ at',sum(G[k]!=V[k]for k in G),'poles.')


def nonpolar_checks():
    from nonpolar import block, recover, label
    p=1000000007
    def eliminate(A):
        A=[[x%p for x in row]for row in A]
        n=len(A);m=len(A[0]);det=1;r=0
        for j in range(m):
            i=next((i for i in range(r,n)if A[i][j]),None)
            if i is None:continue
            if i!=r:
                A[i],A[r]=A[r],A[i]
                det=-det
            u=A[r][j]
            det=det*u%p
            z=pow(u,-1,p)
            for i in range(r+1,n):
                if A[i][j]:
                    c=A[i][j]*z%p
                    A[i][j:]=[(s-c*t)%p for s,t in zip(A[i][j:],A[r][j:])]
            r+=1
            if r==n:break
        return r,det%p if r==m==n else 0
    tests=csv_rows('nonpolar_tests')
    assert len(tests)==12
    for b,tag in [('gv','fixedgv'),('fixedgeo','fixedgeo')]:
        pol={key(v):v['Omega'] for v in rows(b)}
        for t in tests:
            if t['branch']!=tag:continue
            r=int(t['r'])
            T=block(r,b)
            names=sorted(k for k in template(b)if k.startswith('Omega_'+str(r)+'_'))
            n=len(names)
            assert n==int(t['unknown']) and len(T)==int(t['through'])
            slots=sorted(((d,j)for d in range(1+r//2) for j in range(100)if leading(r,d)+j>=0),
                         key=lambda k:(leading(r,k[0])+k[1],k[0]))
            assert slots[:len(T)]==[(w['d'],w['j'])for w in T]
            A=[[int(w['weights'].get(k,0))for k in names]for w in T]
            B=[s for s,w in zip(A,T)if w['use']]
            assert len(B)==n
            assert eliminate(B)==(n,int(t['det_mod_1000000007']))
            for s,w in zip(A,T):
                if w['j']<=64:
                    assert s==[int(pol[key(w)].get(k,0))for k in names]
            short=[k for k in slots if k[1]<=64]
            assert len(short)==int(t['through64'])
            assert len(short)>=n or [k for k in slots[:len(short)]]==short
            assert int(t['rank64'])==min(n,len(short))==n-int(t['nullity64'])
            if t['skip']:
                assert b=='gv' and r==9 and t['skip']=='83' and n==83
                v={w['measurement']:int(w['delta'])for w in csv_rows('nonpolar_null9')}
                assert set(v)==set(names)and gcd(*v.values())==1
                y=[sum(z*v[k] for z,k in zip(s,names))for s in A]
                assert not any(y[:n]) and y[n] and int(t['first_n_rank'])==n-1
            else:assert int(t['first_n_rank'])==n and len(T)==n
            if r!=5:continue
            front=[u for u in csv_rows('nonpolar_front5')if u['branch']==tag]
            assert [key(w)[1:]for w in T]==[(int(w['d']),int(w['j']))for w in front]
            coordinates=[t['free']for t in csv_rows(tag+'_directions')if t['r']=='5']
            assert coordinates==names
            assert B==[[int(w[f'x{i+1}'])for i in range(n)]for w in front]
            assert all(w['constant']==t['constant']for w,t in zip(T,front))
            if b=='gv':
                from itertools import permutations
                def summand(p):
                    t=1
                    for i,j in enumerate(p):
                        t*=B[i][j]*(-1)**sum(k>j for k in p[:i])
                    return t
                D=9401347683257836950
                assert sum(map(summand,permutations(range(4))))==-D
                u=[294639784483636700,101531165741708550,1019193768134153,96357461652650]
                assert gcd(D,*u)==1
                assert [sum(h*x for h,x in zip(u,v))for v in zip(*B)]==[-D*(2**i)for i in range(4)]
            first=[pol[key(w)]for w in T]
            assert all(w['constant']==f['1']for w,f in zip(T,first))
            D=[u for u in csv_rows('nonpolar_predictions5')if u['branch']==tag]
            assert len(D)==158-n and [(int(w['d']),int(w['j']))for w in D]==short[n:]
            for w in D:
                poly=pol[5,int(w['d']),int(w['j'])]
                h=int(w['divisor'])
                c=[int(w['t'+str(i+1)])for i in range(n)]
                assert h>0 and gcd(h,*c)==1
                for k in ['1']+names:
                    val=sum(x*int(f.get(k,0))for x,f in zip(c,first))
                    if k=='1':val+=int(w['constant'])
                    assert val==h*int(poly.get(k,0))
            probe={k:(i+1)**3*(-1)**i for i,k in enumerate(names)}
            measured={label(w):int(specialize(f,probe)['1'])for w,f in zip(T,first)}
            assert recover(5,b,measured)==probe
            try:recover(5,b,dict(measured,**{label(T[0]):measured[label(T[0])]+1}))
            except ValueError:pass
            else:raise AssertionError('A unit change in the first observation should fail the integral image test.')
    print('Nonpolar response matrices, rank-nine null vector and all 306 rank-five identities verified.')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--matrix',action='store_true',help='Also multiply out all ten rational block inverses')
    a = parser.parse_args()
    if not __debug__:
        parser.error('Enable Python assertions.')
    g = inspect_branch('geometric','extended')
    prior = inspect_branch('gv130','gv')
    v = inspect_branch('gv_open','gv')
    assert prior==v
    compare(g,v)
    check_endpoint(g,inspect_branch('endpoint','endpoint'),v)
    check_rank_four(v)
    closing(v,inspect_branch('fixedgeo','fixedgeo'),inspect_branch('gv','fixedgv'))
    sections()
    nonpolar_checks()
    if a.matrix:
        check_inverse()


if __name__ == '__main__':
    main()
