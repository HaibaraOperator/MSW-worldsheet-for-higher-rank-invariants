"""Invert a published homogeneous X10 response using exact data.

Print the required nonpolar positions as a JSON template if no file is
given. Supply primitive indices for ranks 5 to 9 with known lower inputs.
At rank 10 the later absolute offsets are unavailable. Use differences
between solutions with identical lower ranks, or subtract the offsets
independently, and pass --differences. Never fill an unknown with zero.
"""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction
import json, gzip
from coefficients import DATA, rows, FILES, specialize, check_inputs, template

def block(r,branch):
    with gzip.open(DATA/'nonpolar_matrix.jsonl.gz','rt')as stream:
        return [t for t in map(json.loads,stream) if t['r']==r and t['branch']==FILES[branch]]

def label(t):
    return 'Omega_{r}_{d}_{j}'.format(**t)

def basis(r,branch):
    names=sorted(k for k in template(branch) if k.startswith(f'Omega_{r}_'))
    chosen=[t for t in block(r,branch)if t['use']]
    assert len(names)==len(chosen)
    return names,chosen,[[int(t['weights'].get(k,0))for k in names]for t in chosen]

def rational(A,b):
    if len(A)>6:
        try:
            from flint import fmpz_mat as Z
        except ImportError as exc:
            raise ValueError('Install python-flint for the larger exact systems.')from exc
        y=Z(A).solve(Z([[t]for t in b]))
        return [Fraction(int(t.p),int(t.q))for t in y.entries()]
    n=len(A)
    T=[list(map(Fraction,z+[v]))for z,v in zip(A,b)]
    for i in range(n):
        k=next(j for j in range(i,n)if T[j][i])
        T[k],T[i]=T[i],T[k]
        T[i]=[z/T[i][i]for z in T[i]]
        for j in range(n):
            if j!=i:T[j]=[z-T[j][i]*w for z,w in zip(T[j],T[i])]
    return [row[-1]for row in T]

def recover(r,branch,values,lower=None,differences=False):
    names,T,A=basis(r,branch)
    targets=[label(t)for t in T]
    if not isinstance(values,dict)or set(values)!=set(targets)or any(type(v)is not int for v in values.values()):
        raise ValueError('Expected exactly the nonpolar template keys with integer values.')
    b=[values[k]for k in targets]
    if differences:
        if lower:raise ValueError('Differences must keep all lower ranks fixed.')
    else:
        if any(t['j']>64 for t in T):
            raise ValueError('Absolute offsets beyond grade 64 are unavailable. Provide genuine differences.')
        lower=lower or {}
        check_inputs(lower,branch)
        if any(int(k.split('_')[1])>=r for k in lower):
            raise ValueError('Only lower-rank assignments may be supplied.')
        # Setting this rank to zero here extracts the polynomial constant
        # term in these variables. It does not assert a value for any pole.
        base={**lower,**dict.fromkeys(names,0)}
        offsets={label(t):specialize(t['Omega'],base) for t in rows(branch) if t['r']==r and label(t)in values}
        if any(set(z)-{'1'}for z in offsets.values()):
            raise ValueError('Required lower-rank inputs are missing.')
        b=[v-offsets[k].get('1',0)for k,v in zip(targets,b)]
        if any(v!=int(v)for v in b):raise ValueError('Nonintegral residual.')
        b=list(map(int,b))
    y=rational(A,b)
    if any(z.denominator!=1 for z in y):
        raise ValueError('These observations do not yield integral primitive polar entries.')
    y=list(map(int,y))
    assert b==[sum(v*u for v,u in zip(line,y))for line in A]
    return dict(zip(names,y))

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('rank',type=int,choices=range(5,11))
    p.add_argument('file',nargs='?',type=Path)
    p.add_argument('--branch',choices=('fixedgeo','gv'),default='gv')
    p.add_argument('--lower',type=Path)
    p.add_argument('--differences',action='store_true')
    a=p.parse_args()
    read=lambda file:json.loads(file.read_text(encoding='utf-8-sig'))
    if not a.file:
        print(json.dumps({label(t):None for t in basis(a.rank,a.branch)[1]},indent=2))
        return
    try:
        z=recover(a.rank,a.branch,read(a.file),read(a.lower)if a.lower else None,a.differences)
    except (ValueError,OSError)as e:
        p.error(str(e))
    print(json.dumps(z,indent=2))

if __name__=='__main__':main()
