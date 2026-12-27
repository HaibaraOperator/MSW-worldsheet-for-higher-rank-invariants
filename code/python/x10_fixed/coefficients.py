"""Read the X10 coefficient formulas in this repository. Python 3.10+, standard library.

    python coefficients.py 4 1 8 --branch gv
    python coefficients.py 4 2 7 --branch gv --set s_4_2_6=-1
    python coefficients.py 10 0 34 --branch geometric --rational
    python coefficients.py 7 2 50 --inputs partial.json --summary

Grade j is measured from q_lead of the representative d = min(mu, -mu mod r).
The default is the endpoint geometry. Use geometric for the earlier calculation.
All branches share the
MSW anomaly assumptions. The separate gv calculation assumes the fixed-flag
identities and both degree-26 equations. Use gv130 for the first equation alone.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import gzip
import json
import re

DATA = Path(__file__).resolve().parents[3] / 'data' / 'X10' / 'fixed'
FILES = {'endpoint':'endpoint', 'geometric': 'extended', 'gv': 'refined', 'gv130': 'constrained'}


def leading(r, d):
    return F(d*d - r*r*d, 2*r) % 1 - F(r**3 + 34*r, 24)


def template(branch):
    data = json.loads((DATA / (FILES[branch]+'_inputs.json')).read_text(encoding='utf8'))
    return {k for k, v in data.items() if v is None}


def rows(branch):
    with gzip.open(DATA / (FILES[branch]+'_through64.jsonl.gz'), 'rt', encoding='ascii') as handle:
        for line in handle:
            yield json.loads(line)


def key(row):
    return tuple(int(row[z]) for z in ('r', 'd', 'j'))


def lookup(r, d, j, branch='endpoint'):
    if not (1 <= r <= 10 and 0 <= d <= r//2 and 0 <= j <= 64):
        raise ValueError('Require 1 <= r <= 10, 0 <= d <= floor(r/2) and 0 <= j <= 64.')
    return next(q for q in rows(branch) if key(q) == (r,d,j))


@lru_cache(maxsize=100000)
def factors(term):
    if term == '1':
        return ()
    parts = []
    for token in term.split('*'):
        match = re.fullmatch(r'(binom2_)?((?:Omega|t|s)_\d+_\d+_\d+)', token)
        if match is None:
            raise ValueError(f'Invalid factor {token!r}')
        parts.append((token, match.group(2), 2 if match.group(1) else 1))
    return tuple(parts)


def check_inputs(values, branch):
    unknown = set(values) - template(branch)
    if unknown:
        raise ValueError('Unexpected or fixed input(s) ' + ', '.join(sorted(unknown)))
    if any(type(v) is not int for v in values.values()):
        raise ValueError('Use JSON integers for every assigned value.')


def specialize(poly, values):
    """Substitute signed integers. A missing name stays symbolic."""
    result = {}
    for term, coeff in poly.items():
        c = F(coeff)
        rest = []
        for token, name, degree in factors(term):
            if name in values:
                value = values[name]
                if type(value) is not int:
                    raise ValueError('Use integer values.')
                c *= value if degree == 1 else value*(value-1)//2
            else:
                rest.append(token)
        k = '*'.join(sorted(rest)) or '1'
        result[k] = result.get(k, 0) + c
    return {k:v for k,v in result.items() if v}


def coefficient(r, d, j, branch='endpoint', rational=False, values=None):
    values = {} if values is None else values
    check_inputs(values, branch)
    row = lookup(r,d,j,branch)
    return specialize(row['bar_Omega' if rational else 'Omega'], values)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('r', type=int)
    parser.add_argument('d', type=int)
    parser.add_argument('j', type=int)
    parser.add_argument('--branch', choices=FILES, default='endpoint')
    parser.add_argument('--rational', action='store_true')
    parser.add_argument('--inputs', type=Path, help='Partial JSON object with integer coordinates')
    parser.add_argument('--set', action='append', default=[], metavar='NAME=VALUE')
    parser.add_argument('--summary', action='store_true')
    a = parser.parse_args()
    try:
        values = {}
        if a.inputs:
            data = json.loads(a.inputs.read_text(encoding='utf-8-sig'))
            if not isinstance(data, dict):
                raise ValueError('The input file must contain a JSON object.')
            values = {k:v for k,v in data.items() if v is not None}
        for assignment in a.set:
            k,v = assignment.split('=',1)
            if k in values and values[k] != int(v):
                raise ValueError(f'Conflicting values for {k}.')
            values[k] = int(v)
        p = coefficient(a.r,a.d,a.j,a.branch,a.rational,values)
    except (OSError,ValueError) as error:
        parser.error(str(error))
    q = leading(a.r,a.d)+a.j
    names = {name for term in p for _,name,_ in factors(term)}
    result = dict(branch=a.branch, index='bar_Omega' if a.rational else 'Omega',
                  r=a.r, d=a.d, mu=-a.d % a.r, j=a.j, q_power=str(q))
    if not names:
        result['value'] = str(p.get('1',0))
    elif a.summary:
        result['variables'] = len(names)
        result['terms'] = len(p)
        result['degree'] = max(sum(e for _,_,e in factors(t)) for t in p)
    else:
        result['terms'] = {k:str(v) for k,v in p.items()}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
