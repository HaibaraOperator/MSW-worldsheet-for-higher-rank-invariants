"""Check the nine disputed quintic contributions and six controls.

Only the Python standard library is used. Run with assertions enabled.
Data are a short extract of snapshot 550b911008cb489397e8dc4a8929d980197ac4ec
https://github.com/HaibaraOperator/MSW-worldsheet-for-higher-rank-invariants
under data/GV&PT/X5/PT_X5.json, data/GV&PT/worldsheet/primitive.csv and
data/X5/modular/support_sign_audit.csv. Use --repo PATH to select another checkout.
The arithmetic compares two descriptions with some shared inputs. It does
not prove exhaustion of the geometrical strata or modify any MSW series.
"""
import argparse
import csv
import json
from math import comb
from pathlib import Path

# Includes initial zeros. No coefficients after these truncations are read.
numerator = {
    13: [0, 0, 15840500, -5335312000, -10480246202250, -2154690436479250],
    17: [0, 0, 28025500, -9779374500, -20008544114750, -4311359791565500],
    14: [0, 138000, -17353500, 52918653000, 40230003023125, 6851960114988750],
    18: [0, 0, -31681000, 11112593250, 22867033488500, 4958349437413000, 479660074214505750],
    22: [0, 0, -48740000, 17334280750, 36206650566000, 7977636765743000, 785176551262710500],
}
primitive = {
    1: [8625, -1138500, 3777474000, 3102750380125, 577727215123000],
    2: [-1218500, 441969250, 953712511250, 217571250023750, 22258695264509625],
}
# (r,d,j) -> (stored, fibre)
answers = {
    (6,13,23): (-29079516625256250, -29069351197618750),
    (7,13,29): (48532618465072500, 48515652716877500),
    (8,13,36): (75004955809657500, 74978736016992500),
    (9,13,42): (109499213561692500, 109460935468657500),
    (10,13,48): (-153018131772108750, -152964640590816250),
    (7,17,31): (129964613018550000, 129964839166050000),
    (8,17,39): (202927202783350000, 202927555890850000),
    (9,17,47): (298690601849650000, 298691121592150000),
    (10,17,55): (-420104911380137500, -420105642392012500),
    (9,14,44): (-40114927458000000,)*2,
    (10,14,50): (-56160898441200000,)*2,
    (9,18,49): (-41562887790923663500,)*2,
    (10,18,58): (-58573181635857672500,)*2,
    (9,22,51): (-63028967186483000000,)*2,
    (10,22,61): (-89249017536059928000,)*2,
}

def verify_extract(repo):
    source = repo / 'data/GV&PT'
    tab = json.loads((source / 'X5/PT_X5.json').read_bytes())['numerators']
    for d, p in numerator.items():
        assert tab[str(d)][:len(p)] == p
    with (source / 'worldsheet/primitive.csv').open(encoding='utf-8-sig') as f:
        h = {(int(t['mu']), int(t['grade'])): int(t['index'])
             for t in csv.DictReader(f) if t['model'] == 'X5'}
    for mu, x in primitive.items():
        assert x == [h[mu, mu+i] for i in range(len(x))]
    with (repo / 'data/X5/modular/support_sign_audit.csv').open(encoding='utf-8-sig') as f:
        tab = {(int(t['r']), int(t['d']), int(t['j'])):
               (int(t['stored_Omega']), int(t['fibre_Omega'])) for t in csv.DictReader(f)}
        assert tab == answers
    print('PASS  Extract agrees with source files.')

def s(n):
    return -1 if n % 2 else 1

def sections(r):
    return (5*r**3+25*r)//6

def check():
    N, C = 2875, 609250
    # Intrinsic curve weights, including the restored parameters.
    extra = {13: (20*N+35)*C, 17: -60*N*N,
             14: (24*C-3*35+1)*N, 18: 44*N*C, 22: -108*N*N}
    # Degree-zero DT series M(-q)^(-200) through order four.
    points = [1,0,0,0,0]
    for a in range(1,5):
        points = [sum(s((a+1)*k)*comb(200*a,k)*points[j-a*k]
                      for k in range(1+j//a)) for j in range(5)]
    assert points == [1, 200, 19500, 1234000, 56923950]
    changed = controls = 0
    for d, p in numerator.items():
        offset = d*(d+5)//10
        h = next(i for i, c in enumerate(p) if c)
        P, loss = offset-h, len(p)-h-1
        assert loss == (3 if d in (13,17) else 4)
        v = p[h:]
        for a in range(1, d+1):
            for _ in range(2):
                for k in range(a, len(v)):
                    v[k] += v[k-a]
        pt = [s(k-P)*c for k,c in enumerate(v)]
        mu = min(d % 5, (-d) % 5)
        for k, value in enumerate(pt):
            ell = 5 + P - d - k
            primitive_term = s(ell-1)*ell*primitive[mu][k]
            assert value == primitive_term + (extra[d] if k == loss else 0)
        dt = sum(points[loss-k]*p0 for k,p0 in enumerate(pt))
        print('degree',d,'m',loss-P,'PT',pt[-1],'excess',extra[d],'DT',dt)
        for (r,b,j),(stored,fibre) in answers.items():
            if d != b:
                continue
            U = sections(r)-r*d+P-loss
            matrix = 0
            if (r,d)==(6,13):
                q, ell = 16, 20
                m0 = sections(5)-6
                n = 2 + q-1 + ell+m0-1
                assert n == 155
                matrix = s(n)*3*q*(ell+m0)*N*N
                assert matrix == -55148250000
            actual = s(U-1)*U*dt + matrix
            assert actual == fibre
            assert actual-stored == s(U-1)*U*(1-s(loss))*extra[d]
            assert stored*actual > 0
            if actual != stored:
                changed += 1
            else:
                controls += 1
    assert (changed, controls) == (9,6)
    print('PASS  All nine fibre signs and six even-loss controls agree with the PT/DT test.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, default=Path(__file__).resolve().parents[4],
                        help='Root of the data checkout (default: this repository)')
    options = parser.parse_args()
    verify_extract(options.repo)
    check()
