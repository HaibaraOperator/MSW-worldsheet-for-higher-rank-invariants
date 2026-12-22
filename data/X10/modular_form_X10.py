"""Exact X10 MSW q-series for arbitrary finite grade (Python >=3.10, standard library).

python modular_form_X10.py --grade 64 --output X10_q64.csv
By default the seeds come from modular_form_X10.csv in this directory.
No wall-crossing or GV tables are needed during expansion. See the seed
provenance in the CSV. This file implements the holomorphic q-series h,
with the real-analytic completions omitted. The main conventions are
arXiv:2301.08066 (5.11), arXiv:2312.12629 (4.3), arXiv:2612.02600 (6.2)
and the CYCLOPS companion doi:10.5281/zenodo.24757092. The modular parts
are refit over Q using only the principal parts recorded in the CSV.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from functools import cache
from math import ceil, comb, floor, isqrt
from pathlib import Path

def convolution(a, b, n):
    """Ordinary product up to and including index n."""
    c = [0] * (n+1)
    for i, x in enumerate(a[:n+1]):
        if x:
            for j, y in enumerate(b[:n+1-i]):
                if y:
                    c[i+j] += x*y
    return c

def add_scaled(out, a, scalar, shift=0):
    for j in range(max(-shift, 0), min(len(a), len(out)-shift)):
        out[j+shift] += scalar*a[j]

def power(a, k, n):
    v = [1] + [0]*n
    while k:
        if k % 2:
            v = convolution(a, v, n)
        k //= 2
        if k:
            a = convolution(a, a, n)
    return v

@cache
def eisenstein(w, n):
    t = {2:-24, 4:240, 6:-504}[w]
    v = [1] + [0]*n
    for d in range(1, n+1):
        x = t*d**(w-1)
        for i in range(d, n+1, d):
            v[i] += x
    return v

@cache
def eta(k, n):
    """Coefficients after removing q^(k/24), via the logarithmic derivative."""
    e = eisenstein(2, n)
    a = [1]
    for m in range(1, n+1):
        x, rem = divmod(k*sum(e[i]*a[m-i] for i in range(1,m+1)), 24*m)
        assert not rem
        a.append(x)
    return a

@cache
def H12(N):
    """12 times H(N). Include imprimitive reduced positive binary forms."""
    if N < 0 or N % 4 not in (0,3):
        return 0
    if N == 0:
        return -1
    total = 0
    for a in range(1, isqrt(N//3)+1):
        for b in range(N%2, a+1, 2):
            c, rem = divmod(N+b*b, 4*a)
            if rem or c<a:
                continue
            if a == c == b:
                total += 4
            elif a == c and not b:
                total += 6
            else:
                total += 12 if b in (0,a) or a==c else 24
    return total

def G24(x, n):
    """24 G_x^(3) with the fractional power ((-x^2) mod 12)/12 removed."""
    out = []
    for j in range(n+1):
        D = 12*j + (-x*x)%12
        extra = 3*H12(D//9) if x%3==0 and D%9==0 and (D//9+(x//3)**2)%4==0 else 0
        out.append(H12(D)+extra)
    return out

@cache
def vw9(n):
    """9 q^(mu/3) f_{3,mu}, mu=0,1. Manschot, arXiv:1709.10098,
    Appendix A, (A.2)-(A.4). In S2 the third term has BOTH squares.
    Work with numerator scale 720. All intermediate operations are integral.
    """
    e = eisenstein(2,n)
    num = [[0]*(n+1) for _ in range(2)]
    num[0][0] = 39
    add_scaled(num[0], e, 30)
    add_scaled(num[0], convolution(e,e,n), 10)
    add_scaled(num[0], eisenstein(4,n), 1)
    s1e = [[0]*(n+1) for _ in range(2)]
    def denom(a, p, bound):
        # (1-q^a)^(-p), using (-1)^p q^(-ap) (1-q^(-a))^(-p) for a<0.
        sign = -1 if a<0 and p%2 else 1
        v = max(-a*p, 0)
        for i, ell in enumerate(range(v, bound+1, abs(a))):
            yield ell, sign*comb(i+p-1,p-1)

    K = isqrt(n//3)
    for k in range(-K,K+1):
        base = 3*k*k
        num[0][base] -= 3240*k*k
        for mu in (0,1):
            a = 3*k-mu
            if a == 0:
                continue
            u = k-mu
            for p,c,ec in [(1,-360*(u+1),360*(u+1)),
                           (2,360*(9*u*u+33*u+31),-360),
                           (3,-720*(15*u+34),0),(4,720*19,0)]:
                for j,z in denom(a,p,n-base):
                    num[mu][base+j] += z*c
                    s1e[mu][base+j] += z*ec
    for mu in (0,1):
        add_scaled(num[mu],convolution(e,s1e[mu],n),1)

    T = [0]*(n+1)
    # Q >= 3 max(u^2,v^2)/4. Negative powers cancel in the geometric
    # expansions, so each term of S2 times its outer power starts at >= Q.
    M = isqrt(4*n//3)
    for u in range(-M,M+1):
        for v in range(-M,M+1):
            Q = u*u+v*v+u*v
            if Q>n:
                continue
            T[Q] += 1
            num[0][Q] += 120*(u+2*v)**2
            for mu in (0,1):
                a, b = 2*u+v-mu, v-u
                if not a or not b:
                    continue
                base = Q + (a if not mu else 0)
                linear = -1440*(a+b+1)
                const = 360*((a+b-2)**2-8)
                for p,t,pref,c in [(1,3,b,2880),(3,1,a,2880),(2,2,0,2880),
                                   (1,2,b,linear),(2,1,a,linear),(1,1,0,const)]:
                    start = base+pref
                    for ja,za in denom(a,p,n-start-max(-b*t,0)):
                        for jb,zb in denom(b,t,n-start-ja):
                            assert start+ja+jb>=Q
                            num[mu][start+ja+jb] += c*za*zb
    assert T[0] == 1
    for a in num:
        for j in range(n+1):
            a[j] -= sum(T[i]*a[j-i] for i in range(1,j+1) if T[i])
        for j in range(n+1):
            a[j], rem = divmod(a[j],80)
            assert not rem
    return num

def leading(r, d):
    return -F(r**3+34*r,24) + F((r-1)*d*(r-d),2*r)%1

def eta_den(r):
    return r**3+34*r + (3*r if r%2 and r!=1 else 0)

def theta_weight(r):
    return F(0) if r==1 else F(3 if r%2 else 1,2)

def theta(r,d,n):
    """Lowest exponent and the coefficients after removing it, with scale.
    Even r: sum q^((r*k+d)^2/(2r)).
    Odd r>1: sum (-1)^(k+d) (k+1/2+d/r) q^(r(k+1/2+d/r)^2/2).
    Rank one uses constant 1.
    """
    if r==1:
        return F(0), [1]+[0]*n, 1
    p = F((r-2*d)**2,8*r) if r%2 else F(d*d,2*r)
    v = [0]*(n+1)
    K = isqrt(2*(n+1)//r)+3
    for k in range(-K,K+1):
        if r%2:
            t = 2*r*k+r+2*d
            idx = F(t*t,8*r)-p
            c = (-1 if (k+d)%2 else 1)*t
        else:
            idx = F((k*r+d)**2,2*r)-p
            c = 1
        assert idx.denominator==1 and idx>=0
        if idx<=n:
            v[int(idx)] += c
    return p,v,(2*r if r%2 else 1)

def serre(p, a, scale, weight):
    """q*d/dq - weight*E2/12, retaining a common integer scale."""
    n = len(a)-1
    prod = convolution(a,eisenstein(2,n),n)
    b = [int(24*(j+p))*x - int(2*weight)*prod[j] for j,x in enumerate(a)]
    return b,24*scale

def monomials(w):
    """M_w in a triangular E4^a E6^b Delta^c basis."""
    b = (w//2)%2
    for c in range((w-6*b)//12+1):
        yield ((w-6*b-12*c)//4,b,c)

def columns(r):
    weight = F(eta_den(r)-3,2) - theta_weight(r)
    assert weight.denominator==1
    return [(i,a,b,c) for i in range(r//2+1) for a,b,c in monomials(int(weight)-2*i)]

@cache
def E4_power(a,n):
    if a<2:
        return eisenstein(4,n) if a else [1]+[0]*n
    return convolution(E4_power(a//2,n),E4_power((a+1)//2,n),n)

def modular_basis(r,d,n):
    """Return columns containing coefficients, scale and grade offset.
    The possible extra q term for odd r is left in the basis until solved.
    """
    N = eta_den(r)
    p,th,scale = theta(r,d,n)
    offset = p-F(N,24)-leading(r,d)
    assert offset.denominator==1
    der = 0
    for i,a,b,c in columns(r):
        while der<i:
            th,scale = serre(p,th,scale,theta_weight(r)+2*der)
            der+=1
        v = convolution(th,eta(24*c-N,n),n)
        if a:
            v = convolution(v,E4_power(a,n),n)
        if b:
            v = convolution(v,eisenstein(6,n),n)
        yield (v,scale,int(offset)+c)

def matrix(r):
    """Map coefficients in the modular basis to all negative powers."""
    rows = {}
    for d in range(r//2+1):
        last = ceil(-leading(r,d))-1
        bs = list(modular_basis(r,d,last+2))
        for j in range(min(b[2] for b in bs),last+1):
            rows[d,j] = [F(x[j-lo],den) if j>=lo else F(0) for x,den,lo in bs]
    return rows

def reduce_matrix(rows, size):
    """Exact Gauss-Jordan elimination. Last columns may contain right sides."""
    a = [list(map(F,row)) for row in rows]
    pivots = []
    for col in range(size):
        k = len(pivots)
        index = next((t for t in range(k,len(a)) if a[t][col]), None)
        if index is None:
            continue
        a[k],a[index] = a[index],a[k]
        pivots.append(col)
        fac = a[k][col]
        a[k] = [x/fac for x in a[k]]
        for t,row in enumerate(a):
            if t!=k and (fac:=row[col]):
                a[t] = [x-fac*y for x,y in zip(row,a[k])]
    return a,pivots

def common_scale(v):
    from math import lcm
    s = lcm(*(F(c).denominator for c in v))
    return [int(s*c) for c in v],s

def mock_part(r, n, full, mod):
    """Anomaly solution at ranks 1-3. Strip the same lead as for the full h."""
    out = [[F(0)]*(n+1) for _ in range(r//2+1)]
    if r==1:
        return out
    h1 = full[1,0]
    assert all(x.denominator==1 for x in h1)
    h1 = [int(x) for x in h1]
    if r==2:
        h11 = convolution(h1,h1,n)
        for d in (0,1):
            # H_(1-d): fractional power 3/4 (d=0) or zero (d=1).
            H = [H12(4*j+3*(1-d)) for j in range(n+1)]
            add_scaled(out[d],convolution(H,h11,n), F(2*d-1,12),1-d)
    elif r==3:
        h111 = power(h1,3,n)
        vw = vw9(n)
        for d in (0,1):
            # 2 h1 (G_{2d} h^0_{2,1} - G_{2d-3} h^0_{2,0}).
            # Both products start one grade later than q^leading(3,d).
            for nu in (0,1):
                m,scale = common_scale(mod[2,1-nu])
                g = G24(2*d-3*nu,n)
                v = convolution(h1,convolution(g,m,n),n)
                add_scaled(out[d], v, F(1-2*nu,12*scale),1)
            add_scaled(out[d],convolution(h111,vw[d],n),F(1,81),1-d)
    else:
        raise ValueError('No fixed seeds implemented above r=3')
    return out

def fit(r, seeds, mock):
    """Recover the unique modular part from all polar terms, with no fits
    to positive powers. A pole below the allowed range must cancel."""
    a = matrix(r)
    size = len(columns(r))
    rows = []
    for (d,j),line in a.items():
        target = F(0) if j<0 else seeds[r,d][j]-mock[d][j]
        rows.append(line+[target])
    sol,pivots = reduce_matrix(rows, size)
    if len(pivots)!=size or any(any(row) for row in sol[size:]):
        raise ValueError(f'Polar data at rank {r} do not determine a unique solution')
    return [row[-1] for row in sol[:size]]

def expand_modular(r,d,coefs,n):
    # One extra term suffices for the odd-rank cancellation at j=-1.
    num = [F(0)]*(n+2)
    for c,(v,s,offset) in zip(coefs,modular_basis(r,d,n+1),strict=True):
        assert offset>=-1
        add_scaled(num, v, c/s, offset+1)
    assert num[0]==0
    return num[1:]

def multicover(r,d,j,h1):
    if r==2 and d==1 and j%2==0:
        return h1[j//2]/4
    if r==3 and d==0 and j%3==1:
        return h1[(j-1)//3]/9
    return F(0)

def expand(seeds, grade, max_rank=3):
    """Return the rational and integral indices, the modular parts and fits.
    Entries are keyed by (rank, representative degree). Each starts at grade 0.
    """
    if not 1<=max_rank<=3 or grade<0:
        raise ValueError('Use ranks 1 through 3 and a nonnegative grade')
    n = max(grade,5)
    full,integer,mod,coefs = {},{},{},{}
    for r in range(1,max_rank+1):
        mock = mock_part(r,n,full,mod)
        coefs[r] = fit(r,seeds,mock)
        for d in range(r//2+1):
            assert len(seeds[r,d])==ceil(-leading(r,d))
            mod[r,d] = expand_modular(r,d,coefs[r],n)
            full[r,d] = [x+y for x,y in zip(mod[r,d],mock[d])]
            assert full[r,d][:len(seeds[r,d])]==seeds[r,d]
            integer[r,d] = []
            for j,v in enumerate(full[r,d]):
                c = v - multicover(r,d,j,full[1,0])
                if c.denominator!=1:
                    raise ArithmeticError(f'Failed integrality at ({r},{d},{j})')
                integer[r,d].append(int(c))
    for data in (full,integer,mod):
        for key in data:
            data[key] = data[key][:grade+1]
    return full,integer,mod,coefs

def load_seeds(source):
    out={}
    with open(source,encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            key = (int(row['r']),int(row['d']))
            if key in out or row['X']!='X10' or F(row['q_lead'])!=leading(*key):
                raise ValueError(f'Invalid or repeated sector {key}')
            out[key]=[F(x) for x in json.loads(row['polar_bar_Omega'])]
            if len(out[key])!=ceil(-leading(*key)):
                raise ValueError(f'Incomplete principal part at {key}')
    return out

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--grade', type=int, default=36, help='maximum absolute grade, inclusive')
    p.add_argument('--forms', type=Path, default=Path(__file__).with_suffix('.csv'))
    p.add_argument('--output', type=Path, default=Path('X10_coefficients.csv'))
    p.add_argument('--max-rank', type=int, choices=(1,2,3), default=3)
    args = p.parse_args()
    if args.output.resolve()==args.forms.resolve():
        p.error('Choose a different file for the coefficients.')
    if args.grade<0:
        p.error('The grade must be nonnegative.')
    seeds = load_seeds(args.forms)
    full,integer,_,_ = expand(seeds,args.grade,args.max_rank)
    # The preview is checked after reconstruction. Only polar inputs enter the solve.
    with args.forms.open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            key=(int(row['r']),int(row['d']))
            if key not in full:
                continue
            for label,series in [('bar_Omega',full),('Omega',integer)]:
                v=[F(x) for x in json.loads(row[label+'_j0_to_j16'])]
                if len(v)!=17 or v[:args.grade+1]!=series[key][:17]:
                    raise ValueError(f'The {label} preview is inconsistent at {key}')
    with args.output.open('w',encoding='utf-8',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['X','r','d','mu','conjugate','j','q_power','qhat0','Omega','multicover','bar_Omega'])
        for (r,d),values in full.items():
            for j,v in enumerate(values):
                pwr = leading(r,d)+j
                z = integer[r,d][j]
                w.writerow(['X10',r,d,(-d)%r,d,j,pwr,-pwr,z,v-z,v])
    print(f'Wrote {len(full)*(args.grade+1):,} X10 coefficients through grade {args.grade} to {args.output}')

if __name__=='__main__':
    main()
