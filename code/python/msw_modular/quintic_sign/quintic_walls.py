"""Finite wall filter and index check for the nine disputed quintic coefficients.

Run with Python 3.10 or later without -O. See quintic_walls.md for the argument.
Run in the repository checkout or pass data/X5/modular/support_sign_audit.csv.
Optional second argument is a destination CSV for the complete finite certificate.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import csv
import json
import sys


def T(z):
    return (z*z+5*z)//10


def C(z):
    # arXiv:2301.08066, eq. (A.1), also valid for stable pairs by taking the image of the section.
    return T(z) if z>=5 else (2*z*z+5*z)//15


def sign(z):
    return 1-2*(z%2)


# Initial coefficients of the numerators at -t, shifted by T(d), from
# data/GV&PT/X5/PT_X5.json. Only the displayed orders enter this check.
numerators={
    0:[1],
    1:[0,-2875,0],
    2:[0,0,-609250],
    13:[0,0,15840500,-5335312000,-10480246202250,-2154690436479250],
    14:[0,138000],
    17:[0,0,28025500,-9779374500,-20008544114750,-4311359791565500],
    18:[0],
}


def series():
    # MacMahon(t)^(-200), c_h = -200 sigma_2(h) in its logarithmic derivative.
    mac=[1]
    for n in range(1,6):
        q,rem=divmod(-200*sum(sum(k*k for k in range(1,h+1) if h%k==0)*mac[n-h]
                               for h in range(1,n+1)),n)
        assert rem==0
        mac.append(q)
    out={}
    for d,nums in numerators.items():
        row=nums[:]
        for k in range(1,d+1):
            for _ in range(2):
                for h in range(k,len(row)):
                    row[h]+=row[h-k]
        for h,value in enumerate(row):
            n=h-T(d)
            out['PT',d,n]=sign(n)*value
            out['DT',d,n]=sign(n)*sum(mac[k]*row[h-k] for k in range(h+1))
    return out


def early_zero(d,n):
    # PT and DT vanish for these small-degree, low-characteristic classes.
    if d in (1,2) and n<=0:
        assert -C(d)<=n
        assert all(data[term,d,n]==0 for term in ('PT','DT'))
        return True
    return False


def large(term,a,m):
    if term=='PT' and a==0:
        return int(m==0)
    return data[term,a,m]


def run(path,dest=None):
    manuscript_data=path.resolve().parents[2]
    raw=manuscript_data/'GV&PT/X5/PT_X5.json'
    if not raw.is_file():
        raise FileNotFoundError(raw)
    else:
        pt=json.loads(raw.read_text(encoding='utf-8'))
        assert (pt['chi'],pt['kappa'])==(-200,5)
        for d,coeff in numerators.items():
            assert pt['numerators'][str(d)][:len(coeff)]==coeff
    prim=manuscript_data/'X5/X5.csv'
    if not prim.is_file():
        raise FileNotFoundError(prim)
    else:
        with prim.open(encoding='utf-8-sig',newline='') as fp:
            given={int(z['j']):F(z['bar_Omega']) for z in csv.DictReader(fp)
                   if z['r']=='1' and z['d']=='2'}
        assert given[0]==given[1]==0
    with path.open(encoding='utf-8-sig',newline='') as fp:
        targets=[z for z in csv.DictReader(fp) if int(z['d']) in (13,17) and int(z['loss'])==3]
    assert len(targets)==9
    assert {(int(z['r']),int(z['d'])) for z in targets}==(
        {(r,13) for r in range(6,11)}|{(r,17) for r in range(7,11)})
    detail=[]
    stats=Counter()
    for z in targets:
        r,d,j=map(int,(z['r'],z['d'],z['j']))
        E=F(j)+(F(d*d,10*r)-F(r*d,2))%1
        b=-F(r,2)-F(d,5*r)
        sigma=F(r*r,4)-6*E/(5*r)
        assert E-F(5*r**3+50*r,24)==F(z['q_power'])
        assert sigma>max(F(r*r,16),(b+2)**2,(r-1+b)**2,F(1,4))
        assert (5*b+F(1,2)).denominator!=1
        # Thus at most one residual hyperplane, forbidden by its charge lattice.
        M=(5*r**3+25*r)//6
        value=0
        for A,u,side,small in [(d,-b,'DT','PT'),(5*r-d,r+1+b,'PT','DT')]:
            N=E-F(r*A,2)-F(A*A,10*r)
            assert N.denominator==1
            N=int(N)
            limit=F(5,2)*(u*u-sigma)-A
            for x in range(limit//1+1):
                a=A+x
                s=u*u-F(2*a,5)
                assert s>=sigma
                assert s==(r-u)**2-F(2*x,5)
                assert s>(r-u-1)**2  # small factor reaches its first vertical
                gamma=r*(A+x)+N-M
                straightforward=s>(u-1)**2
                stats['primary channel']+=1
                stats['both verticals' if straightforward else 'second descent']+=1
                upper=C(a) if straightforward else (2*a*u)//3
                for m0 in range(-C(x),N-r*x+upper+1):
                    m=N-r*x-m0
                    key=[r,d,j,side,a,m,x,m0,u,s]
                    stats['Euler pair']+=1
                    if early_zero(x,m0):
                        stats['small factor zero']+=1
                        detail.append(key+['small factor zero'])
                        continue
                    if straightforward:
                        v=large(side,a,m)*large(small,x,m0)*sign(gamma)*gamma
                        stats['large volume']+=1
                        stats['nonzero terms']+=int(v!=0)
                        detail.append(key+['large volume',v])
                        value+=v
                        continue
                    # Li on the target line gives alpha<=u. On the descent to
                    # alpha all lines contain the vertical at |beta|=2.
                    alpha=-F(3*m,2*a)
                    t=alpha*alpha-F(2*a,5)
                    assert s>(u-2)**2
                    assert a>=15 and 1+F(a,10)<alpha<=u
                    assert t>F(1,4) and t>(alpha-2)**2 and 9*t>alpha**2
                    stats['secondary factor']+=1
                    stats['secondary '+side]+=1
                    lo=F(a)+F(5,2)-5*u
                    hi=F(a)+F(5,2)-5*alpha
                    assert lo.denominator!=1
                    survivors=0
                    for k in range(max(0,lo//1+1),hi//1+1):
                        assert 0<=k<a
                        stats['secondary degree']+=1
                        for ell in range(-C(k),m+k+T(a-k)+1):
                            grade=m-ell+k+T(a-k)
                            stats['secondary Euler pair']+=1
                            survivors+=1
                            if early_zero(k,ell):
                                reason='rank one zero'
                            else:
                                assert (a-k)%5 in (2,3) and grade in (0,1)
                                reason='primitive zero'
                            stats[reason]+=1
                            detail.append(key+[reason,0,alpha,k,ell,grade])
                    if not survivors:
                        stats['no secondary Euler pair']+=1
                        detail.append(key+['no secondary Euler pair',0,alpha])
        assert value==int(z['fibre_Omega'])
        assert value-int(z['stored_Omega'])==int(z['difference'])!=0
        print(f'r={r} d={d} j={j}   {value}   change {z["difference"]}')
    print(dict(stats))
    if dest:
        with Path(dest).open('w',encoding="utf-8",newline='') as fp:
            wr=csv.writer(fp,lineterminator='\n')
            wr.writerow(['r','d','j','large_side','a','m','x','m0','u','s','result',
                         'contribution','alpha','k','ell','primitive_grade'])
            for row in detail:
                wr.writerow(row+['']*(16-len(row)))
    assert stats['primary channel']==94 and stats['Euler pair']==197
    assert stats['secondary factor']==118 and stats['no secondary Euler pair']==113
    assert stats['rank one zero']==7 and stats['primitive zero']==3
    assert stats['nonzero terms']==10
    assert all(q[3]=='DT' for q in detail if q[10]=='large volume' and q[11]!=0)
    if dest is None:
        with Path(__file__).with_suffix('.csv').open(encoding='utf8',newline='') as f:
            saved=list(csv.reader(f))[1:]
        assert [[str(i) for i in row]+['']*(16-len(row)) for row in detail]==saved
    print("PASS  All nine wall sums agree with the fibre column.")
    return stats


data=series()
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    default=Path(__file__).resolve().parents[4]/'data/X5/modular/support_sign_audit.csv'
    run(Path(sys.argv[1]) if len(sys.argv)>1 else default,sys.argv[2] if len(sys.argv)>2 else None)
