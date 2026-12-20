"""Independent coefficient and aggregation audit. No writes to the verifier."""
from collections import Counter, defaultdict
from pathlib import Path
from itertools import combinations_with_replacement, permutations, combinations
from math import comb, factorial, gcd, prod, isqrt
from fractions import Fraction
from functools import cache
from importlib.util import spec_from_file_location, module_from_spec
import sys

spec = spec_from_file_location("candidate", Path(__file__).resolve().parents[1]/'verify.py')
v = module_from_spec(spec)
spec.loader.exec_module(v)
den = 10**9 * 81**40
assert v.den == den and len(v.C) == 41
# T_j(2u-1)=Re[(sqrt(u)+i sqrt(1-u))^(2j)].
P = [0]*41
for j, y in enumerate(v.C):
    for r in range(j+1):
        a = y * comb(2*j, 2*r) * (-1)**(j-r)
        for i in range(j-r+1):
            P[r+i] += a * comb(j-r, i) * (-1)**i
assert P == v.P

def absolute_partitions(n, slots, floor=1):
    if not n:
        yield (0,)*slots
    elif slots:
        for smallest in range(floor, min(20,n)+1):
            for tail in absolute_partitions(n-smallest,slots-1,smallest):
                yield (smallest,)+tail

def sign_count(w):
    # Evaluate [x^(sum(w)/2)] prod_{positive k in w}(1+x^k).
    z = [1]+[0]*(sum(w)//2)
    for b in w:
        if b:
            for j in range(len(z)-1,b-1,-1):
                z[j] += z[j-b]
    return z[-1]

def placements(w):
    n = len(w)
    a = 1
    for k in Counter(w).values():
        a *= comb(n,k)
        n -= k
    return a

@cache
def series(k,r):
    den0 = factorial(r)*factorial(r+2*k)
    return den0, [den0//(factorial(l)*factorial(l+2*k)) for l in range(r+1)]

def coefficient(w):
    # Direct convolution using one common denominator per label.
    b = sum(w)
    r = 40-b
    a = [1]+[0]*r
    den0 = 1
    for k in w:
        dk,f = series(k,r)
        den0 *= dk
        a = [sum(x*y for x,y in zip(a,f[j::-1])) for j in range(r+1)]
    num = sum(factorial(j)**2*x*P[j]*81**(40-j) for j,x in enumerate(a,b))
    q,rem = divmod(num,den0)
    assert not rem
    return q

def group(s):
    base = coefficient((0,)*s)
    mass = abs(base)
    grouped = defaultdict(int)
    tally = 0
    for degree in range(2,41,2):
        subtotal = 0
        for u in absolute_partitions(degree,s):
            cnt = sign_count(u)
            if not cnt:
                continue
            w = tuple(sorted(u,reverse=True))
            c = coefficient(w)
            assert c == v.coefficient(w)
            g = gcd(*w)
            grouped[tuple(i//g for i in w)] += c
            subtotal += cnt * placements(w)
            mass += cnt * placements(w) * abs(c)
            tally += 1
        # Ehrhart shell count for the balanced lattice via disjoint supports.
        h = degree//2
        assert subtotal == sum(comb(s,i)*comb(s-i,j)*comb(h-1,i-1)*comb(h-1,j-1)
                               for i in range(1,s) for j in range(1,s-i+1))
    del grouped[(1,1)+(0,)*(s-2)]
    return tally, base, mass, dict(grouped)

def envelope(rays, k):
    out = {}
    for w,c in rays.items():
        if c <= 0:
            continue
        # Delete coordinates to leave k labels.
        for deleted in combinations(range(len(w)),len(w)-k):
            q = tuple(t for i,t in enumerate(w) if i not in deleted)
            if sum(q):
                out[q] = max(out.get(q,0), c)
    return out

def total(table):
    return sum(len(set(permutations(w))) * 2**(len(w)-w.count(0)) * c for w,c in table.items())

def drop(table, steps):
    out = {}
    k = len(next(iter(table)))
    for prefix in combinations_with_replacement(range(19,-1,-1),k-1):
        residual = {x:table.get(tuple(sorted(prefix+(abs(x),),reverse=True)),0) for x in range(-19,20)}
        best = 0
        for step in steps:
            sums = [0]*step
            for x,charge in residual.items():
                sums[x%step]+=charge
            best=max(best,max(sums))
        if best:
            out[prefix]=best
    assert out == v.cut(table,steps)
    return out

def observe(frame,event,arg):
    if event=='return' and frame.f_code == v.check.__code__:
        for name in ("base","mass","rays","cost"):
            assert frame.f_locals[name]==expected[name],name
        if "c" in expected:
            assert frame.f_locals["c"]==expected["c"]
        if "rank_costs" in expected:
            assert frame.f_locals["rank_costs"]==expected["rank_costs"]
        observed.append(frame.f_locals["s"])

def layers(grouped,r,V,a,b):
    D = Fraction(V*V*b,a)
    result = [total(envelope(grouped,2))]
    positive = [(sum(t*t for t in w), c) for w,c in grouped.items() if c>0]
    assert min(q for q,c in positive)==4 and max(q for q,c in positive)==176
    for j in range(3,r+1):
        h = D / 176**(r-j)
        count0 = 0
        amount = 0
        for q in range(4,177,2):
            ratio = q**j / h
            if ratio < 1:
                continue
            p = ratio * (2 * 3**(j-1))**2
            # Independent multiplicative check on the exact square root.
            n = isqrt(p.numerator//p.denominator)
            assert n*n<=p<(n+1)**2
            price = max(c for norm,c in positive if norm>=q)
            amount += (n-count0)*price
            count0 = n
        result.append(amount)
    return result

def upper(x):
    return (x*10**12+den-1)//den

for s,k,margin in [(2,0,862000),(3,1,568000),(4,2,190000),(5,2,225000),
                   (6,2,285000),(7,3,53000),(8,3,71000),(9,3,4977)]:
    n,base,mass,grouped=group(s)
    table=envelope(grouped,k)
    amount=total(table)
    print('independent',s,'profiles',n,'retained classes',len(grouped),'projection classes',len(table),flush=True)
    expected={'base':base,'mass':mass,'rays':grouped,'cost':amount}
    if s==8:
        h=envelope(grouped,4)
        expected['c']=[total(drop(h,range(3,40))),total(drop(drop(h,[2]),[2]))]
    if s==9:
        h=envelope(grouped,4)
        l=range(2,7)
        m=range(3,7)
        expected['rank_costs']={}
        cost4=[total(drop(h,range(7,40))),total(drop(drop(h,l),m)),
               total(drop(drop(h,m),l)),total(drop(drop(drop(h,l),l),l))]
        expected['c']=cost4
        print('independent rank 4',list(map(upper,cost4)))
        for r,V,a,b in [(5,50000,224,9),(6,4000000,84,1)]:
            costr=layers(grouped,r,V,a,b)
            expected["rank_costs"][r]=tuple(costr)
            print('independent rank',r,list(map(upper,costr)),upper(sum(costr)))
    observed=[]
    sys.setprofile(observe)
    try:
        v.check(s,k,margin)
    finally:
        sys.setprofile(None)
    assert observed==[s]
print("All exact cross-checks passed.")
