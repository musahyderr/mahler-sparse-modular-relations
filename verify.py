"""Paper 2. Exact arithmetic for the partial and nine-term bounds.

Run python3 -B verify.py with Python 3.10 or later. Standard library only.
The input below is the sole numerical certificate. It consists of the
ascending coefficients of the Chebyshev expansion at 2u-1, scaled by 10^9.
No saved search results or precomputed Fourier costs are used.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, prod, isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

C = [6179131626, 10000000000, 5584715711, 3728759358, 1331254187, -633135473, -987585458, -1590899502, -852574847, -655762602, -69021749, 212643533, 233992550, 398998231, 142034499, 242724347, 53430756, 75241242, 17595090, -116125320, -143770981, -371100326, -358916272, -409152971, -192075263, 152968164, 582038803, 1076574611, 1267611040, 1202406161, 557926427, -487348644, -1837883488, -3178026664, -4087562847, -4405993008, -3936519636, -2970115557, -1783674960, -793900048, -220889656]
m = len(C)-1
scale = 10**9
den = scale * 81**m
assert m == 40 and C[-1] < 0

# P = 10^9 Q, in ascending powers. The Chebyshev argument is 2u-1.
cheb = [[1], [-1, 2]]
while len(cheb) <= m:
    a, b = cheb[-2:]
    cheb.append([4*x - 2*y - z for x,y,z in
                 zip([0]+b, b+[0], a+[0,0])])
P = [sum(C[k] * cheb[k][i] for k in range(i, m+1)) for i in range(m+1)]
assert P[-1] < 0

def parts(n, cap, slots):
    """Nonincreasing partitions of n in at most slots parts."""
    if n == 0:
        yield ()
    elif slots and n <= cap*slots:
        for i in range(1, min(n,cap)+1):
            for rest in parts(n-i, i, slots-1):
                yield (i,) + rest

def multiplicity(v):
    return factorial(len(v)) // prod(factorial(c) for c in Counter(v).values())

@lru_cache(None)
def moments(v):
    """Integral coefficients n! (n+2 sum(v))! times the product series."""
    if not v:
        return (1,) + (0,)*m
    b = sum(v)
    rest = moments(v[1:])
    return tuple(sum(comb(n,j)*comb(n+2*b,j+2*v[0])*rest[n-j]
                     for j in range(n+1)) for n in range(m-b+1))

def coefficient(v):
    """Fourier coefficient indexed by |h|, multiplied by den."""
    b = sum(v)
    value = 0
    for n, a in enumerate(moments(v)):
        j = n+b
        q, r = divmod(a*factorial(j)**2, factorial(n)*factorial(n+2*b))
        assert r == 0
        value += q*P[j]*81**(m-j)
    return value

def cut(table, steps):
    """Maximum admissible mass on a coordinate line for a fixed prefix."""
    rows = defaultdict(lambda: [0]*39)
    for w, value in table.items():
        for i, x in enumerate(w):
            assert 0 <= x <= 19
            line = rows[w[:i]+w[i+1:]]
            line[19-x] = line[19+x] = value
    return {v: max(sum(row[j::step]) for step in steps for j in range(step))
            for v, row in rows.items()}

def total(table):
    return sum(multiplicity(w) * 2**sum(i>0 for i in w) * c
               for w,c in table.items())

def envelope(rays, rank):
    projected = defaultdict(int)
    for v, c in rays.items():
        if c <= 0:
            continue
        assert sum(v) <= 38 and max(v) <= 19
        for w in set(combinations(v,rank)):
            if any(w):
                projected[w] = max(projected[w], c)
    return projected

def check(s, rank, margin):
    base = coefficient((0,)*s)
    mass = abs(base)
    rays = defaultdict(int)
    for j in range(1, m//2+1):
        profiles = Counter()
        partitions = list(parts(j, j, s-1))
        for pos in partitions:
            for neg in partitions:
                if len(pos)+len(neg) > s:
                    continue
                zeros = (0,)*(s-len(pos)-len(neg))
                profile = tuple(sorted(pos+neg, reverse=True)) + zeros
                profiles[profile] += multiplicity(pos+tuple(-t for t in neg)+zeros)
        for v, count in profiles.items():
            c = coefficient(v)
            if sum(v) == 40:
                assert c < 0
            mass += count*abs(c)
            g = gcd(*v)
            rays[tuple(i//g for i in v)] += c
    del rays[(1,1)+(0,)*(s-2)]  # two equal exponents would be required

    upper = lambda t: -((-t*10**12)//den)
    cost = total(envelope(rays,rank))
    assert mass < (31 if s<9 else 127)*den
    assert 1000000*(base+cost) < -margin*den
    print('terms rank base projection total mass (ceilings in trillionths)',
          s, rank, upper(base), upper(cost), upper(base+cost), upper(mass))
    if s == 8:
        d4 = envelope(rays,4)
        # Index >2 gives a step >=3 or two steps of size 2.
        c = [total(cut(d4,range(3,40))),total(cut(cut(d4,[2]),[2]))]
        assert 10**6*base < -145237*den
        assert 10**6*max(c) < 131286*den
        print('eight terms, rank four',*(upper(v) for v in c))
    if s != 9:
        return
    assert len(rays)==36553 and 10**6*base < -42374*den
    d4 = envelope(rays,4)
    # Index >6 gives a step >=7, or two steps in [2,6], one >=3,
    # or at least three steps in [2,6].
    small,medium = range(2,7),range(3,7)
    c = [total(cut(d4,range(7,40))),
         total(cut(cut(d4,small),medium)),
         total(cut(cut(d4,medium),small)),
         total(cut(cut(cut(d4,small),small),small))]
    assert 10**6*max(c)<40248*den
    print('nine terms, rank four',*(upper(v) for v in c))
    pair = total(envelope(rays,2))
    radial = [0]*179
    for v,t in rays.items():
        if t<=0:
            continue
        q = sum(i*i for i in v)
        assert 4<=q<=176 and q%2==0
        radial[q]=max(radial[q],t)
    assert radial[176]>0
    for q in range(175,3,-1):
        radial[q]=max(radial[q],radial[q+1])
    rank_costs = {}
    for r, V, scale, b in [(5,50000,224,9),(6,4000000,84,1)]:
        # V^2 <= (scale/b) D_r. The j-th prefix determinant is at least
        # b V^2 / (scale * 176^(r-j)).
        def count(j,q):
            num = q**j*scale*176**(r-j)
            div = b*V*V
            if num<div:
                return 0
            return isqrt(4*9**(j-1)*num//div)
        costs=[pair]+[sum((radial[q]-radial[q+2])*count(j,q)
                          for q in range(4,177,2)) for j in range(3,r+1)]
        rank_costs[r] = tuple(costs)
        print('nine terms, rank', r, 'prefix, layers, total',
              *(upper(t) for t in costs), upper(sum(costs)))
        assert sum(costs)*10**6 < (37258 if r==5 else 25475)*den


def log_interval(y):
    z=(y-1)/(y+1)
    assert 0<=z<=F(1,3)
    a=sum(2*z**i/i for i in range(1,14,2))
    return a,a+2*z**15/(15*(1-z*z))

log2lo,log2hi=log_interval(F(2))
assert F(693147,10**6)<log2lo<log2hi<F(693148,10**6)

def logup(x):
    k=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/F(2)**k
    if y<1:
        k-=1
        y*=2
    assert 1<=y<2
    return k*(F(693148,10**6) if k>=0 else F(693147,10**6))+log_interval(y)[1]

def cover(a,D,i,n):
    # a/D are the Bernstein coefficients on [i/n,(i+1)/n].
    t=max(F(1,200),1-F(81*i,4*n),F(81*(i+1),4*n)-1)
    if min(a)>D*logup(t):
        return 1
    assert n<2**26
    left,right=[],[]
    for j in range(m,-1,-1):
        left.append(a[0]<<j)
        right.append(a[-1]<<j)
        a=[x+y for x,y in zip(a,a[1:])]
    return cover(left,D<<m,2*i,2*n)+cover(right[::-1],D<<m,2*i+1,2*n)

def constants():
    # 2 < e < 3, log(10)<2.4. Voutier and small heights.
    assert sum(F(12,5)**k/factorial(k) for k in range(10))>10
    assert 2+8*F(12,5)<22
    assert F(2,22**3)>F(1,80000)
    assert (8*F(12,5)+F(1,2))*22**3<10**8-1
    assert 2+30*F(12,5)==74
    assert F(2,74**3)>F(1,10**12)
    assert (30*F(12,5)+F(1,2))*74**3*10**18<10**30-1
    assert F(348,100)<4*F(98,100)**2 and F(3,4)<F(98,100)**2
    assert F(3,4)+F(1,8)+F(1,3200)+F(1,400)<1
    # Direct full-rank comparison at T=210.
    B = comb(218,8)
    assert 25*2**420 > 26*B**9 and 1024*B**2 > 18*26
    # Zero exclusion, odd-prime lift and binary transfer.
    x=F(1,10**12)
    phase=F(9,10**6)
    assert phase>80*x and (phase-80*x)**2>F(161,2)*x
    assert F(1,73)>phase+4*x
    assert F(81,4)*phase+2*F(11,10)*2026*x<F(1,20)
    assert logup(F(3,2))<F(41,100) and logup(F(2))<F(7,10)
    assert 8102*x+127*phase<F(12,10000)
    # Normalized projected volumes and Frobenius estimate.
    assert 176**7 < (10**8)**2 and 19**6 < 10**8 and 19**5 < 4000000
    assert comb(8,4)*6==420 and comb(7,3)*2<=50000
    assert comb(8,3)*F(4,9)==F(224,9)
    W=sum(F(1,2**i) for i in range(10))
    assert W==F(1023,512)
    assert F(512,10**30)<=F(1,10**26)
    assert 2*119/W<120
    assert (120+F(1,10**18))/(1-F(1,10**26))<120+F(1,10**9)
    assert 2*119*10*F(1,10**6)/W<F(12,10000)
    assert 2*119*10*x/W<F(1,10**8)
    error=F(12,10000)
    assert 120+F(1,10**9)<11**2
    assert 120+F(1,10**9)+22*error+error**2 < (120+F(4,100))*(1-F(1,10**8))**2
    assert (1+F(4,80)**2)/(2*W)+F(4,100*80)<F(26,100)
    assert 1024*119*x<F(1,10**6)
    for dim,V,T,L,H2 in [(1,10**8,80,40,33),(2,4000000,85,42,34),
                         (3,50000,94,43,33),(4,420,119,49,32)]:
        K=V*comb(T+dim,dim)
        assert K<2**H2 and T-L>=dim
        J=F(comb(T,dim+1)-comb(T-L,dim+1), comb(T,dim))
        R=F(26,100)*K*T*x
        slack=J-(L-J)*R-F(H2,2)-F(1,10**6)
        print('dimension Kmax Jmin Rmax slack (floor in millionths)',
              dim,K,J,R,slack*10**6//1)
        assert slack>F(39,100)

def analytic_nine():
    # Optional nine-term proof independent of the Fourier computation.
    T,L=236,84
    W=F(1023,512)
    K=comb(244,8)
    x=F(1,10**18)
    J=sum(F(comb(T-j+8,8),K) for j in range(1,L+1))
    assert K<2**48 and J==F(comb(244,9)-comb(160,9),K)>F(2567,100)
    assert F(T,T+8)>=1-F(8,T) and 2*T/W<237
    assert (237+F(1,10**18))/(1-F(1,10**26)) < 237+F(1,10**9)
    assert 20*T*x/W<F(1,10**8)
    e=F(3,10**6)
    assert 20*T*F(1,10**9)/W < e and 237+F(1,10**9)<16**2
    assert 237+F(1,10**9)+32*e+e**2 < (237+F(4,100))*(1-F(1,10**8))**2
    assert F(4,100*T)+(1+F(8,T)**2)/(2*W) < F(26,100)
    assert F(26,100)*K*T*x < F(18,1000)
    assert F(2567,100)-(84-F(2567,100))*F(18,1000)>F(2462,100)
    assert 1024*T*x<F(1,10**6)

if __name__=='__main__':
    analytic_nine()
    constants()
    bern=[sum(comb(j,k)*P[k]*(factorial(m)//comb(m,k)) for k in range(j+1))
          for j in range(m+1)]
    leaves=cover(bern,scale*factorial(m),0,1)
    print('Bernstein leaves',leaves,flush=True)
    assert leaves==1987
    for row in [(2,0,862000),(3,1,568000),(4,2,190000),(5,2,225000),
                (6,2,285000),(7,3,53000),(8,3,71000),(9,3,4977)]:
        check(*row)
    print('PASS | Paper 2 finite inequalities')
