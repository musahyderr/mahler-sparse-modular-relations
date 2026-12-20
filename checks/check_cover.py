"""Independent Bernstein conversion, repeated subdivision and determinant margins."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, lcm
from importlib.util import spec_from_file_location, module_from_spec
from functools import cache

spec = spec_from_file_location("candidate", Path(__file__).resolve().parents[1]/'verify.py')
v = module_from_spec(spec)
spec.loader.exec_module(v)
m = 40
cf = [comb(m,i) for i in range(m+1)]
A = lcm(*cf)
# Real part of (sqrt(u)+i sqrt(1-u))^(2j), elevated to degree 40.
B = [0]*(m+1)
for j, y in enumerate(v.C):
    for k in range(j+1):
        a = y * comb(2*j,2*k) * (-1)**(j-k)
        for t in range(m-j+1):
            B[t+k] += a * comb(m-j,t) * (A//cf[t+k])
for i,x in enumerate(B):
    assert F(x,A)==sum(F(v.P[k]*comb(i,k),cf[k]) for k in range(i+1))

# Positive log series with geometric tail, longer than candidate.
def logbounds(y):
    assert 1<=y<=2
    z=(y-1)/(y+1)
    t=2*z
    lo=F(0)
    for exp in range(1,24,2):
        lo+=t/exp
        t*=z*z
    return lo, lo+t/(25*(1-z*z))

lo2,hi2=logbounds(F(2))
@cache
def upper(x):
    y=x
    z=0
    while y<1:
        y*=2
        z-=1
    while y>=2:
        y/=2
        z+=1
    hi=logbounds(y)[1]+(hi2 if z>=0 else lo2)*z
    assert hi<=v.logup(x)
    return hi

def midleft(row):
    return [sum(comb(i,k)*row[k] for k in range(i+1)) * 2**(m-i) for i in range(m+1)]

def visit(row,den,l,r,depth):
    x=max(F(1,200),abs(F(81,4)*l-1),abs(F(81,4)*r-1))
    if min(row)>den*upper(x):
        return 1,depth
    assert depth<26
    center=(l+r)/2
    na,da=visit(midleft(row),den*2**m,l,center,depth+1)
    nb,db=visit(midleft(row[::-1])[::-1],den*2**m,center,r,depth+1)
    return na+nb,max(da,db)

print('independent cover, leaves and depth',visit(B,A*10**9,F(0),F(1),0))
upper=cache(v.logup)
print('candidate log cover, leaves and depth',visit(B,A*10**9,F(0),F(1),0))
for dim,V,T,L,H in [(1,10**8,80,40,33),(2,4000000,85,42,34),
                    (3,50000,94,43,33),(4,420,119,49,32)]:
    K=V
    for j in range(1,dim+1):
        K=K*(T+j)//j
    assert 2**(H-1)<=K<2**H
    rate=F(1)
    J=0
    for j in range(L):
        rate*=F(T-j-dim,T-j)
        J+=rate
    R=F(13*K*T,50*10**12)
    slack=(1+R)*J-L*R-F(H,2)-F(1,10**6)
    assert slack>F(39,100)
    print('independent row',dim,K,J,R,slack//F(1,10**6))
