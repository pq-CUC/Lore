"""Rational, outward-rounded H-L1 REP4 dual grid ideal DFR certificate."""
from fractions import Fraction as F
from math import comb, factorial,log2
import numpy as np, itertools,json
def expup(x):
    assert 0<=x<=12
    v=z=F(1)
    for i in range(1,81):
        z=z*x/i;v+=z
    return v+z*x/(81*(1-x/82))
def ceil(x):return -(-x.numerator//x.denominator)
def rootup(x,n,scale=1<<64):
    v=int(float(x)**(1/n)*scale)
    v=max(v,1)
    while v**n*x.denominator<x.numerator*scale**n:v+=max(1,v>>49)
    return F(v,scale)
def C(b,i):return (b**i+b**(-i))/2
# Maclaurin bound after removal of the two double positions.
t=F(3,5)
for b in [t,2*t]:
    lower=sum(b**j/factorial(j) for j in range(15))
    rem=(expup(b)+1/lower)/2-1-b**2/2-b**4/24
    assert b**4/64+rem<=b**4/32
assert F(329,10)+F(512*54,2**30)<33-F(1,1024)
assert (expup(t)+1/(1+t+t*t/2+t**3/6+t**4/24))/2 < F(119,100)
assert comb(100,50)*13>2**100
assert 13**2*F(22,7)*F(119,100)**2 < 200*F(21,10)**2
assert 1-F(22,7)**2/(2*12**2)>F(965,1000)
rej=256*12*F(21,10)*F(512,511)*expup(100*t*t/4*F(512,510)+t*t*2)*expup(10-F(329,10)*F(965,1000)*t+10)/(1+F(20,10000))**10000
# exp(20) >= (1+20/10000)^10000
alpha=F(1,3)
assert rej < 1-alpha
# d>=128 iff each of 128 four-element classes has even weight
p128=F(sum(comb(128,i)*comb(128-i,50-2*i)*6**(50-2*i) for i in range(26)),comb(512,100))
p256=F(comb(256,50),comb(512,100))
pop=comb(512,100)*comb(100,50)*comb(412,2)*2
digits=np.array(list(itertools.product(range(-2,3),repeat=4)))
def transfer(sign,b,u,v,bad):
    # exponent 4/3 in the middle stratum, exponent 1 elsewhere.
    g=[]
    for j in range(9):
        c=C(b,j);a=(1+c*c)/2
        g.append(rootup(a*a+(a-1)**2,3) if bad else rootup(a**4+(a-1)**4,8))
    M=np.zeros((125,125),dtype=np.uint64)
    weights=[g[abs(y)]*[F(1),u,v][abs(z)] for y,z in zip((digits@sign).tolist(),digits[:,-1].tolist())]
    scale=F(2**28,ceil(max(weights)))
    for i,w in enumerate(weights):M[i//5,i%125]=ceil(w*scale)
    for k in range(9):
        assert int(M.max())<=2**28
        M=M@M
        shift=max(0,int(M.max()).bit_length()-28)
        M=(M+np.uint64(2**shift-1))>>np.uint64(shift)
        scale=scale**2/(2**shift)
    val=int(np.trace(M[:,::-1]))/scale/(pop*u**100*v**2)
    if bad:val=rootup(val**6*(2*p128),4)
    else:val=val**2
    return val*C(b,1)**8*((b+2+1/b)/4)**2/b**340*quant(b)
from functools import lru_cache
@lru_cache(None)
def quant(b):
    # A center parity must match input parity plus signed error parity.
    # Include both grids. An error of magnitude j costs b**(-2*j) for the opposite sign.
    U=2**48
    h=[[((2 if (j%2)!=q else 1)*(U+(ceil(U/b**(2*j)) if j else 0))) for j in range(87)] for q in range(2)]
    totals=[]
    for k in range(5):
        v=np.array([1],dtype=object)
        for i in range(4):
            v=np.convolve(v,np.array(h[int(i<k)],dtype=object))[:173]
        totals.append(sum(F(int(w),U**4*257**4)/b**(172-i) for i,w in enumerate(v)))
    ans=max(totals[i]+totals[4-i] for i in range(5))
    print('quant log2',log2(ans),file=__import__('sys').stderr)
    return ans
assert max(sum(min(min((x-a-257*s)%514,(a+257*s-x)%514) for a in [0,171,343]) for s in [0,1]) for x in range(514))==86
total=2*p256
rows=[]
for tail in itertools.product([-1,1],repeat=3):
    sign=[1,*tail]
    lo=transfer(sign,F(1741,1000),F(794,10000),F(443,1000000),False)
    hi=transfer(sign,F(1615,1000),F(748,10000),F(341,1000000),True)
    total+=256*(lo+hi)
    rows.append([sign,log2(lo),log2(hi)])
cert=total/alpha
shuffle=comb(110,9)*F(512,2**32)**9
assert 7*shuffle*2**160 < 1
impl=cert+7*shuffle

print(json.dumps(dict(with_shuffle=log2(impl),reject_upper=float(rej),p128=log2(p128),p256=log2(p256),patterns=rows,ideal=log2(cert),ratio_to_goal=float(cert*2**128)),indent=2))
assert impl*2**130<1
assert 2**939 < 162**128 < 2**940


