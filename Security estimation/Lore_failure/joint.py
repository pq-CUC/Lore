"""Integer/rational certificate for the three compact BCH profiles. No floating decisions."""
from fractions import Fraction as F
from math import comb as C, factorial as fac, prod, log2
import json
from functools import lru_cache
def upper(x):
    assert 0<=x<=64
    a=b=F(1)
    for i in range(1,101):
        a*=x/i;b+=a
    return b+a*x/101/(1-x/102)
@lru_cache(None)
def exp(x):
    if x>=0:return upper(F(x))
    a=b=F(1)
    for i in range(1,101):
        a*=-x/i;b+=a
    return 1/b
def ch(x):return (exp(x)+exp(-x))/2
S=1<<96
def up(x):return -(-x.numerator*S//x.denominator)
def cap(x):return F(up(x),S)
def matching(N,a,b,y):
    # all unoriented perfect matchings with fixed vertex labels
    f=[fac(i) for i in range(N+1)]
    def singleton(n):return C(n,n//2)<<(a+b-n)
    def powers(x,k):
        v=[S];z=up(ch(x))
        for _ in range(k):v.append((v[-1]*z+S-1)//S)
        return v
    X,Y,Z=powers(y,a//2),powers(2*y,b),powers(4*y,b//2)
    L=N//2;z=N-a-b
    norm=f[N]//(f[a]*f[b]*f[z])
    num=den=0
    for v in range(b+1):
        for w in range((b-v)//2+1):
            B=b-v-2*w
            pref=Y[v]*Z[w]*singleton(B)
            left=f[L]//(f[v]*f[w]*f[B]*f[L-v-w-B])
            for u in range((a-v)//2+1):
                A=a-v-2*u
                empty=L-u-v-w-A-B
                assert 2*empty+A+B==z and empty>=0
                cnt=left*(f[L-v-w-B]//(f[A]*f[u]*f[empty]))<<(A+B+v)
                den+=cnt
                num+=cnt*pref*singleton(A)*X[u]
    assert den==norm
    return F(num,den*S**3*singleton(a)*singleton(b))
def rank(N,a,b,h):
    pop=[b//2,a//2,N-a-b,a//2,b//2]
    M=2*(64//h)
    poly=[1]
    for _ in range(M):
        padded=[0]*4+poly+[0]*4
        poly=[sum(x*y for x,y in zip(pop,padded[i:i+5])) for i in range(len(poly)+4)]
    assert M*2<257
    mass=F(poly[2*M],N**M)
    pp=F(fac(N),prod(fac(u) for u in pop))*prod(F(u,N)**u for u in pop)
    return 2*C(128,h)*mass**(h*(N//128))/pp
def rejection(n,k,a,b,T,t):
    # uniform direction in 2k real dimensions
    def av(x):
        u=sum((x*x/4)**i/fac(i)**2 for i in range(13))
        tail=ch(x)-sum(x**(2*i)/fac(2*i) for i in range(13))
        return cap(1+(u-1)/k+tail)
    low=sum((t*t*(T-1)**2/4)**i*F(fac(k-1),fac(i)*fac(k+i-1)) for i in range(50))
    return n//2*av(t)**a*av(2*t)**b*F(2**(a+b),C(a,a//2)*C(b,b//2))/low
def show(x):return log2(x.numerator)-log2(x.denominator)
def run(level,n,k,a,b,T,t,act,tau,q,j,theta,D,h,goal):
    N=n*k;x=F(theta,1000)
    assert n%D==0 and D&(D-1)==0 and 2*(h-1)*j<128
    assert ch(2*j*x)<3
    for i in range(1,6):
        assert F(92*4**i+16**i,256*fac(2*i))<=F(3,4)**i/fac(i)
    assert 32<=3*(2*5+1)
    rej=rejection(n,k,a,b,T,F(6 if level==3 else 7,10))
    assert rej<F(1,20)
    p2=2*(N+1)*((1+(1-F(2*a,N))**(n//D))/2)**(D*k)
    pq=rank(N,a,b,h)
    beta=F(3,4)*x*x
    cosets=(1+F(1,7**(n//D)))**(D*k)
    W=matching(N,a,b,beta*j*(j-1))
    J=cap(sum(exp(x*i) for i in range(1-t//2,t//2+1))/t)
    L=cap((7*ch(x)+ch(3*x))/8)*J
    errors=[((257*((q*y+128)//257%q)+q//2)//q-y+128)%257-128 for y in range(257)]
    quant=cap(max(sum(cap(exp(s*x*w)) for w in errors) for s in [1,-1])/257)
    H=(257*t+3)//4
    good=cosets*F(C(act,j),C(tau+1,j))*(2*cap(exp(-x*H))*L*quant)**j*cap(exp(beta*j*(a+4*b)))*W**2
    bits=128*level+32
    R={2:17,3:27,4:35}[level]
    eps=C(a+b+R-1,R)*F(N,2**32)**R
    assert 4*eps*2**bits < 1
    bound=(good+p2+pq)/(1-rej)+4*eps
    out=dict(level=level,j=j,theta=theta,D=D,h=h,reject=float(rej),log2_rank2=show(p2),log2_rank257=show(pq),match=float(W),log2_good=show(good),log2_final=show(bound),certified_bits=goal)
    print(json.dumps(out),flush=True)
    assert bound*2**goal<1
for args in [(2,512,2,176,16,49,2,508,30,2,7,117,32,4,33),
 (3,512,3,338,76,72,4,510,14,2,8,93,64,5,107),
 (4,1024,2,512,4,127,2,1022,57,7,8,91,32,3,37)]:run(*args)



