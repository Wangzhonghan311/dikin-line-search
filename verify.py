"""Deterministic exact checks for the Dikin line search bound. No floating-point comparisons."""
from fractions import Fraction as F
from math import comb

def check(b, why):
    if not b: raise ValueError(why)

def ev(p,x):
    r=0
    for a in reversed(p): r=r*x+a
    return r

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b): c[i+j]+=u*v
    return c

N=[4,0,-9]
J=mul([1,1,-3],[4,1,-12])
P=[0]*(len(N)+len(J)-2)
for i,a in enumerate(N):
    for j,b in enumerate(J):
        if i!=j: P[i+j-1]+=(i-j)*a*b
check(P==[-20,112,135,-576,-135,648], 'derivative numerator')
def transform(p):
    n=len(p)-1
    return [sum(p[i]*3**(n-i)*comb(n-i,k-i) for i in range(k+1)) for k in range(n+1)]
T=transform(P)
check(T==[-4860,-15228,-8667,11583,12150,2916], 'transformed derivative')
print('P and transformed P, ascending powers',P,T)
a,b=F(1,6),F(1,5)
check(ev(P,a)==F(-13,48) and ev(P,b)==F(9948,3125),'isolating interval signs')
check(3*b*b+b+F(1,3)<F(3,4) and -2+3*b+9*b*b<0 and 1-3*b>0,'PD, endpoints, affine')
for _ in range(208):
    mid=(a+b)/2
    if ev(P,mid)<0: a=mid
    else: b=mid
check(ev(P,a)<0<ev(P,b),'bisection')
def rounded_bounds(x,y,n=45):
    scale=10**n
    lo=(x*scale).__floor__()
    hi=(y*scale).__ceil__()
    check(lo<hi and hi-lo<=2, 'insufficient precision')
    return f'({lo//scale}.{lo%scale:0{n}}, {hi//scale}.{hi%scale:0{n}})'
# Componentwise interval bounds, including negative coefficients.
jl=4+5*a-23*b**2-15*b**3+36*a**4
ju=4+5*b-23*a**2-15*a**3+36*b**4
check(0<jl<ju,'denominator')
lo=ev(N,b)/(3*ju)
hi=ev(N,a)/(3*jl)
check(F('0.3009968178436610516633542088')<lo<hi<F('0.3009968178436610516633542089'),'quality bracket')
v=lambda t: 2*t/(1-3*t*t)
print('tau in',rounded_bounds(a,b))
print('v in',rounded_bounds(v(a),v(b)))
print('alpha in',rounded_bounds(lo,hi))
print('alpha - 3/10 in',rounded_bounds(lo-F(3,10),hi-F(3,10)))
# Use coordinates (x,sqrt(3)y); all scalar evaluations are rational here.
# Exact audit of a valid one-parameter family, including two sides of the optimum.
def instance(t,wrong_sign=False,wrong_z=False,wrong_side=False):
    h=3*t/2
    k=(1+h)*(1 if wrong_sign else -1)
    A=v(t)/2
    z=A/(1+A)+(F(1,100) if wrong_z else 0)
    def norm2(x,y): return x*x+3*y*y
    def slack(x,y):
        d=h*x+k*y
        return 1-d-F(3,4)*norm2(x,y)+d*d,1+d
    def q(x,y):return z*(x-1)**2-z-norm2(x,y)
    check(h*h+k*k/3<F(3,4),'positive definiteness')
    check(slack(1,1)==(0,0),'two active constraints at global minimum')
    check(q(1,1)==-4-z and min(slack(1,0))>=0 and q(1,0)==-1-z, 'two minima')
    check(min(slack(-A,0))>0 and q(-A,0)==z*z/(1-z), 'maximum')
    # Determine the line polynomial by evaluation at 0,+1,-1.
    r0=slack(0,0)[0]
    rp=slack(1,0)[0]
    rm=slack(-1,0)[0]
    c1=(rp-rm)/2
    c2=(rp+rm)/2-r0
    check(c2<0 and min(rp,rm)>=0 and slack(-2,0)[0]<0 and slack(-2,0)[1]>0, 'segment endpoints')
    prod=-r0/c2
    diff=c1/c2*(-1 if wrong_side else 1)
    check(diff==2*A and 3*prod**2==4*(prod+diff**2), 'active endpoint direction and product')
    # Modulo x^2+diff*x-prod=0, the endpoint value is constant.
    check(-(z-1)*diff-2*z==0,'line tie')
    out=(z-1)*prod
    quality=(q(-A,0)-out)/(q(-A,0)-q(1,1))
    check(quality==ev(N,t)/(3*ev(J,t)),'actual output ratio')
    return quality
for t in [F(1,6),a,(a+b)/2,b,F(1,5)]:
    ans=instance(t)
    check(ans>F(3,10) and ans<F(1,3),'quality sanity')
print('five rational instances verified, using both endpoint values modulo the line polynomial')
for fault in ('wrong_sign','wrong_z','wrong_side'):
    try: instance(F(1,6),**{fault:True})
    except ValueError as ex: print('rejected',fault,':',ex)
    else: raise RuntimeError('undetected mutation: '+fault)
# The quotient on the positive side need not increase on a relaxed interval.
def side(u,A):return (u+A)**2/((1+A)*(4+A))
check(side(2,F(1,10))<side(2,F(0)), 'countercheck against naive quotient monotonicity')
print('PASS (bounded checks only, not a formal verification of the proof)')
