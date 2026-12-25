"""Rebuild the lower and upper bounds without importing project calculation code."""
from fractions import Fraction as F
from math import gcd,isqrt,prod,lcm
from itertools import combinations, combinations_with_replacement
from collections import Counter
if not __debug__: raise RuntimeError('enable assertions')
a,b,tau=F(581,2000),F(9,100),F(1,250)
v=(-b,-a,F(1))
caps=(F('.278444'),F('.0555'),F('.0136'))
def primes(x):
    p=2
    while p*p<=x:
        if x%p==0:
            yield p
            while x%p==0:x//=p
        p+=1
    if x>1: yield x
def phi(q):return prod(p-1 for p in primes(q)) # squarefree only
def orbit(q):
    xs=[1]
    while 2*xs[-1]%q!=1:xs.append(2*xs[-1]%q)
    return xs
def orbit_partition(q):
    todo=set(range(q))
    while todo:
        j=next(iter(todo)); yield j
        while j in todo:
            todo.remove(j); j=2*j%q
def cyclic_min(A):
    n=len(A)
    assert all(A[(2*i)%n]==x for i,x in enumerate(A))
    # No packed multiplication. The reflection cost is invariant under doubling the target.
    best=min(sum((x+A[(r-i)%n])**2 for i,x in enumerate(A)) for r in orbit_partition(n))
    return best
def reflection_component(q,primitive):
    # Convolve the unit-count vector, or mu(q)*Ramanujan(q,r) for an exact denominator.
    if primitive:
        ps=list(primes(q))
        seed=[prod(1-p if r%p==0 else 1 for p in ps) for r in range(q)]
    else:
        seed=[q*int(gcd(i,q)==1) for i in range(q)]
    orbit_q=orbit(q); period=len(orbit_q)
    denom=2000*phi(q)*period**3
    vec=[0]*q
    for k in range(3):
        nxt=[0]*q
        for d in orbit_q:
            nxt=[x+y for x,y in zip(nxt,seed[-d:]+seed[:-d])]
        seed=nxt
        scale=int(2000*v[k])*period**(2-k)
        vec=[x+scale*y for x,y in zip(vec,seed)]
    assert F(sum(vec),denom)==(0 if primitive else q*(1-a-b))
    return F(cyclic_min(vec),q*denom**2), F(min(vec),denom)
def reflection():
    t,floor=reflection_component(42315,False)
    print('base reflection floor and budget x1e12',int(floor*10**12),int(t*10**12))
    for q in (17,51,85,119,255,357,595,1785,73,511):
        assert 42315%q and prod(primes(q))==q
        u,l=reflection_component(q,True)
        t+=u
        floor+=l
    assert floor>0
    print('combined pointwise lower bound x1e12',int(floor*10**12))
    return t+4*tau
def major():
    # Recover primitive contributions from all frequencies by increasing-modulus subtraction.
    moduli={1}
    for k in range(1,41):
        cur={1}
        for p in primes(2**k-1):cur|={n*p for n in cur}
        moduli|=cur
    assert len(moduli)==660
    unit=(F(1),F(1),F(1),sum(v)**2)
    exact={1:unit}
    total=[F(0)]*4
    for q in sorted(moduli-{1}):
        xs=orbit(q); t=len(xs)
        assert t<=40
        # count unordered multisets and insert multinomial multiplicity
        f=Counter(); diag=[]
        for k in (1,2,3):
            hist=Counter()
            for block in combinations_with_replacement(xs,k):
                n=len(set(block))
                mult=1 if n==1 else (2 if k==2 else (3 if n==2 else 6))
                hist[sum(block)%q]+=mult
            assert sum(hist.values())==t**k
            diag.append(F(q*sum(h*h for h in hist.values()),t**(2*k)))
            c=int(2000*v[k-1])*t**(3-k)
            for r,h in hist.items():f[r]+=c*h
        diag.append(F(q*sum(u*u for u in f.values()),(2000*t**3)**2))
        for d,vals in exact.items():
            if q%d==0:diag=[x-y for x,y in zip(diag,vals)]
        assert min(diag)>=0
        exact[q]=diag
        total=[x+y/phi(q)**2 for x,y in zip(total,diag)]
    print('diagonals and signed finite term x1e12',*(int(u*10**12) for u in total))
    correction=0
    for i in range(3):
        gap=caps[i]-total[i]
        assert gap>0
        up=F(isqrt(int(gap*10**18))+1,10**9)
        assert up**2>=gap
        correction+=abs(v[i])*up
    return total[3]+correction**2
def c0():
    # round blocks of primes upward, every omitted factor is <=1
    arr=bytearray([1])*100001
    for i in range(2,317):
        if arr[i]:
            for j in range(i*i,len(arr),i):arr[j]=0
    upper=F(1)
    for i in range(3,len(arr),500):
        prod0=prod((1-F(1,(k-1)**2) for k in range(i,min(i+500,len(arr))) if arr[k]),start=F(1))
        upper=F(-((-upper*prod0*10**16)//1),10**16)
    assert upper*F('1.93656')<1+caps[0]
    print('C0 R0 upper, rounded up x1e12',-((-upper*F('1.93656')*10**12)//1))
def main():
    c0()
    lower=reflection()
    mv=major()
    assert int(lower*10**12)==1575577626927
    print('lower, vAv upper x1e12',int(lower*10**12),int(mv*10**12))
    for H,P in [(F('.1099'),F(4,9)-F(2,10**7)),(F('.1099'),F('.44')),(F('.10985'),F('.44'))]:
        base=2*sum(v)**2+2*mv+2*tau*(1+caps[2])
        slope=F('4.7814')*(1+caps[0])
        upper=base+H*slope+(P*b*b+(1-P)*H)*F('.693147181')/F('.56')
        gap=lower-upper
        print('H P',H,P,'upper and slack, floored x1e12',int(upper*10**12),(gap*10**12)//1)
        if P>F('.44'):
            assert gap>F('.00041276') and int(upper*10**12)==1575164858574
        elif H==F('.1099'): assert gap<0
        else: assert gap>F('.00019')
    print("PASS")
if __name__=='__main__':main()
