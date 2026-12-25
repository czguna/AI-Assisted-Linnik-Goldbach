"""Fresh rational audit of geometry, entropy, denominator counts. Python 3.10+."""
from fractions import Fraction as F
from math import gcd,lcm,isqrt,factorial
if not __debug__: raise SystemExit("assertions required")
a,b,tau=F(581,2000),F(9,100),F(1,250)
eta=F(14,25)
R=F(86077,100000)**2/2
rho=F(415,1000)
slopes=[(1039,34,84118),(1031,136,83708),(1143,564,96146),(1650,8297,415093),
        (0,7840,368140),(-492,7504,348989),(-932,7079,327957),(-2328,5137,250072)]
planes=[(F(s,1000),F(t,1000),F(10*c-435954,10**6)) for s,t,c in slopes]
log2=F(693147181,10**9)
def basics():
    assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(12))+F(9,4*25*3**25)<log2
    assert sum(F('.8607699')**(2*i)/(2*i*(2*i-1)) for i in range(1,24))>rho
    assert all((abs(s)+t)/5<c+rho for s,t,c in planes)
    assert planes[0][2]+rho<planes[0][0]*F(4,5)
    assert F(16,25)<R*F(9,5) and (1+R+F(1,5))/25<R
    assert rho*eta>F('.335')*log2
    j,v,w,u=map(F,('.156','.158','.227','.226'))
    assert 1-j/eta<F('.725') and j/eta*F('.02')<F('.01')
    assert j*F('.01')**2>4*log2*F('.000005')
    assert j<v<u<w and j+w<eta+v and 2*w<eta
    assert 1+v+w-eta==F('.825')<F('.828')
    assert 2-F('2.41')*F('.828')==F('.00452')
    assert (eta-w,eta+v-w,1-eta+w)==tuple(map(F,('.333','.491','.667')))
    assert 2*(w-eta)==F('-.666') and v+w-eta==F('-.175')
    y,z,t=map(F,('.075','.167','.225'))
    assert max(2*y-z,t-y-z)==-F('.017')
    assert max(t+2*z-eta,t-u)==-F('.001')
    assert 2*z>F(1,3) and 2*(1-2*z)-F('.335')==F('.997')
    print("exact scale checks passed")
def arctan(n):
    s=sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(24))
    return s,s+F(1,49*n**49)
def transfer():
    # Fixed-point intervals. x is an integer pair enclosing the value times D.
    D=10**19
    def up(x,y):return -((-x)//y)
    def mul(x,y,den=D):
        vals=[xi*yi for xi in x for yi in y]
        return min(vals)//den,up(max(vals),den)
    def add(x,y):return x[0]+y[0],x[1]+y[1]
    def rational(v):return (v*D)//1,up(v.numerator*D,v.denominator)
    l,h=arctan(5); L,H=arctan(239)
    pi=(rational(16*l-4*H)[0],rational(16*h-4*L)[1])
    assert pi[1]*1000<3142*D
    m=16384
    # First quadrant, 0<=x<=2. Taylor through degree 33, derivative <=1.
    assert D*2**34<factorial(34)
    cossin=[]
    for i in range(m//4):
        x=mul(pi,(2*i+1,2*i+1),m)
        tr=(D,D);cs=tr;sn=(0,0)
        for k in range(1,34):
            tr=mul(tr,x,D*k)
            term=tr if k%4<2 else (-tr[1],-tr[0])
            if k%2:sn=add(sn,term)
            else:cs=add(cs,term)
        cossin.append((add(cs,(-1,1)),add(sn,(-1,1))))
    cossin+=[((-y[1],-y[0]),x) for x,y in cossin]
    cossin+=[((-x[1],-x[0]),(-y[1],-y[0])) for x,y in cossin]
    assert len(cossin)==m
    def exp32(x):
        assert max(map(abs,x))<=16*D
        # exp(x/32), Taylor through 20, |remainder|<=2/(2^21 21!)
        assert 2*D<2**21*factorial(21)
        term=total=(D,D)
        for i in range(1,21):
            term=mul(term,x,D*32*i)
            total=add(total,term)
        total=add(total,(-1,1))
        for _ in range(5):total=mul(total,total)
        return total
    for idx,(s,t,c) in enumerate(planes):
        xs,xt=rational(s),rational(t)
        err=rational((abs(s)+t)*F(3142,1000*m))[1]
        weights=[]
        for x,y in cossin:
            top=mul(xs,x)[1]+mul(xt,y)[1]+err
            weights.append(exp32((top,top))[1])
        bot=exp32(rational(c))[0]
        # unnormalised integer diagnostic iteration replaced by fixed positive scaling
        v=[D**2]*m
        for _ in range(100):
            nxt=[weights[i]*v[i]+weights[i+m//2]*v[i+m//2] for i in range(m//2)]
            den=max(nxt)
            v=[s for el in nxt for s in (max(1,D**2*el//den),)*2]
        assert min(v)>0
        gap=min((2*bot*v[i]-weights[i//2]*v[i//2]-weights[i//2+m//2]*v[i//2+m//2])*10**9//(2*bot*v[i]) for i in range(m))
        assert gap>0
        print("direction",idx+1,"min relative gap >= ",gap,"*1e-9")
def cells(test,left,right):
    stack=[(left,right,0)]
    count=0
    while stack:
        x,y,depth=stack.pop()
        if test(x,y):count+=1;continue
        assert depth<26,(x,y)
        mid=(x+y)/2
        stack.extend([(x,mid,depth+1),(mid,y,depth+1)])
    return count
def geometry(cap=F('.1099'),label='new direct T intervals'):
    # Allow a strictly enlarged variance region even before the subsequence limit.
    slack=F(1,10**6); left=-F('.5001')
    assert left**2*(3-2*left)>1+slack
    def sqlo(l,h):return 0 if l<=0<=h else min(l*l,h*h)
    def suffix(l,h):
        U=(1+slack)/(3-2*h)
        if U<sqlo(l,h):return True
        # keep lambda in [.720,.723] for all sufficiently large N
        xlo=min(l*F('.720'),l*F('.723'))-F('.006')
        xhi=max(h*F('.720'),h*F('.723'))+F('.006')
        if xhi>=F('.8'):return False
        # (lambda sqrt(U)+.006)^2 <= lambda^2 U+2 lambda*.006+.006^2 since |v|<=1
        if (1+R-xlo)*(F('.723')**2*U+2*F('.723')*F('.006')+F('.006')**2)>=R:return False
        for s,t,c in planes:
            rhs=c+rho-max(s*xlo,s*xhi)-t*F('.006')
            if rhs<=0 or rhs*rhs<=(F('.723')*t)**2*(U-sqlo(l,h)):return False
        return True
    assert F('.720')<1-F('.156')/eta<F('.723') and F('.28')*F('.02')<F('.006')
    def target(l,h):
        y=min((c+rho-min(s*l,s*h))/t for s,t,c in planes)
        if y<0:return True
        Umin=sqlo(l,h)
        Umax=min(1,R/(1+R-h),max(l*l,h*h)+y*y)
        if Umin>Umax:return True
        # Independent rectangular bound from the squared real and imaginary parts.
        # At fixed x convex in U. At either endpoint interval-majorise each square.
        for U in (Umin,Umax):
            low=2*Umin-U-a*h-b
            high=2*max(l*l,h*h)-U-a*l-b
            upper=max(low**2,high**2)+max((2*l-a)**2,(2*h-a)**2)*(U-Umin)+tau*U*U
            if upper>=cap:return False
        return True
    print('new suffix intervals',cells(suffix,left,F(1)),label,cells(target,left,F('.8')))
def incidence():
    from collections import Counter
    seen=Counter()
    for Q in (2,4,8,16,32,64):
        for q in range(Q,2*Q):
            s=F()
            for qp in range(Q,2*Q):
                d=lcm(q,qp)
                for a0,b0 in [(1,1),(q-1,qp-1),(1,qp-1)]:
                    p=-a0*(d//q); b=b0*(d//qp)
                    assert gcd(p,b,d)==1
                    assert d//gcd(p,d)==q and d//gcd(b,d)==qp
                    seen[(q<d,qp<d)]+=1
                s+=F(qp,d)
            assert s<=F(2*Q,q)*sum(q%h==0 for h in range(1,q+1))
    print("proper reductions (left,right)",seen)
    for l in (1,2,5,11,20):
        # N=2^(1000l), exact floors
        q=2**(110*l)*(2**(50*l)-1)
        qp=2**(110*l+1)*(2**(50*l-1)-1)
        d=lcm(q,qp); Z=2**(334*l); J=2**(560*l-3)
        assert 2**(160*l-1)<=qp<q<2**(160*l)
        assert 2**(209*l)<d<2**(210*l) and q*qp//d==2**(110*l)
        assert gcd(d//q,d//qp,d)==1
        assert 16*Z*d<J
        assert d < 2**(226*l)//100
        # two independent exact lines witnessing the large rank-two cell
        n=q*((Z+q-1)//q); m=qp*((Z+qp-1)//qp)
        assert Z<=n<n+q<2*Z and Z<=m<2*Z
        for x in [n,n+q]:
            assert (x*(d//q)-m*(d//qp))%d==0
    print("Mersenne stress arithmetic passed")
if __name__=="__main__":
    basics()
    geometry()
    incidence()
    transfer()
    print("PASS")
