"""Verify the actual constants used in this branch directly from integer data."""
import sys
sys.dont_write_bytecode=True
from fractions import Fraction as F
from math import prod
from pathlib import Path
import hashlib, subprocess
import audit_reflection as A
import audit_rank as R
if not __debug__: raise SystemExit('run without -O')
root=Path(__file__).resolve().parent
half=False
def hashes():
    manifest=root/'SHA256SUMS'
    if manifest.exists():
        lines=manifest.read_text(encoding="utf8").splitlines()
        assert len({s[66:] for s in lines})==len(lines)
        for line in lines:
            h,n=line.split('  ',1)
            assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
        print('SHA OK',len(lines))
hashes()
assert R.a==A.a and R.b==A.b and R.tau==A.tau
if not half:
    R.basics()
    R.geometry(F('.10985'),'good region 14/25')
    R.incidence()
    eta,H=F('.56'),F('.10985')
    assert R.rho==F('.415')
assert 2*sum(F(1,(2*i+1)*3**(2*i+1)) for i in range(12))+F(9,4*25*3**25)<R.log2
assert sum(F('.8607699')**(2*i)/(2*i*(2*i-1)) for i in range(1,24))>R.rho
assert F(16,25)<R.R*F(9,5) and (1+R.R+F(1,5))/25<R.R
assert R.planes[0][2]+R.rho<R.planes[0][0]*F(4,5)
R.transfer()
denoms=[17*d for d in range(1,106) if 105%d==0]+[73,511,23,127,89,341]
assert len(set(denoms))==len(denoms)==14
assert prod(A.primes(42315))==42315
lo,pos=A.reflection_component(42315,False)
for q in denoms:
    assert q%2 and 42315%q and prod(A.primes(q))==q
    value,minimum=A.reflection_component(q,True)
    lo+=value;pos+=minimum
lo+=4*A.tau
A.caps=(F('.279'),F('.0555'),F('.0136'))
mv=A.major()
up=2*sum(A.v)**2+2*mv+2*(1+A.caps[2])*A.tau+F('4.7814')*(1+A.caps[0])*H
up+=(F('.44')*A.b**2+F('.56')*H)*R.log2/eta
assert pos>F('.08756') and lo>F('1.575773079775')
assert up<(F('1.575728115966'))
assert lo-up>(F('.00004496'))
for tag,x in [('min profile',pos),('lower',lo),('vAv cap',mv),('upper',up),('gap',lo-up)]:
    print(tag,'enclosure x1e15',int(x*10**15),int(x*10**15)+1)
print('PASS finite checks only')
hashes()
