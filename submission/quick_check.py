"""Offline arithmetic audit. Python standard library only. No spectral assumptions are tested here."""
from fractions import Fraction as F
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# mu=(40+8 sqrt(10))/3. Check 21 < mu < 22 by squaring positive sides.
assert 23**2 < 64*10 < 26**2
# Deficit in units of delta=mu-20, for q above 1/16.
cut = F(1,16)
pair = cut / 2
assert pair == F(1,32) and 4*pair == F(1,8)
# Below the cut, loss is at least mu/4, greater than delta/32.
assert F(1,4)**2 == cut and F(21,4) > 2*pair
assert pair/3 == F(1,96)
print("Appendix A: pair loss >= delta/32, global relative loss >= delta/(96 mu)")

for L in range(1,65):
    # Sum G via interval lengths. Separately count ordered off-diagonal pairs.
    total = sum((L+1-j)*j*j for j in range(1,L+1))
    trace = sum((L+1-j)*j for j in range(1,L+1))
    off = 2*sum(z*(L+1-w) for w in range(1,L+1) for z in range(1,w))
    assert off + trace == total
    assert total == (L+1)*comb(L+2,3)//2 and 2*total == (L+1)*trace
    assert F(off,total)==F(L-1,L+1)
    if L >= 2:
        assert (pair*off/total >= F(1,96)) and ((pair*off/total == F(1,96)) == (L==2))
    for f in (1,2,3,8):
        s=f*(L+1)
        d=F(trace*f,total*f*f)
        assert 14*d+6*(1-d)==6+F(16,s)
        assert 6+18*d==6+F(36,s)
        if L*f>1:
            # Both endpoints of b/r in [0,3] in the line-singlet inequality.
            assert min(4+4*d/3,8-32*d/3)>=F(8,9)
        if L==4 and f==1:
            assert 22*d < 6+8*d
print("L=1..64, nf=1,2,3,8: Green weights, interval coefficients and singlet comparisons PASS")
