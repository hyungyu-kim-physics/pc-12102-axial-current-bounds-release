"""Exact root-count cross-check for the polynomials in pairs.py.
Run from any directory with this file beside pairs.py. This tests the root
isolation step. The CAR construction and Krylov tests remain necessary.
"""
import ast
from math import gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")

tree = ast.parse(Path(__file__).with_name("pairs.py").read_text(encoding="utf-8"))
assignment, = [n for n in tree.body if isinstance(n, ast.Assign)
               and isinstance(n.targets[0], ast.Name) and n.targets[0].id == "data"]
blocks = ast.literal_eval(assignment.value)
assert set(blocks) == {str(i)+str(j) for i in range(7) for j in range(7)}

def primitive(p):
    while p and p[0] == 0:
        p = p[1:]
    if not p:
        return []
    divisor = gcd(*p)
    return [a // divisor for a in p]

def negative_remainder(p, q):
    # Multiply by abs(leading coefficient), preserving Sturm signs.
    while len(p) >= len(q):
        c = p[0] if q[0] > 0 else -p[0]
        p = [abs(q[0])*a for a in p]
        for j, b in enumerate(q):
            p[j] -= c*b
        p = primitive(p)
    return [-a for a in p]

def chain(p):
    seq = [p, primitive([(len(p)-i-1)*a for i,a in enumerate(p[:-1])])]
    while len(seq[-1]) > 1:
        seq.append(negative_remainder(*seq[-2:]))
        assert seq[-1], "non-squarefree polynomial"
    return seq

def variations(seq, num, den):
    signs = []
    for p in seq:
        value = sum(a*num**(len(p)-i-1)*den**i for i,a in enumerate(p))
        if not signs:
            assert value, "root on endpoint"
        if value:
            signs.append(value > 0)
    return sum(a != b for a,b in zip(signs,signs[1:]))

scales = (3, 12, 9, 6)
lower = (1230481778, 1380676411, 1549653249, 2176607376)
def audit(p, i):
    seq = chain(p)
    inf = variations(seq, 1, 0)
    assert variations(seq, -1, 0) - inf == len(p)-1
    left, right = (variations(seq, scales[i]*(lower[i]+k), 10**8) for k in (0,1))
    assert right == inf
    return left - right

for name, polys in blocks.items():
    assert len(polys) == 4
    for i, poly in enumerate(polys):
        assert audit(poly, i) == int(name == '33')
quartic = [1,-380,49152,-2494080,38707200]
assert not negative_remainder(blocks['33'][1], quartic)
assert audit(quartic, 1) == 1
assert 1549653250*10**8 < 71195810*2176607376
print('PASS: 196 squarefree real-rooted polynomials, global upper brackets,')
print('one root per bracket in (3,3) only, quartic factor and ratio.')
