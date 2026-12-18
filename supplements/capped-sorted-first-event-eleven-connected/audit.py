from fractions import Fraction
from math import comb
from pathlib import Path

six=[tuple(map(int,l.split())) for l in Path('six.txt').read_text().splitlines()]
header, *rows=Path('seven.txt').read_text().splitlines()
seven=[tuple(map(int,l.split())) for l in rows]
assert header == '11-edge 7-core masks 5670'
assert [a[0] for a in six]==[a[0] for a in seven]==[0,1,2,3]
assert all(six[1][i]+six[2][i]==six[0][i]+six[3][i] for i in range(1,17))
before,after=(seven[1][1]+seven[2][1],seven[1][2]+seven[2][2]),(seven[0][1]+seven[3][1],seven[0][2]+seven[3][2])
assert before == (36117360,92781026) and after == (36117360,92781012)
print('equal individual core sums through ten and on support <=6 through eleven')
print('seven-core aggregate',before[0],after[0],'triangle-weighted',before[1],after[1])
print('T^11 sigma^3 tau^8 relative-difference coefficient',Fraction(2**11*14,comb(122,7)*comb(7,3)))
