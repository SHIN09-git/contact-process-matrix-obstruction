from itertools import combinations
from pathlib import Path
for line in Path('systems.txt').read_text().splitlines():
    q=list(map(int,line.split()))
    assert len(q)==105
    B=[tuple(q[i:i+3]) for i in range(0,len(q),3)]
    assert len(set(B))==35 and all(tuple(sorted(set(b)))==b for b in B)
    E=[p for b in B for p in combinations(b,2)]
    assert len(E)==105 and set(E)==set(combinations(range(1,16),2))
    D=[set(b) for b in B]
    A=[{j for j,b in enumerate(D) if i!=j and a&b} for i,a in enumerate(D)]
    assert all(len(a)==18 for a in A)
    assert all(len(a&b)==9 for a,b in combinations(A,2))
print('four frozen Steiner systems and strongly regular parameter sets verified')
