from itertools import combinations
from collections import defaultdict

def norm(A):
    return tuple(sorted(x-min(A) for x in A)) if A else ()
def shifts(A,v): return tuple(x+v for x in A)
def jump(A,rates):
    w=defaultdict(int)
    for x in A:
        w[tuple(y for y in A if y!=x)]+=1
        for d,a in rates.items():
            if x+d not in A:
                w[tuple(sorted((*A,x+d)))]+=a
    return w
def shapes(D):
    return [(0,*B) for k in range(D+1) for B in combinations(range(1,D+1),k)]
tests=0
for D in range(1,6):
    S=shapes(D)
    for rates in ({+1:2,-1:1},{+2:5},{+3:1,-2:3,-1:1}):
        inw={A:defaultdict(int) for A in S}
        fwd={B:defaultdict(int) for B in S}
        for B in S:
            for A,w in jump(B,rates).items():
                if norm(A) in S:
                    fwd[B][norm(A)]+=w
            for shift in range(-D-4,D+5):
                for A,w in jump(shifts(B,shift), rates).items():
                    if A in S: inw[A][B]+=w
        for A in S:
            for B in S:
                assert inw[A][B]==fwd[B][A]
                tests+=1
print("Exact finite-shape transpose checks:",tests)
