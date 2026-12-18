from itertools import permutations
from math import factorial
def count(n):
 arcs=[(i,j) for i in range(n) for j in range(n) if i!=j]
 total=0
 for p in permutations(range(n)):
    left=set(arcs);c=0
    while left:
        a,b=next(iter(left));c+=1
        while (a,b) in left:
            left.remove((a,b));a,b=p[a],p[b]
    total+=1<<c
 assert total%factorial(n)==0
 return total//factorial(n)
for n in range(1,7):print(n,count(n))
