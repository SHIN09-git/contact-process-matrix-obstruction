from pathlib import Path
rows = [list(map(int, row.split())) for row in Path("systems.txt").read_text().splitlines()]
assert len(rows) == 4 and all(len(row) == 105 for row in rows)
expected = ['def table : Array (Array (Nat × Nat × Nat)) := #[']
for i,row in enumerate(rows):
    triples = ['('+','.join(map(str,row[j:j+3]))+')' for j in range(0,len(row),3)]
    expected += ['  #['+', '.join(triples)+']'+(',' if i<3 else '')]
expected += [']']
assert '\n'.join(expected) in Path("OrderEleven.lean").read_text()
print("Published triples and Lean table match byte-for-byte")
