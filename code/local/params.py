"""Print the six anchor intervals and the integer terms of both metrics."""
import metric
with open("r2_anchor.txt",encoding="ascii") as f:
    assert next(f).strip()=="anchor -9 20"
    for i in range(6):
        tag,lower,upper=next(f).split()
        assert tag=="bbox"
        print(lower,upper)
print(*metric.center)
for mat in (metric.Mplus,metric.Mminus,metric.Eplus,metric.Eminus):
    assert list(zip(*mat))==list(map(tuple,mat))
    for row in mat:
        print(*row)
