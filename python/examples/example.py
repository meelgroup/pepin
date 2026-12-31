from fractions import Fraction
from pypepin import Counter

c = Counter(20, epsilon=0.1, delta=0.05)  # variables 1..20
c.set_weight(1, Fraction(2, 3))           # x1 is true with probability 2/3, the rest 1/2
c.add_cube([1, 2, 3])                     # x1 and x2 and x3
print("after 1 cube: ", float(c.estimate()))  # about 1/6
c.add_cube([1, -5])                       # x1 and not x5
print("after 2 cubes:", float(c.estimate()))  # about 5/12

u = Counter(20, epsilon=0.1, delta=0.05)
u.add_cubes([[1, 2, 3], [1, -5]])
print("solutions:", int(u.count()))       # about 327680
