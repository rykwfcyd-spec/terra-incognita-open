from fractions import Fraction as F
edge_mass = F(99,100)*F(30,55)+F(1,100)*F(10,25)
score = 2*edge_mass-1
assert score == F(88,1000)
print("Five-cycle score", float(score), "TV lower bound", float(score/2))
