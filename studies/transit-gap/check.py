from fractions import Fraction as F

# In hundredths, every endpoint is integral. Count phase cells exactly.
def probability(period, center):
    return F(sum(sum(not (center-3 <= t < center+3)
                     for t in range(phase,200,period)) >= 3
                 for phase in range(period)), period)

for period,center,low,high in [(60,70,F(9,10),1),(80,60,F(17,40),F(1,2))]:
    values = [probability(period,c) for c in range(3,198)]
    assert min(values)==probability(period,100)==low
    assert max(values)==probability(period,center)==high
    print(period,low,high)
