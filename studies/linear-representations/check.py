from point_check import run
from support_max_check import ambient
from basis_check import small
from all_inversion_check import all_ranks


for case in [(2, 2, 2), (2, 3, 2), (3, 2, 2)]:
    run(*case)
    small(*case)
ambient(2, 2, 3)
all_ranks(2, 6, 2)
