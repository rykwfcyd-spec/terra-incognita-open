# Estimates for three regimes

The [lower bound](phase-law.md) combines [a clock signal](phase-signal.md) and [a register](phase-register.md). The [upper bound](optimal-persistence.md) controls starts across exceptional groups. See the [endpoint window](endpoint-window.md), [necessity](general-endpoint.md) and [fixed lower endpoint](fixed-lower-end.md) for the range of retention rates.

For fixed b write L=log H, κ=(1+b)/2, q=2b/(1+b), r=(1+κ)/(2κ), γ=(1−κ)²/(4κ), p=H^(−γ)/√L. For either population limit O, put D=−(1−b)HL/2−log O. The [row upper bound on overlap](cap-limit.md) and [matching construction](cap-achieve.md) give D/(Hp) → C_b, where

    C_b = κ/√(4πκ) ∫₀^∞ [1−q+q(1+t)−(1+t)^q] t^(−1−r) dt.

Integrate twice by parts. The bracket is quadratic at zero and at most linear at infinity, so both endpoint terms vanish for 1<r<2. Its second derivative is q(1−q)(1+t)^(q−2). The integral equals q(1−q) Beta(2−r,r−q)/(r(r−1)). The check also integrates directly in log t.

For b tending to zero and bHp diverging, [the two costs](cap-addition.md) give D=log(HL)/2+(√(2π)/3+o(1))bHp. The [uniform estimate](cap-uniform.md) controls the coefficient.
