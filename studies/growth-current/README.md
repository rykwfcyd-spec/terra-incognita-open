# Opposite growth modulations measure a stationary current

<!-- summary:start -->
**In short.** Modulate growth at two sites with opposite signs, then reverse the waveform. The cubic response of the total growth rate gives both the direction and size of the stationary current between those sites.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

Animals move between sites, and you can only measure how fast the whole population grows. Is there a steady net flow from one site to another? Raise growth at the first site while lowering it at the second, following the waveform cos θ + sin 2θ, then play the waveform backwards.

The difference between the two growth rates starts at the third power of the modulation strength. Multiply that cubic coefficient by the cube of the frequency. As the frequency grows, the result tends to **three quarters of the net flow** from the first site to the second, with its sign. Without a net flow anywhere the two growth rates agree exactly.

## How it works

The first and second powers cannot tell the two directions apart. At high frequency a change of variables turns the modulation into an average over the waveform, and the average of its cube leaves only the difference between the two directed flows.

## Limits

The signal falls with the cube of the frequency. The result is an exact limit without measurement noise.

## What the script checks

[The script](check.py) computes the growth rate of a four-site example numerically at three frequencies and compares the cubic coefficient with three quarters of the flow.
