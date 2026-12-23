# Refuted: the sign of the frequency response decides the reversal

**日本語要約**：「窓の形を周波数で見れば、逆転が消える境目を予測できる」という案です。境目は34のはずでしたが、実際は23と24の間でした。予測は外れました。

The [window-memory study](../window-memory/) shows a longer memory beating a shorter one through a wave with two cycles per period. A flat window turns this wave upside down, because its frequency response is negative there. A triangular window does not, and the effect disappears.

**Prediction, written before the run.** Interpolate with trapezoids whose sloping edge has width b. For windows 111 and 41 the response is negative for b ≤ 34, so the orbit should survive until then.

**Result.** Exact orbits exist up to b = 23. None of the tested form exists for any b from 24 to 40, although the response is still negative (−0.10).

A negative response is not enough. The simple rule treats the wave as a sine; the actual moves form a square wave, and its higher harmonics matter. This does not show that existing theory fails, only that its simplest version does.

**Later finding.** [window-shape-rule](../window-shape-rule/) explains the gap. P = 154 is not divisible by 4, so this wave cannot be evenly spaced. For 111 and 43, where it can, the wave exists up to edge 33, close to the sign rule. But it withstands small shifts only up to about edge 18. The sign rule describes existence at best, not survival.
