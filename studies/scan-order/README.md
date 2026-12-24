# When alternating updates overtake two-block updates

**日本語要約**　磁石の模型で、二組のうち片方をまとめて更新する順番と、両方から一つずつ交互に更新する順番を比べました。K33、K44、立方体の三例では、温度を下げる途中で交互更新が一括更新を上回りました。交差点は遷移行列の固有値から求めました。さらに低い温度では、全スピンが下向きの状態から全て上向きになるまでの平均時間を比べました。この時間から求めた比は有限の温度での数値で、温度をゼロに近づけたときの極限は未証明です。

## Setting

Ferromagnetic Ising model with coupling 1 and inverse temperature β on a network whose sites split into two sides. One sweep updates every site once by the heat-bath rule in a fixed order. For the crossing calculation we use the absolute spectral gap of one sweep, one minus the second largest eigenvalue modulus. A larger gap means faster convergence by this measure. The **two-block** order (red-black, checkerboard) updates one side and then the other. The **alternating** order switches sides after every single update.

## Where the spectral gaps cross

The script constructs the full sweep matrices in floating point and uses bisection on the difference of the two gaps. The following are numerical crossings. Increasing β lowers the temperature.

- On the complete bipartite graph K33 (three sites on each side), alternating updates overtake two-block updates near β = 0.418982.
- On K44 the crossing is near β = 0.300605.
- On the cube the Gray-code order overtakes the two-block order near β = 0.491813.

The script does not locate a crossing for K55 or establish that the listed crossings are unique.

On K33 the 720 orders fall into three classes. At β = 1 the two-block order is the slowest. On the 2×3 grid it is also the slowest class at β = 1.

For the corresponding Gaussian model on K33 (a Gauss-Seidel sweep), the two-block order was faster at every tested coupling. That is the expectation this result contradicts.

## Passage times at lower temperatures

In the cold the system rarely moves between the two aligned states. Let τ be the mean number of sweeps to reach all-up starting from all-down. The script uses elimination without subtraction to compute τ. It reports the scaled rate (2/τ) exp(Eβ), with the same E for the two orders on each graph. In the ratio the scale cancels, leaving τ for two-block updates divided by τ for alternating updates.

- On K33 the script samples β = 2, 4, 6 with E = 10. At β = 6 the ratio is about 1.667.
- On K44 it samples β = 2, 3, 4 with E = 16. At β = 4 the ratio is about 1.215.
- On K55 it samples β = 2, 3, 5 with E = 26. At β = 5 the ratio is about 2.300.
- The cube has no passage-time calculation here.

For a symmetric two-state chain with switch probability at most 1/2 per step, the absolute spectral gap equals 2/τ. Using this relation for the full spin system would require an additional argument. The finite-temperature ratios above do not prove limiting spectral-gap ratios. A possible explanation for faster passage is that an alternating sweep can pass the effect of a flip back and forth between the two sides several times.

## How it was checked

A second AI system independently wrote the calculation after the initial results were reported. The [script](check.py) checks the crossings and compares the scaled passage rates at the largest sampled β for each complete bipartite graph with reference values at relative tolerance 0.001. It covers systems of up to ten spins.

## Prior work

- [He, De Sa, Mitliagkas and Ré (2016)](https://arxiv.org/abs/1606.03432) already give a model with two conflicting groups in which alternating between the groups is the best order and going through them one after the other is the worst. It has no temperature and is not an Ising model, but the mechanism is close.
- [Guo, Kara and Zhang (2017)](https://arxiv.org/abs/1705.05154) compare the two-block order with updates at random sites.
- [Gaitonde and Mossel](https://arxiv.org/abs/2410.11136) bound how much orders can differ in general.

We did not find the same temperature crossings in a limited search. We read these papers only in part and did not survey the older physics literature systematically.
