# The usual update order stops being the fastest when it gets cold

**日本語要約**：磁石の模型を計算機で動かすとき、二組に分けて片側ずつ更新するのが定番です。小さな模型を正確に計算すると、温度が低いところでは、左右を1つずつ交互に更新する方が速くなりました。ただし、似た仕組みの例は2016年に発表されています。低温ではどの順番も極端に遅いので、実用上の利点はほとんどありません。

## Setting

Ferromagnetic Ising model with coupling 1 and inverse temperature β on a network whose sites split into two sides. One sweep updates every site once by the heat-bath rule in a fixed order. Speed is the spectral gap of the sweep. The **two-block** order (red-black, checkerboard) updates one side and then the other. The **alternating** order switches sides after every single update.

## Results

| Network | β where alternating takes over | Limit of the gap ratio in the cold |
|---|---|---|
| K33 (3 + 3 sites, all joined across) | 0.418982 | 60/36 = 5/3 |
| K44 | 0.300605 | 1.2153 |
| K55 | not computed | 920/400 = 2.3 |
| Cube | 0.491813 (Gray-code order) | not computed |

On K33 the 720 orders fall into three classes. At β = 1 the two-block order is the slowest. On the 2×3 grid it is also the slowest class at β = 1.

For the corresponding Gaussian model on K33 (a Gauss-Seidel sweep), the two-block order was faster at every tested coupling. That is the expectation this result contradicts.

The explanation is simple. In the cold, a sweep must carry the system over a barrier between "all up" and "all down". Alternating updates let a flip on one side help the next flip on the other side within the same sweep. A block update of one side cannot.

## How it was checked

The numbers were first found by one AI system. A second one wrote new code without reading the first: transition matrices from products of single updates, crossing points by bisection, and cold rates from mean crossing times by an elimination without subtraction. All values above agree.

Not checked, and not claimed here: larger grids, Potts models, external fields, frustrated networks, K77, and a growth law in the size. The first report contains results on these.

## Prior work

- [He, De Sa, Mitliagkas and Ré (2016)](https://arxiv.org/abs/1606.03432) already give a model with two conflicting groups in which alternating between the groups is the best order and going through them one after the other is the worst. It has no temperature and is not an Ising model, but the mechanism is close.
- [Guo, Kara and Zhang (2017)](https://arxiv.org/abs/1705.05154) compare the two-block order with updates at random sites.
- [Gaitonde and Mossel](https://arxiv.org/abs/2410.11136) bound how much orders can differ in general.

What we did not find stated: the reversal with temperature against other fixed orders, and the exact cold ratios. We read these papers only in part, and older physics literature was not searched properly. Read this as a worked example, not as a new principle.
