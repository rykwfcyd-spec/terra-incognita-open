# Meeting every line without taking a whole line

<!-- summary:start -->
**In short.** How few points can touch every line while leaving at least one point of every line untouched? In the affine plane of order four the usual lower bound gives seven. The extra condition raises the minimum to eight.

`known` · `proof` · `computation` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![The affine plane of order four has 16 points and 20 lines. Five panels show the five families of four parallel lines. Every line holds at least one and at most three of the eight chosen points.](figure.svg)

## Why seven fails

A blocking set meets every line. In the affine plane over a field with q elements, two intersecting lines cover this requirement with 2q−1 points. Every line meets at least one of the two. The [Jamison and Brouwer–Schrijver bound](https://arxiv.org/pdf/1603.02933#page=14) shows this is minimal.

Now forbid a whole line inside the set. At q=4, none of the 11440 seven-point subsets of the 16 points passes both tests. Eight points suffice. Take the three points with second coordinates 0, 1 and 2 in each of columns 0 and 1, then add (2,3) and (3,3). Here 2 represents a root t of t²+t+1 and 3 represents t+1.

For orders 2 and 3 exhaustive enumeration finds no admissible set. At orders 5 and 7 the witnesses in [check.py](check.py) meet the lower bound at 9 and 13 points.

## Adding a line at infinity

Projective points are nonzero triples up to scaling. The [Bruen bound](https://backoffice.biblio.ugent.be/download/521804/1874798#page=24) gives at least q+√q+1 points when the set contains no line. At order 4 the seven nonzero binary triples attain it. For prime q the stronger [Blokhuis bound](https://arxiv.org/pdf/1603.02933#page=14) gives at least 3(q+1)/2 points. At orders 3, 5 and 7 the minima are therefore 6, 9 and 12 by the supplied witnesses. In particular the rounded Bruen bound of 11 at order 7 falls short. At order 2 all subsets fail.

The calculation normalizes each projective triple by making its first nonzero entry one. Every normalized normal vector defines a line by zero dot product. Restricting to triples starting with one gives the affine plane after dropping the empty intersection. For each witness the program requires both colors on every line.
