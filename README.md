# Maximum eccentric connectivity index of graphs with given order and size

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07360](https://hexagonmath.org/2612.07360).

Which network with a given number of points and connections has the largest eccentric connectivity index? In
2014 J. Zhang, Z. Liu and B. Zhou conjectured an answer [1], and in 2019 P. Hauweele, A. Hertz, H. Mélot,
B. Ries and G. Devillez stated the conjecture in a more precise form [2]. The paper in this repository,
[paper.tex](paper.tex), proves it in this form.

## The question

Take a network (mathematicians say graph) in which every point can be reached from every other one. The
eccentricity of a point is the number of steps to the point that is farthest away from it. Give every point a
score, the number of its connections times its eccentricity. The sum of all scores is the eccentric
connectivity index. It comes from chemistry, where it was introduced in 1997 to compare molecules [3].

For example, a ring of 5 points has 5 connections. Every point has 2 connections and eccentricity 2, so the
index is 5 * 2 * 2 = 20. A triangle with a tail of two more points also has 5 points and 5 connections, but its
index is 25:

    a
    |\
    | u1 - u2 - u3
    |/
    u0

| Point | Connections | Eccentricity | Score |
| --- | --- | --- | --- |
| a | 2 | 3 | 6 |
| u0 | 2 | 3 | 6 |
| u1 | 3 | 2 | 6 |
| u2 | 2 | 2 | 4 |
| u3 | 1 | 3 | 3 |

## The answer

The best network is a tight cluster with one long tail. Take a path u0, u1, ..., uD and a group of n - D - 1
further points that are all connected to each other and to u0 and u1. Connect k points of the group also to
u2. This network is called E(n, D, k), and the picture above is E(5, 3, 0).

Let n be the number of points and m the number of connections, with n - 1 <= m <= (n - 1)(n - 2)/2. Then
there is exactly one network E(n, D, k) with these numbers, and it has the largest index. Its D is the
largest distance between two points that is possible at all with n points and m connections.

No other network reaches the same index, with one exception. If m = (n - 1)(n - 2)/2, then D = 3, and each
point of the group can be connected either to u0, u1, u2 or to u1, u2, u3 without changing the index. This
gives n/2 - 1 different networks with the largest index, rounded down. For n = 7 and m = 15 there are two.

For m greater than (n - 1)(n - 2)/2 the question is easy. The paper has the answer in two lines.

## The idea of the proof

If the largest distance in the network is d, then no score is larger than d times the number of connections
of the point. So the index is 2dm minus a loss, and the loss is not negative. Look at a shortest path of length
d. Its inner points have smaller eccentricities than d, and this alone gives a certain loss. It can only be
smaller if some inner point of the path is unusually far from a point outside. The main step shows that a
single point of this kind forces many missing connections, too many for a network with m connections if d is
close to D. For smaller d the difference between 2dm and 2Dm is too large to be made up.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes a few seconds. The last line has to be
CONFIRMED. The functions `eccentricities`, `index`, `E` and `F` at the beginning are the definitions above.
The program makes all connected networks with up to 8 points, computes the index of each of them, and compares
the largest value and the list of all networks that reach it with the theorem. With `python3 verify.py 9` it
also goes through all networks with 9 points, which takes one or two minutes.

The second program shares no code with the first one and also takes a few seconds:

    python3 second_check.py

It counts in another way, follows every step of the proof on about 12000 networks with up to 16 points, and
compares the theorem with results from the literature. They
cover only small cases. That the theorem holds for all n and m rests on the proof, which does not use them.

## Earlier work

- J. Zhang, Z. Liu and B. Zhou [1] settled the case n <= m <= n + 4, for m >= n + 2 only from some n on, and stated the
  conjecture. M. Tavakoli, F. Rahbarnia and A. R. Ashrafi [6] stated the largest index for m = n + 2 and m = n + 3
  for all n >= 6.
- P. Hauweele and others [2] found the largest index for given n and given largest distance, and for given n
  alone. They stated the conjecture again, with the list of the other networks that reach the same index.
- M. Tavakoli, F. Rahbarnia, M. Mirzavaziri and A. R. Ashrafi [4] announced a proof in 2014. It
  consists of two observations about the network E(n, D, k) and does not estimate the index of any other
  network. The question was stated again as a conjecture in [2], and [5] still treats the statement of 2014 as
  a conjecture, except for its uniqueness part.
- S. Bonte, G. Devillez, V. Dusollier and H. Mélot [5] show the example with 7 points and 15 connections in
  which two networks have the largest index.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

What is the largest index if n, m and also the largest distance d are given, with d smaller than D? And has
E(n, D, k) also the largest sum of the products of the eccentricities of two connected points? The program
finds that this is so for n up to 8.

## References

1. J. Zhang, Z. Liu and B. Zhou, [On the maximal eccentric connectivity indices of
   graphs](https://doi.org/10.1007/s11766-014-3023-7), *Applied Mathematics - A Journal of Chinese
   Universities* 29 (2014), 374-378, free [on the site of the
   journal](http://www.amjcu.zju.edu.cn/amjcub/2010-2019/201403/374-378.pdf).
2. P. Hauweele, A. Hertz, H. Mélot, B. Ries and G. Devillez, [Maximum eccentric connectivity index for graphs
   with given diameter](https://arxiv.org/abs/1808.10203), *Discrete Applied Mathematics* 268 (2019), 102-111.
   Section 4.
3. V. Sharma, R. Goswami and A. K. Madan, Eccentric connectivity index: a novel highly discriminating
   topological descriptor for structure-property and structure-activity studies, *Journal of Chemical
   Information and Computer Sciences* 37 (1997), 273-282.
4. M. Tavakoli, F. Rahbarnia, M. Mirzavaziri and A. R. Ashrafi, [Complete solution to a conjecture of
   Zhang-Liu-Zhou](https://toc.ui.ac.ir/article_5986.html), *Transactions on Combinatorics* 3 (2014), no. 4,
   55-58.
5. S. Bonte, G. Devillez, V. Dusollier and H. Mélot, [PHOEG: an online tool for discovery and education in
   extremal graph theory](https://arxiv.org/abs/2603.27242), preprint, March 2026. Section 4.2.
6. M. Tavakoli, F. Rahbarnia and A. R. Ashrafi, [Tricyclic and tetracyclic graphs with maximum and minimum
   eccentric connectivity](https://doi.org/10.7508/ijmsi.2016.01.012), *Iranian Journal of Mathematical
   Sciences and Informatics* 11 (2016), no. 1, 137-143.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
