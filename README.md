# The face numbers of the state polytope of a chain code

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10717](https://hexagonmath.org/2612.10717).

Draw a row of circles in which every circle crosses only its neighbors. In 2018 R. Davis attached a polytope to such a
picture, by way of algebra, and conjectured how many corners, edges and faces of every dimension it has [1]. The paper
in this repository, [paper.tex](paper.tex), shows that this is right for up to four circles and wrong for every longer row.

## From circles to a polytope

A row of three circles has five regions: three that belong to one circle only, and two in which neighbors overlap. The
region outside the three circles counts as well. Give every region a letter,

    t0   outside              s1   in the circles 1 and 2
    t1   in circle 1 only     s2   in the circles 2 and 3
    t2   in circle 2 only
    t3   in circle 3 only

and call two products of letters equal if they have equally many letters and cover every circle equally often. Then
t1 t2 = s1 t0, because both products have two letters and cover the circles 1 and 2 once each. In the same way t2 t3 = s2 t0
and s1 t3 = t1 s2.

Now decide for each of these equations which side is simpler. The choices must not contradict each other, for example by
going around in a circle. For three circles there are six possible systems of choices. They are the corners of a hexagon,
and the edges of the hexagon belong to the systems that differ in only one decision. For longer rows the same idea gives a
polytope in more dimensions. It is called the state polytope.

## The conjecture and the answer

The conjecture says that for l + 1 circles the number of faces of dimension k is the number of ways to walk on squared
paper from one corner of an l by l square to the opposite corner, if only steps to the right, upwards and diagonal steps
are allowed and exactly k steps are diagonal. (The formula printed with the conjecture is a different one and has a
misprint.) For the number of facets, which are the faces of dimension l - 1, this is l (l + 1).

| circles | | corners | edges | | | | | |
| --- | --- | --: | --: | --: | --: | --: | --: | --: |
| 2 | both | 2 | 1 | | | | | |
| 3 | both | 6 | 6 | 1 | | | | |
| 4 | both | 20 | 30 | 12 | 1 | | | |
| 5 | polytope | 90 | 182 | 117 | 25 | 1 | | |
| | conjecture | 70 | 140 | 90 | 20 | 1 | | |
| 6 | polytope | 480 | 1226 | 1103 | 408 | 53 | 1 | |
| | conjecture | 252 | 630 | 560 | 210 | 30 | 1 | |
| 7 | polytope | 3572 | 11194 | 13204 | 7186 | 1753 | 149 | 1 |
| | conjecture | 924 | 2772 | 3150 | 1680 | 420 | 42 | 1 |

The paper proves that the polytope of a row of l + 1 circles has at least l (l + 1) + (l - 2)^2 / 4 facets, rounded
down. For five or more circles this is more than the conjecture allows.

## Why there are more facets

A facet belongs to a way of giving weights to the letters. If the weights leave many equations undecided, so many that
one more decision would settle everything, then they describe a facet. The l (l + 1) expected facets come from weights
on an unbroken run of overlaps. For five circles give weight 1 to s1 and s4 and weight 0 to everything else, and look at
the three products that cover every circle once with three letters:

| product | weight |
| --- | --: |
| t1 s2 s4 | 1 |
| s1 t3 s4 | 2 |
| s1 s3 t5 | 1 |

The first and the last product have the same weight, so the equation between them stays undecided. Together with the
undecided equations between products of weight 0 this is enough for a facet, and it is not one of the expected ones. For
longer rows the paper uses the products that cover an odd number of circles.

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and a few seconds. The last line has to be CONFIRMED. For up to six
circles the program finds all equations from the definition, builds the polytope and counts its faces. For up to 13 circles it
checks the facets in the proof. With `python3 verify.py 6` it also counts the faces for seven circles, which takes about
half a minute.

    python3 second_check.py

This takes less than a minute. It shares no code with the first program and never looks at products of letters. It uses
that the corners of the polytope belong to triangulations of a point set, and counts these for up to seven circles.
The file face_numbers.json has the face numbers and the normal vectors of all
facets for up to seven circles.

The programs only cover small cases. That the conjecture fails for every row of five or more circles rests on the proof, which
does not use them.

## Earlier work

The state polytopes and the conjecture are due to Davis [1]. The numbers for four circles were known in another form:
they are the face numbers of the secondary polytope of the order polytope of a small "snake poset". M. von Bell and six
coauthors counted its corners [4], and M. Bradley, S. Cyrusian, A. Jones, M. Tomba and K. Tung computed all its face
numbers [5]. The numbers that they give for larger posets do not occur in the table above.

## What is open

For 2, 3, 4, 5, 6 and 7 circles the polytope has 2, 6, 12, 25, 53 and 149 facets. Which weights describe the facets in
general? How fast do the numbers of facets and corners grow?

How the work was made is stated in the Acknowledgments of the paper.

## References

1. R. Davis, [State polytopes related to two classes of combinatorial neural codes](https://arxiv.org/abs/1808.06721v2),
   *Advances in Applied Mathematics* 142 (2023), 102418. The conjecture is Conjecture 5.2 of the preprint.
2. B. Sturmfels, *Gröbner Bases and Convex Polytopes*, University Lecture Series 8, American Mathematical Society, 1996.
3. R. Ehrenborg, G. Hetyei and M. Readdy, [Simion's type B associahedron is a pulling triangulation of the Legendre
   polytope](https://arxiv.org/abs/1607.06061), *Discrete & Computational Geometry* 60 (2018), 98-114.
4. M. von Bell, B. Braun, D. Hanely, K. Serhiyenko, J. Vega, A. R. Vindas-Meléndez and M. Yip, [Triangulations, order
   polytopes, and generalized snake posets](https://arxiv.org/abs/2102.11306), *Combinatorial Theory* 2(3) (2022), 10.
5. M. Bradley, S. Cyrusian, A. Jones, M. Tomba and K. Tung, [On triangulations of order polytopes for snake
   posets](https://www-users.cse.umn.edu/~reiner/REU/REU2024notes/Problem_1__Snakes_and_Ladders.pdf), REU report,
   University of Minnesota, 2024.

The paper has the full list of references.

## License and citation

Programs and data: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
