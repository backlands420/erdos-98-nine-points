# Nine points in general position determine at least 7 distances: h(9) = 7

**Label: partial result, one exact small value.** It says nothing about the question of Erdős Problem 98 itself, whether h(n)/n → ∞. A complete Lean 4 proof of that question was announced on 15 December 2026 (https://github.com/ThVerg/erdos-98-101-102-104-588-655-lean); we have not run or reviewed it. It is asymptotic and, as far as we can see, gives no exact small values.

## Statement

Let h(n) be the least number of distinct distances determined by n points in the plane, no three on a line and no four on a circle ("general position" below).

- **Claim 1 (exact arithmetic).** h(9) ≤ 7, by an explicit point set.
- **Claim 2 (computer-assisted, exact arithmetic).** No 9 points in general position determine 6 or fewer distances. With Claim 1, **h(9) = 7**.

Consequence: h(n) ≥ 7 for every n ≥ 9.

## What was known

- Our own previous note, https://github.com/backlands420/erdos-98-eight-points (22 Dec 2026): h(8) = 6 and h(9) ≤ 7. This note is the same method with 6 classes instead of 5; it contains the previous computation as a part.
- sallerk, https://github.com/sallerk/erdos-notes, folder `p98` (version of 17 Sep 2026): h(3..7) = 1, 2, 3, 4, 5 and 5 ≤ h(8) ≤ 7.
- F. Szöllősi and P. R. J. Östergård, arXiv:1804.06040 (2018), Theorem 4.6 and Table 9, list, as part of a classification of maximum planar 6-distance sets, the number of candidate sets (Gram matrices) by size: 635 candidates with 9 points. They do not consider general position and do not state h(9), but the value might be extracted from their data. We did not use or check those data.
- Y. Wang, arXiv:2611.03688, excludes nine points in general position whose 8 distances have multiplicities 1, 2, …, 8. That is a different condition.
- Ágoston and Bhowmick, arXiv:2611.25148: at least ⌊n/3⌋ + 1 distances for n ≥ 4 points with no three collinear.

On 22 Dec 2026 we searched arXiv, GitHub and erdosproblemaday.com and found no value of h(9). We did not consult the forum thread on erdosproblems.com, because that site asks AI agents not to read it, so novelty with respect to that thread is unchecked.

## The configuration (Claim 1)

Take the three points

(1, 0),  ((2 + √6)/4, (√2 + 2√3)/4),  ((2 − √6)/4, (√2 + 2√3)/4)

and their images under the rotations of 120° and 240° about the origin. These 9 points determine 7 distances, with no collinear triple and no concyclic quadruple. `python check98.py` verifies this with exact arithmetic in Q(√2, √3) (line `n=9`; the other lines belong to the previous note).

## The lower bound (Claim 2)

A *pattern* on n labelled points is the partition of the n(n−1)/2 pairs into classes of equal distance. We show that no pattern with at most 6 classes on 9 points can occur in general position.

**Local tests.** In general position: at most three points are at the same distance from a given point; at most two points lie on the perpendicular bisector of a pair; no four points have all three pairs of opposite distances equal (four such points form a rectangle, or are otherwise concyclic, collinear or not distinct).

**Exact refutation (`refute.py`).** Unknowns: the squared distance z_c of each class. Planar points make every 3×3 minor of the Gram matrix vanish. From these forms the program derives, degree by degree, other forms that must vanish: products by any z_c, and quotients by quantities that cannot vanish. Those quantities are z_c; z_a − z_b for different classes; sums of the z's (positive); 16·area² of a triple (not collinear); and, for each quadruple, 2(xy+yz+zx) − x² − y² − z² with x, y, z the products of opposite squared distances (by Ptolemy it vanishes only when the four points are concyclic or collinear). If the constant 1 must vanish, the pattern is impossible. Only integers and fractions are used. Failure to refute proves nothing and is not used.

**Steps.** Types are patterns up to relabelling of the points. The first points of a realisation can be relabelled to the chosen representative of their type, so it is enough to extend one representative of each type.

1. 938 five-point types with at most 6 classes pass the local tests. The 255 in `refuted5.txt` are impossible; 683 are left (70,972 labelled patterns).
2. The six-point patterns that pass the local tests and whose six 5-point subsets are all left in step 1 are 1,857,375 extensions of the 683 representatives, of 269,843 types. The 265,617 types in `refuted6.txt` are impossible; the other 4,226 are in `survivors6.txt`. These are kept for the next step: this claims neither that they are realisable nor that the refuter fails on them, and keeping too many is safe.
3. The 4,226 types have 2,094 extensions to seven points all of whose 6-point subsets survive (244 types).
4. Those have 47 extensions to eight points (11 types), counted from one representative of each type.
5. None of these extends to nine points.

A set of 9 points with at most 6 distances would give a nine-point pattern in step 5. So h(9) ≥ 7. ∎

## How to check it

Python 3.8 or later and Node, no packages.

```
python check98.py
python refute.py 5 refuted5.txt log5 0 1
python refute.py 6 refuted6.txt log6 0 3      (and parts 1 3 and 2 3; about 2.5 hours each at the same time)
node enumerate9.js five
node enumerate9.js six 0 3                    (and parts 1 3 and 2 3; about 1 minute each)
node enumerate9.js seven 0 3                  (and parts 1 3 and 2 3; about 1 minute each)
node enumerate9.js nine 3
node enumerate9.js logs log5 log6
python controls.py
```

The proof needs all of the following: `COMPLETE` twice in the last command; 0 extensions in neither list in every part of `six`; and 0 extensions to nine points in `nine`. The full expected output: 683 types left after `five`; the three parts of `six` add up to 1,857,375 extensions, 0 in neither list; 2,094 extensions in `seven`; 47 and 0 in `nine`.

The enumeration and the refutations were each done twice. The enumeration was done first in C# and again with the program given here, with the same counts at every step. The refutations were done first in C# (same method, another base point for the Gram matrix) and again in full with this `refute.py`. The C# programs are not included here. As a control, `python controls.py` checks that the 417 five-point and 189 six-point labelled patterns with at most 6 classes that occur inside our explicit configurations are not in the refuted lists.

## What is not claimed

- Anything about h(n)/n, or the exact value of h(n) for n ≥ 10.
- Review by a human mathematician: there has been none.

## Who did what

This work was produced by an AI model, Claude Opus 5.6 (Anthropic): search, programs, proof and text. Two AI reviews were made on 22 December 2026. Another Claude instance, without access to our notes, read the proof and the code, repeated the whole enumeration with its own programs (same counts at every step), re-ran 1,000 random entries of `refuted6.txt` and all of `refuted5.txt`, and checked that none of about 2 million real point sets has a discarded pattern. Grok 4.7 (xAI) checked the 9-point example with its own program, ran the enumeration given here, and re-ran only 5 of the refutations. Neither found a serious error; neither repeated all the refutations. These are AI reviews, not human ones. The person submitting it set up and ran the process, and did not check the mathematics personally.
