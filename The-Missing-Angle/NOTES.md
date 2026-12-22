# Mathematical supplement

This note separates the finite study from deductions about the model. The results on the fixed grids, the closed-form controls and the paired comparisons were planned in `protocol/PLAN.md`. The exact phase identity, interval audit, subgroup reading, constructive decimal-grid check and convergence proof are additional analysis. No search outside the frozen 520 + 130 runs contributes to the results.

## 1. Four polygonal norms

Let \(V\) be one of the four finite signed sets of primitive moves. Define

\[
 B_V=\operatorname{conv}\{v/|v|_2:v\in V\},\qquad
 N(d)=\inf\{c\ge 0:d\in c B_V\}.
\]

These centrally symmetric polygons contain a disk around zero, so their gauges are norms. The triangle inequality follows directly from convexity. Each vertex \(v/|v|_2\) is extreme on the unit circle, so \(N(v)=|v|_2\). Since \(B_V\) lies in the Euclidean unit disk, \(N(d)\ge |d|_2\) for every displacement.

For adjacent rays \(u,v\) in counterclockwise order, write \(d=au+bv\) with nonnegative coefficients. The supporting line through the two unit rays gives a lower bound of \(a|u|_2+b|v|_2\), achieved by that mixture. In every quadrant all adjacent determinants equal one. The first quadrant, listed from horizontal to vertical, suffices by symmetry.

| Stencil | First-quadrant primitive vectors, including its endpoints |
|---|---|
| S4 | (1,0), (0,1) |
| S8 | (1,0), (1,1), (0,1) |
| S16 | (1,0), (2,1), (1,1), (1,2), (0,1) |
| S32 | (1,0), (3,1), (2,1), (3,2), (1,1), (2,3), (1,2), (1,3), (0,1) |

In step coordinates the coefficients \(a=\det(d,v)\), \(b=\det(u,d)\) are integers. A free path using exactly those counts stays in the rectangle spanned by the endpoints. Consequently the free grid optimum equals \(N(d)\) in physical units at every spacing containing both endpoints. For \(x\ge y\ge0\) the first two norms are \(x+y\) and \(x+(\sqrt2-1)y\).

For sector width \(g\) and angular displacement \(t\) from the sector bisector, project onto the bisector to obtain
\[
 \frac{N(d)}{|d|_2}=\frac{\cos t}{\cos(g/2)}.
\]
This makes \(\sec(g_{\max}/2)-1\) the worst fractional excess in the continuous angular law. It is a supremum for unconstrained lattice bearings. The exact S8, S16 and S32 maximizers have irrational slope. The finite grid witnesses are close and are reported separately. In the absence of an angular gap, this source of excess disappears. Adding directions that leave the largest gap unchanged need not lower the worst error.

## 2. Why the visibility reference is global

The feasible region is the closed outer box minus open rectangle interiors. All rectangles have mutually disjoint closures and positive distance from the outer box. The domain admits rectifiable paths. A minimizing sequence in either norm can be parameterized at constant speed on a common interval with uniformly bounded Euclidean speed, by equivalence of norms. A uniformly convergent subsequence exists by compactness and equicontinuity. Its limit is feasible by closedness. Length is the supremum over finite partitions of sums of chord lengths, hence lower semicontinuous.

Among all directional minimizers choose one minimizing Euclidean arclength. This choice exists by the same argument and only proves existence of a suitable path. It is separate from the tie rule in the search program. Away from obstacle vertices a small neighborhood intersected with the feasible set is convex, also at the outer boundary. Replacing a nonstraight subarc by its chord cannot increase the norm length, and strictly lowers Euclidean arclength. A shortest path cannot contain a nonconstant loop. It therefore has a representative made of finitely many straight segments joining the endpoints and obstacle vertices. Full visibility tests keep exactly such admissible segments. This proves completeness of the visibility graph for either norm.

Write \(E\) for the Euclidean optimum and \(S\) for the independently optimized directional optimum. Every grid path has directional cost equal to its Euclidean length. Write \(L\) for the grid optimum. Consequently
\[
 E\le S\le L,\qquad
 \frac{L-E}{E}=\frac{S-E}{E}+\frac{L-S}{E}.
\]
Evaluating the Euclidean optimizer with the directional norm gives \(S/E\le \sec(g_{\max}/2)\). This is a bound on the directional component. A coarse grid may also pay a positive placement residual.

## 3. Exact penetration tests

For a segment \(a+t(b-a)\), \(t\in[0,1]\), the interior of one axis-aligned rectangle requires a simultaneous strict inequality in both coordinates. A nonconstant coordinate supplies an open rational interval after sorting its two cut parameters. A constant coordinate is either strictly inside its slab or excludes a hit immediately. A hit exists exactly when the intersection after clipping has positive width. Zero-width intersections, tangent corners and boundary collinearity pass. Rust compares fractions by integer cross multiplication. All products fit the chosen types on the frozen domain.

The Python verifier instead looks for separation in the two coordinate axes and in the segment-normal direction. For the latter it compares the absolute projected distance to the projected radius using doubled center coordinates and integers. Touching counts as separation for the open rectangle. This independent test also handles point segments. Independent synthetic midpoint tests check 7,203 configurations, including interval endpoints.

## 4. The four single rectangles

Let the rise be \(r=3,3.2,3.5,3.8\). The upper visibility path has Euclidean length \(6+2\sqrt{64+r^2}\). The lower alternative requires a rise in absolute value of 6. Any continuous path crosses the central vertical line, and any S4 or S8 grid path has a vertex there, since horizontal moves never jump a whole column. At grid spacing \(1/q\) the upper rise is at least \(R=\lceil qr\rceil/q\). The total horizontal variation is at least 22 and total vertical variation at least \(2R\) or more on the lower alternative. For S8 the cost is at least the horizontal variation plus \(\sqrt2-1\) times the vertical variation, including any purely vertical steps. A monotone approach using diagonals before the rectangle, a horizontal central section and a symmetric descent attains this. Thus
\[
 L_8=22+2(\sqrt2-1)R,\qquad L_4=22+2R.
\]
Replacing \(R\) with \(r\) gives the two directional optima. These identities passed all 40 additional grid checks.

## 5. Supplemental certificate for the coarse S16 advantage

For each layout compare the continuous S8 floor with a feasible unit-grid S16 witness \(W\). If \(S_8-W>0\), even the best possible S8 grid has strictly greater cost than the displayed S16 path. This statement does not require a numerically exact S16 optimum, although its optimality was separately checked to the specified tolerance.

Coordinates use integral ticks. For \(n\) squared ticks, bound \(\sqrt{n}\) below by \(\lfloor10^{24}\sqrt n\rfloor/10^{24}\) using integer square root and above by the next subdivision unless exact. Apply the corresponding bounds to the octile weights. Floyd-Warshall with lower edge costs supplies lower bounds on \(E,S_8\). The upper costs of feasible reference paths supply upper bounds. Bound \(W\) by summing stepwise intervals. Form the tight endpoint enclosure of \(100(S_8-W)/E\) by rational arithmetic with a positive denominator. Average before rounding outward. In `derived/bounds.csv` the integer cost columns are in units of \(10^{-24}\) tick. All percentage-point intervals are rounded outward to ten decimal places.

| Cases | Enclosed mean advantage of S16 in percentage points |
|---|---:|
| All twelve | [0.5713005241, 0.5713005242] |
| Four with all integer corners | [2.0929837248, 2.0929837249] |
| Eight containing decimal corners | [-0.1895410763, -0.1895410762] |

The seven positive case bounds are H01, H02, H03, H05, H06, H09 and H10. The other four strict comparisons have explicit S8 grid witnesses below the coarse S16 path. H12 is an aligned tie. The decimal subgroup splits four to four. Its reversal is in the mean.

## 6. A certificate on tenths

For S8, if all obstacle corners and endpoints lie on the lattice, then \(L_8=S_8\). Scale to one grid step. Split any visible segment with integer endpoints at each integer value of its major coordinate, the coordinate changing by the greater absolute amount. Round the minor coordinate down at each split. Its changes are monotone and at most one unit per slice. The rounded chain therefore has exactly the required numbers of cardinal and diagonal moves. Its Euclidean cost equals the directional cost of the unrounded segment.

Within one open unit slab of the major coordinate each rectangle either spans it or misses it. For each spanning rectangle the visible segment stays on one side of its forbidden minor interval. Its endpoint limits do too. The interval ends are integers, so flooring preserves the relevant weak inequality on both sides. Linear interpolation then stays on the allowed side. An interior hit at a slab endpoint would give a positive interval of hits by continuity, which is impossible. This also preserves the outer box when aligned. Concatenate at the exact corners of an optimal visibility path.

For this panel ten is a common denominator. The twelve exhibited chains in `derived/constructed_q10.csv` have 2,701 steps in total. Independent integer projection and exact rational clipping both accept all steps. The counts of each kind of move agree exactly with the visibility displacements. The construction is an algebraic check and adds no measured expansions. It also explains why an S8 path can pass through a corner at q=16 without being able to turn there.

## 7. A fixed-layout convergence bound

The following is a mathematical consequence of the model, not an inferred regression or an additional preregistered prediction. For every fixed configuration here and every one of these four stencils there are constants \(C,h_0>0\) such that
\[
  0\le L_h-S\le Ch\quad(0<h<h_0)
\]
along spacings containing the fixed endpoints. The box, endpoints, rectangles and stencil stay fixed. The two endpoints and rectangles are strictly interior to the outer box. The endpoints have positive obstacle clearance and the closed rectangles are separated. The constants may depend on all of this geometry. There is no assertion of monotonicity between non-nested grids.

**Displacement field.** Take an S-minimizing corner polyline. It stays a positive distance from the outer boundary because every vertex is interior to the convex outer box. Use maximum-norm distance for clearance. Around each rectangle \(R\) choose a positive width \(d\) small enough that its closed \(2d\) neighborhood avoids the other such neighborhoods, both endpoints and the outer boundary. For center \(c\) and positive half-extents \(b\), let
\[
 V_i(x)=\chi_R(x)\operatorname{clamp}((x_i-c_i)/b_i,-1,1),\quad
 \chi_R(x)=\operatorname{clamp}(2-\operatorname{dist}_\infty(x,R)/d,0,1).
\]
Sum the fields across rectangles. The resulting \(V\) is Lipschitz with finite constants \(K_\infty\) and \(K_N\) in the maximum and directional norms. Its maximum-norm magnitude is at most 1. Map the path by \(F_r(x)=x+rV(x)\). Within distance \(d\) of any rectangle, a feasible point saturates at least one coordinate in the outward direction. Its new clearance is at least \(r\). Elsewhere the old clearance to that rectangle exceeds \(d\) and displacement is at most \(r\). For sufficiently small \(r\), the whole image has clearance at least \(r\) from all rectangles and the box exterior. The endpoints are fixed.

**Fixed subdivision.** Subdivide each original straight piece once into subsegments satisfying \(K_\infty\|x-y\|_\infty\le 1/2\). This uses a fixed number \(m\) of pieces, independent of \(h,r\). At fraction \(t\) of a subsegment, the chord between transformed endpoints differs from the transformed point by at most
\[
 2r\,t(1-t)K_\infty\|x-y\|_\infty\le r/4.
\]
The transformed chords together cost at most \((1+rK_N)S\). Rounding vertices to the nearest grid coordinates perturbs each chord by at most \(h/2\) in maximum norm. The additional directional length is at most \(2mh\), since \(N(z)\le |z_1|+|z_2|\).

**Balanced steps.** For a nonzero rounded chord use adjacent directions with integer counts \(a,b\). If \(n=a+b\), after \(j\) moves take \(\lfloor ja/n\rfloor\) copies of the first and fill the remainder with the second. Consecutive first counts differ by zero or one. The deviation from the linearly parameterized chord at a step boundary equals the fractional count error times \(h(u-v)\). Piecewise-linear interpolation preserves that bound on every edge. Thus the maximum-norm deviation is at most \(Mh\), with \(M=\max\|u-v\|_\infty\) over adjacent rays. A zero chord can be omitted. The cost equals the directional norm of the rounded displacement.

Choose \(r=2(1+M)h\). Then \(r-r/4-h/2-Mh>0\), which keeps the chain feasible. Its cost is bounded by \(S+[2(1+M)K_NS+2m]h\). The lower bound follows from relaxation. This establishes the result and identifies exactly which error term survives as \(h\) tends to zero.
