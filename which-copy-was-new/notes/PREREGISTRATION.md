# Same line, different edit | private pre-run protocol, version 1

Frozen before implementation of the benchmark and before measuring results.
This is a local time-stamped commitment, without external registration or publication.
The companion SHA-256 record fixes this file. Any changes must be recorded separately.
The study tests recovery of synthetic provenance under specified priors. It does not
test human preference, Git, semantic quality or speed.

## Sample frame

Fixed root seed 0x73616d656c696e65. Use SplitMix64 with deterministic separation by
family, document number and intervention. Use rejection for unbiased finite draws.
Zero-based positions in all files. Draw 1,024 independent base files of n = 64 lines
in each of seven families. Values denote interned visible line strings. Equal values
are equal text. Unique occurrence IDs live only in the generator and scorer.
Never expose ID, intervention type, seed, file name or provenance to a diff routine.

- Calibration: 1,024 random permutations of 64 distinct values with four controls
  each. Delete a uniform line, insert a fresh line at a uniform gap, substitute one
  line with a fresh value, or substitute two nonadjacent lines with distinct fresh
  values. These 4,096 cases have unique optimal localization.
- Main: four IID families with equiprobable alphabets K = 2, 4, 16 and 64.
- Holdouts, run after main without tuning methods: Ribbons, a sequence of uniform
  run lengths from {1,2,4,8}, truncated at line 64, with four symbols chosen uniformly
  excluding the immediately preceding run symbol. Echoes, four independently drawn
  length-8 IID templates on eight symbols arranged A B A C B D A D. The former
  clusters equal neighbors and the latter repeats entire regions at a distance.

Each noncontrol file yields these eight histories. Draw positions independently
between interventions except for the three linked copy arms. Positions are uniform
unless qualified. The old file always has 64 lines.

1. Delete one occurrence.
2. Adjacent copy. Choose a uniform source, flip a fair coin to put a new copy
   immediately before or after it. Let its old maximal equal run have length r.
3. Flat copy. Reuse the same source and visible output, assign the inserted ID
   uniformly across the r+1 positions of the enlarged run.
4. Edge copy. Same visible pair again, insert at either end of that run by fair coin.
5. Replace one occurrence with a fresh line absent from the file.
6. Replace two nonadjacent positions (uniform over valid pairs) independently with
   values from the family alphabet, excluding the respective original values.
7. Rewrite two adjacent unlike lines as each other's values using two new IDs.
   Choose uniformly from unlike boundaries. Redraw an entirely constant base file
   if necessary to provide such a boundary.
8. Remove a line and retype its value with a new ID at a different final index
   at least two places away, uniform over ordered valid pairs. Retain invisible cases.

The total is 7,168 files and 53,248 histories, with 159,744 scored method outputs.
The three copy histories constitute *one* paired text per file, not independent
observations. No optional stopping, dropping ties, deduplication or tuning.

## Algorithms and validation

A patch costs one per deletion and one per insertion, with no move or substitution
primitive. Myers traces furthest-reaching diagonals, taking insertion when the
predecessor on k-1 reaches less far than that on k+1, deletion otherwise, subject
to boundaries. Greedily extend exact runs. Patience recursively anchors lines
unique on both sides of the current region in a longest increasing subsequence
of target indices (scan old order, replace lower-bound tails), using that Myers
implementation when no anchors exist. No prefix/suffix trim in patience itself.

Context uses dynamic programming to maximize the number of equal matches, then
the sum over matches of equal immediate left neighbors plus equal immediate right
neighbors in the original visible inputs. Equal boundary sentinels count. On a
remaining tie choose match, then deletion, then insertion in forward traversal.
No learning, per-family settings or history inputs. This is a separate exact
optimizer for the same primary cost as Myers.

For every history assert identity order and hidden-label consistency, consume all
old lines and reproduce all new lines by replaying every patch. Cross-check all
costs with an independent prefix/suffix edit-distance DP and force optimality for
Myers and Context. Require equivalent predicted patches across copy arms. Validate
against exhaustive tiny binary strings, including empty inputs, exact fixtures
(AA to A, A to AA, AB to BA, XAA to AAX), and enumeration of every deletion and
every adjacent duplication event on fixed documents. Repeat from clean extraction
and compare deterministic output bytes. Repair implementation errors transparently,
without revising hypotheses or sample sizes in response to outcomes.

## Endpoints and estimands

Primary endpoint: exact equality of both old deleted-index and new inserted-index
sets with the ID-derived planted sets. Side endpoints: exact equality by side,
and per-file F1 = 2 times intersection size / (predicted count + true count) on
each side with a nonempty true set. Report spurious change frequency on empty true
sides separately. Also report total script cost (insertions plus deletions),
excess over shortest, fraction longer than shortest, and hunks (maximal consecutive
edit blocks with no intervening match, no display context). Empty scripts have
zero hunks. Use per-cell means and counts, no pooling of incompatible mechanisms.

Count possible equal-line match edges on any shortest path by prefix/suffix DP.
A unique localization has exactly as many possible match edges as matches in one
optimum. Multiple edit orderings between the same matches do not introduce ambiguity.
Report separately (i) planted shortest, unique localization, (ii) planted shortest,
multiple localizations, (iii) planted longer than shortest. In (iii) no shortest
method can recover both planted sets. This classification is relative to shortest
scripts. What can be inferred given a specific editing process is a separate question.

The prespecified primary contrast is Context minus Myers in exact recovery for
adjacent copy on binary IID. Show the paired difference on flat and edge labels
on those very same texts, then the corresponding estimates by family, including
both holdouts. Use paired per-file differences and descriptive 95% Monte Carlo
intervals (mean +/- 1.96 times sample SD / sqrt(1024)), separately by cell.
These reflect independent-file sampling under each generator, not population
inference about natural edits. No multiple-testing claims. Also report exact
conditional predictions averaged over the sampled base files.

## Predictions

For each base file let R be its count of maximal equal runs, S its singleton run
count, and n its line count. Condition on the file and average over random edits.
For a uniform deletion every shortest method should achieve R/n. For an adjacent
copy, Myers (and patience here) should select a run endpoint, achieving R/(2n).
Context should favor an interior gap whenever r >= 2, yielding (R-S/2)/n. Its
advantage should be (R-S)/(2n), about +12.5 percentage points for binary IID.
For flat copy every shortest method should attain sum over runs of r/(r+1), divided
by n. For edge copy Myers and patience should score 1/2 and Context S/(2n). Thus
we expect a gain, a null and a reversal on identical visible texts, including
the two holdouts in expectation. Sample estimates will fluctuate.

Expect all methods to recover controls. Rewriting adjacent unlike lines should
cost four planted operations but only two in a shortest script. Patience can
exceed shortest cost on the XAA to AAX fixture because the unique X can displace
two common lines. Measure how often it overspends on retyping and other edits
without predicting its frequency or an overall winner. Other breakdowns and
illustrations are descriptive or exploratory.
