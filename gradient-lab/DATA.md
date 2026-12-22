# Data dictionary and experiment details

All CSV files are UTF-8 with a header, except the four rectangular integer rank maps. Rows are paired observations. Reported summaries use ordinary arithmetic means of per-frame powers or peak shares. A ratio is computed from the two cell means. No p-values, observer scores or population confidence intervals are implied.

## Reading the study

* The central result uses **fixed32**. This is absolute centered error power, in squared linear-light units, measured through 32 cycles across the field of view. For a 512-pixel side it covers wavelengths of at least 16 pixels. For a 256-pixel side it covers wavelengths of at least 8 output pixels. The field of view is unchanged.
* At the reduced size, **low** instead stops at 16 cycles per image. That change matters. In the midtone sRGB recode the blue/white ratio is 2.057 at 32 cycles and 0.522 at 16. Subtracting the narrower band from the wider one gives 0.02339 U² for blue and 0.01045 U² for white. The corresponding blue fraction is 97.3%.
* **mse** includes every frequency and the squared bias. It can disagree with the ranking by broad error power. The visual plates amplify residuals, so apparent contrast in a diagnostic strip is not a claim about visibility in an unmodified image.

## File map

All paths below start from the archive root. The full source archive includes binary frames. The small tables-only archive includes CSV tables, rank maps and design records.

| Directory or filename | Meaning |
| --- | --- |
| `out/main/metrics.csv` | 240 fields × 2 pipelines × 4 methods × 3 stages = 5,760 rows |
| `out/sensitivity/metrics.csv` | 448 additional fields or registrations × 24 = 10,752 rows. Baselines come from main, angle 15° |
| `out/holdout/metrics.csv` | 16 curved textured fields × 24 = 384 rows |
| `out/*/blocks.csv` | One row per method/pipe/frame, 5,632 total |
| `out/{main,holdout}/followup.csv` | 176 fields × 2 pipelines × 3 starting conditions × 4 final rules = 4,224 exploratory rows |
| `out/mask0.csv` to `out/mask3.csv` | 64 × 64 integer ranks, row-major, no header |
| `out/mask_checks.csv` | 4 masks × 7 coverages × 3 patterns = 84 controls |
| `out/summary/` | Cell means, split contributions, prediction checks, mask comparisons and sensitivity |
| `out/*/frames/manifest.csv` | Examples in the source archive. Paths are relative to the enclosing main, sensitivity or holdout directory |

The 21,120 measurements comprise the three metrics tables and two follow-up tables. Some diagnostic branches deliberately repeat main endpoints. They serve as consistency checks and do not increase the independent sample count. The sensitivity cases reuse and overlap the original inputs. The 16 seeds use four masks in rotation, so angle averages and seed counts are descriptive.

## Input generation

Use binary64 light L in [0,1], and U = 255L. The scalar in the files is U. Define u = (x + 0.5)/512 − 0.5 and v analogously. The plane is

    U = base + jitter + span × (u cos θ + v sin θ).

| Scene | Base U | Axial span U per 512 pixels |
| --- | ---: | ---: |
| Shadow | 9.5 | 6.5 |
| Midtone | 51.5 | 18.5 |
| Steep control | 127.5 | 128.5 |

The 16 intercept jitters are in [−0.5,0.5). The same intercept and white-noise key pair across scenes, pipelines and angles in the main run. Angles are 0°, 15°, 30°, 45° and 90°. The square support means diagonals see different ranges even though gradient magnitude is fixed. Every reference value is checked for strict interior gamut.

The held-out field uses a distinct master key for the offsets, white thresholds and texture. It keeps the same four blue masks. The angle column is a zero placeholder for this nonplanar field. Let r = sqrt((u+0.17)² + (v−0.09)² + 0.0025). Use

    U = 34.5 + jitter + 25r + 0.24 sin(2π(5u + 44u² + 7v))
        + sum of six terms 0.085 cos(2π(f(u cos a + v sin a) + p)).

Each wave gets a seeded angle a, frequency f in [12,86), and phase p in [0,1). The explicit keys and counter schedule are in `src/field.rs` and independently reproduced by `scripts/reconstruct.py`. Seeds are integer indices 0 through 15. The primary master key is `0x6772616469656e74` and the held-out key is `0x686f6c646f757421`. Master XOR index is passed through SplitMix64 with its Weyl increment. Uniform samples use the upper 32 bits of the next keyed mix plus 0.5, divided by 2³².

For the crop experiment use the same extended parent plane and coordinate-based threshold patterns at eight global origins, (0,0), (1,0), (0,1), (1,1), (7,11), (31,23), (16,32) and (63,61). For the phase experiment only the threshold coordinates move. Both use 15° and both shallow scenes. The origin (0,0) is shared with the main panel. All decimation is aligned to the crop's top left, so odd offsets change block registration in the parent. The phase-only test isolates the pattern shift.

## Encodings and rounding

On the linear grid use z = U. For sRGB use z = 255E(L), with E(L) = 12.92L through 0.0031308, otherwise 1.055L^(1/2.4) − 0.055. For s = code/255 decode to L as s/12.92 through 0.04045, otherwise ((s + 0.055)/1.055)^2.4. Both pipelines have integer codes 0 through 255.

Take the floor of z and add one if its fractional part is at least the selected threshold. Endpoint codes are preserved. Thresholds are in (0,1).

* Nearest uses 0.5, so ties go up.
* White uses a pseudorandom uniform midpoint at each global coordinate. Hash the white key XOR ((y shifted left by 32) OR x). The color name denotes a stochastic reference, with no claim that a finite realization has an exactly flat spectrum.
* Bayer starts with B = [0] and doubles the side three times with block offsets [[0,2],[3,1]] added to 4B.
* Blue is a deterministic, tiled void-and-cluster threshold array. Choose mask number seed modulo four. For both ordered methods use (rank + 0.5)/area, indexed with global coordinates modulo tile side.

### Void-and-cluster construction

Each mask starts with 410 of 4,096 locations selected by sorting distinct scrambled integer keys. The toroidal distance uses the shortest wrapped offset in each axis. The Gaussian weight at squared distance d² is round(10¹² exp(−d²/4.5)). Densities are exact integer sums of these weights. All ties use the first row-major location.

Remove the occupied location of greatest density and test the emptiest vacant location. Move the point only for strictly lower density after removal. Otherwise restore it and stop relaxing. From that prototype, remove tightest points and assign ranks 409 down to 0. Restore the prototype and fill largest voids assigning 410 through 2047. Complement the bitmap and remove tightest remaining points for 2048 through 4095. Every mask must be a permutation. The implemented convention is a finite fixed-point variant of Ulichney's construction. The independent checker uses rolled arrays and explicitly reconstructs the complement.

For k = 1 through 7, compare coverage k/8 against shuffled ranks of the same size and a repeated Bayer pattern. Each control has exactly 512k active pixels. The greatest-to-smallest range of blue to shuffled low power was about 6.03% to 1.08%. Peak concentration is a separate output. Its magnitude can exceed shuffled rank concentration. The blue masks repeat every 64 pixels, which can produce spectral lines.

## Columns in metrics.csv

| Columns | Interpretation |
| --- | --- |
| id, group, scene | Frame identifier shared across the three stages, group main/crop/phase/holdout, and test field |
| seed, angle, x, y | Seed index, degrees, origin offsets in source pixels |
| mask, jitter, white_key | Associated mask index, intercept shift in U and hexadecimal white key, even for methods that ignore them |
| pipe, method, stage, n | linear/srgb, nearest/white/bayer/blue, native/box/recode, pixel width and height |
| bias, mse | Mean signed light error in U and mean square in U² |
| code_bias, code_mse | Same statistics in the chosen code coordinates against a continuous encoded reference |
| low, mid, high | Centered power in the three radial bands in U² |
| fixed32, hann32 | Centered power through 32 cycles/image, rectangular and tapered respectively |
| peak, peak_kx, peak_ky | Largest AC bin divided by AC power, and its signed bin coordinates in cycles/image. A conjugate partner may have equal power |
| parseval_abs | Absolute gap between MSE and squared bias plus all three band powers |
| ref_min, ref_max | Min and max of the comparison reference in U for the current stage |

Native error subtracts the unquantized U from the decoded output. Box error compares nonoverlapping arithmetic 2 × 2 averages of those two fields separately, retaining floating precision. Recode rounds the box output on the original grid, nearest with half-up ties and no new dither. It still compares with the continuous reference mean. All averaging takes place in linear light. Code errors at box use continuous re-encoding of each mean. In the sRGB linear toe only, blocks entirely at codes 0 through 10 use the exact arithmetic mean of their codes to preserve ties.

For P = n² pixels take the unnormalized forward 2-D transform of the centered light error. Assign power |F|²/P² per bin, omitting DC. With r the radius in cycles per output pixel, low is (0,1/16], mid is (1/16,1/4] and high includes every remaining bin, including the corners. The top-level comparison always uses r × n ≤ 32. For the periodic Hann sensitivity measure take a separable window w, subtract the w-weighted mean, apply w, and divide squared transform magnitudes by P times the sum of w². The tapered power is a sensitivity check and does not enter the raw Parseval identity.

## Blocks, diagnostics and summaries

In `blocks.csv`, blocks is always 65,536. Balanced counts all permutations of [a,a,a+1,a+1]. Up_balanced counts those becoming a+1. Delta_balanced and delta_other sum final code minus continuous box code over their respective subsets and divide by **all** blocks. Delta_total adds those contributions. Exact_half counts all exact half-code values. Even_delta_total is the mean change using ties to even.

In `followup.csv`, case identifies the field, start is white, blue or defer (keep full precision). Finish is half_up, even, fresh_white or fresh_blue. Fresh white uses a distinct key and fresh blue the next mask modulo four. The reduced view is always 256 × 256. The two fixed bands exclude DC and end at 16 and 32 cycles/image. The reported high band starts above 1/4 cycle per output pixel. MSE and power are U². The two signed biases are in U and codes.

Summary data use the same columns where possible. Mean absolute frame bias and maximum absolute frame bias prevent cancellation from masking individual frames. RMSE is the square root of mean MSE. In `*_tests.csv`, seeds_passing counts paired seed-level directions after averaging that seed's angles. The holdout has one field per seed. H2_Hann checks robustness to edge leakage. In `sensitivity.csv`, median_span is the median over seeds of each within-seed maximum minus minimum. Median_span_over_mean divides by that seed’s mean before taking the median. Ratios are omitted for signed bias. Max_span is the maximum absolute span. Do not pool the sensitivity rows into the primary panel.

## Binary samples and checks

Each manifest points to a row-major little-endian 512² binary64 U reference, a 512² byte code raster, a 256² binary64 decoded box raster in U, and a 256² byte recoded raster. No headers, padding or implicit gamma correction. There are 48 main, 16 sensitivity and 16 held-out sample sets. Each includes 65,536 recoded pixels. The complete numerical regeneration uses seeds and regenerated masks for every case, independent of these samples.

Rust uses an unnormalized complex radix-two FFT. Tests compare every bin against direct DFT sums for sides 4, 8 and 16, plus constant, impulse, sinusoid, Nyquist and band-edge controls. The first NumPy verifier checks example rasters, full complex FFT, periodic Hann, all block counts for those rasters, and algebraic identities on the tables. The second NumPy audit rebuilds every case from seeds, reconstructs the masks and computes the core bands via real FFT with Hermitian multiplicities. It verifies all core rows, excluding tapered powers, peak coordinates and block decompositions from that second comparison. The verification logs are in `checks/` in the full archive.
