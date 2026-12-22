# Table guide

Open CSVs as UTF-8 text using comma separators and a header row. Treat seed and mask columns as text. Some spreadsheet programs will convert long identifiers or rational fractions into dates or rounded numbers. All coordinates use row-major IDs starting at zero in the northwest cell. In formulas, x = id mod w and y = floor(id / w). The viewer shows one-based column and row numbers alongside an optional zero-based cell ID control.

The common block key is (w, h, panel, block). Width comes first. Panel is A or B and the zero-based block number runs from 0 to 1023 per grid and panel. AB denotes the two panels pooled for descriptive reporting. A tree adds a method to that key. Each block contains exactly five methods.

| Method | Generation root | Algorithm |
| --- | --- | --- |
| dfs_random | uniform cell | randomized depth-first search |
| dfs_nw | cell 0 | same generator stream as dfs_random |
| kruskal | none | uniformly shuffled grid edges, joining components |
| wilson_random | uniform cell | Wilson's loop-erased walks |
| wilson_nw | cell 0 | same generator stream as wilson_random |

## Files and row counts

Counts exclude headers. The first eleven tables implement the frozen protocol. The last four are post hoc checks on the same saved trees.

| CSV | Rows | Contents |
| --- | ---: | --- |
| exact | 1,055 | Each tiny graph, method and valid labeled tree, including zero mass. num/den is exact probability. The last four columns are reduced rational shape measurements for that tree. |
| laws | 15 | Tree count, support, total variation from uniform as numerator, denominator and decimal, smallest positive mass, largest mass and exact mean outcomes. |
| frequencies | 1,055 | Per-mask production hits, expected rational probability, empirical fraction, absolute error, Bernstein bound and flag. |
| sampler_audit | 15 | Per-condition support, TV between empirical and exact laws, largest error and bound ratio, impossible hits and number of flags. |
| mazes | 40,960 | One row per tree. Seed, root, integer counts and measurements. |
| trees | 40,960 | One exact hexadecimal edge mask per saved tree. |
| routes | 262,144 | Shared ordered pair index, endpoints, Manhattan distance and all five path lengths and turn counts. There are 1,310,720 route measurements. |
| summary | 720 | Per grid, panel or pool, method and metric. Includes mean, sample SD, SE, pointwise 95% bounds and nearest-rank empirical percentiles. |
| contrasts | 1,008 | Paired left minus right differences for seven method pairs and 12 outcomes, pointwise intervals and strict negative, tied and strict positive counts. |
| primary | 64 | Panel-level positive minus negative oriented differences, paired SE, ±3.5 SE bounds, reversed block counts, ties and decision. For leaves the comparator comes first. For the other metrics DFS comes first. |
| first_reversal | 1 | First observed shorter NW-to-SE route for random-start DFS than random-root Wilson, searched in frozen grid, panel and block order. |
| pair_census | 40,960 | All distinct unordered pairs, complete-pair tortuosity, mean length across closed internal walls and integer sums separated by a vertical bar. Position 1 in the list means Manhattan distance 1. |
| census_summary | 20 | Pooled complete-pair means, registered sample minus census differences, RMS sampling error and mean closed-wall length. All intervals are pointwise. |
| census_contrasts | 28 | Paired complete-pair and closed-wall differences and 95% intervals for the seven method pairs. Sign counts refer to complete-pair tortuosity. |
| route_reversals | 10 | Individual blocks with DFS below the comparator for sampled or complete-pair tortuosity. Both columns are DFS minus comparator. |

## Measurement columns in mazes.csv

- random_root is the shared candidate start. generation_root is the actual start for the selected method and is empty for Kruskal. root_seed, pair_seed and maze_seed are unsigned 64-bit hexadecimal stream keys. Random and fixed starts of one algorithm reuse the maze key.
- leaves, perimeter_leaves, interior_leaves, sum_distances, turns and turn_slots are counts. The perimeter includes each corner once. sum_distances sums over unordered pairs. Turn counts apply only to the 32 sampled paths.
- leaf_fraction, perimeter_leaf and interior_leaf are fractions of all, boundary and strictly interior cells, respectively. perimeter_minus_interior is a signed difference in fractions. Multiply by 100 for percentage points.
- mean_path is the exact sum of path lengths divided by n(n−1)/2. diameter is the maximum pair distance. Distances count edges.
- tortuosity averages the 32 separate ratios of path length to Manhattan distance. sample_length averages the corresponding 32 lengths. turn_fraction is total turns divided by total internal path vertices, set to zero if that denominator is zero. A turn switches between horizontal and vertical movement.
- nw_se and ne_sw are fixed corner-route lengths. nw_se_minus_ne_sw is the first minus the second. These do not change which endpoints are averaged for other metrics.

## Decode a tree

Read the integer in base 10 for exact.csv, or use base 16 for trees.csv. Visit cells in increasing ID order. At each cell list its east edge if present, then its south edge if present. Edge 0 is the least significant bit. A one bit is an open passage. Leading zeros are meaningful padding in the large-grid hexadecimal string.

```python
def open_edges(w, h, mask_hex):
    bits = int(mask_hex, 16)
    for i in range(w*h):
        if i % w + 1 < w:
            if bits & 1:
                yield (i, i+1)
            bits >>= 1
        if i+w < w*h:
            if bits & 1:
                yield (i, i+w)
            bits >>= 1
    assert bits == 0
```

The main paired illustration uses w=32, h=32, panel A, block 0 and methods dfs_random and wilson_random, endpoints 0 and 1023. The third algorithm in the companion plate uses kruskal at the same block. The first corner-route reversal uses w=16, h=16, panel A, block 7 and endpoints 0 and 255.

## Uncertainty

Within-block differences retain the pairing of roots and endpoints. Standard errors use independent blocks as the sampling units. A descriptive percentile range is a range of observed maze values. A confidence interval describes Monte Carlo uncertainty in a mean. The pooled AB rows contain the same data as A and B. They must never be stacked as additional observations.
