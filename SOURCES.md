# Evidence boundaries and units

## Three source populations

The project cavity survey contains eight entries. Seven of them also occur in the ten-system local comparison. Three of those seven also occur in the TriDiff scenario I co-folding cohort. The survey and the separate eight-system benchmark are different sets with the same size.

The metadata in membership.json were exported from two survey versions, the comparison table, the main benchmark table and its manifest. The historical survey and its replacement have identical membership and different classifications. The archive does not establish whether the same criteria were used across versions. The manuscript reports the newer version and uses membership, not an inferred survey label, to define the comparison strata.

Record counts in the comparison archive are 12 in the three shared systems, 64 in four surveyed nonshared systems and 28 in three systems absent from the survey. One survey entry has no comparison trajectory. A zero row count means no observed trajectories. Event totals on that row are left blank. Each group counts records of its own type. Co-folds and comparison trajectories were measured at different stages. No single denominator combines them.

Two events in the scenario I archive can coincide. Their union equals the sum of the two marginal counts minus the intersection. The four exclusive outcomes in Table S1 instead concern paired global and local criteria across the entire eight-system benchmark. They are different variables.

## Files and independent checks

- **membership.json** records counts by source population. The aggregation removed system names. Source membership was separately checked against the archived manuscript list and the local reporting tables. The aggregate export alone cannot recover individual identity or confirm the original classifications.
- **archive_counts.json** contains three shared-system summaries and seven unshared summaries. Two batches for one system were pooled. Block histograms for shared systems record numbers of zero-, one- and two-event groups. compare_units.py computes the estimates and verify_stats.py independently checks them. The ten-system bounds in Figure S1 concern missing observations, not sampling uncertainty.
- **figure3_counts.csv** contains the archived pass counts and denominators. figure3_coordinates.json contains the separate numeric series extracted from the drawing source. Curves have repeated evaluations of the same records at ten cutoffs. They do not represent ten independent cohorts.
- **systems.json** contains anonymised four-category counts per backbone label. Each system has eight labels. Regimes I, II and III have three, two and three systems. **manifest_counts.json** stores archive integrity checks. The three-field key that omits the experimental arm is a deliberate counterexample. The actual alignment used unique record IDs. The order of system labels in Figure S2 should not be used to link entries with any other anonymous file.
- **endpoint_counts.csv** reproduces Table S1. The count of records meeting both criteria belongs to both marginal totals. Coverage at the backbone-label or system level means at least one qualifying record.
- **table_s2.csv** records matched margins. Group 1 is the screened group, group 2 is the random group. Allocation frequencies preserve both group sizes and the total passes in each block. Tail area is based on distance from the conditional expectation. The calculation does not make selection random or causal.
- **note_s1_counts.csv** contains the five original summaries for 58 structures with two paired directions each. Only their arithmetic is checked here. Coordinates and individual measurements are absent.
- **reproduce.py** keeps paired outcomes together in each resample. System draws use exact multiplicities for ordered draws. Pooled weighting recomputes the denominator each time. Equal system weighting averages within-system rates. Percentiles use the smallest support point at which the cumulative fraction reaches 0.025 or 0.975. The reference that resamples records separately assumes independence. Ranges describe sensitivity of these archived summaries with eight systems. No calibrated population claim follows.
- **system_distribution.csv** uses numerator and denominator of each possible difference as a fraction of one. Multiply by 100 for percentage points. The resamples field in resampling.csv represents exact cardinalities. Spreadsheet software should read it as text to preserve large integers.

The analytical scripts can be run locally without the raw data. A separate archive holds the manuscript source and complete rendered figures. Nothing here establishes method superiority or experimental binding.


## Records that occur in both comparisons

The first set contains 32 records and the second contains 36. Twelve earlier results were reused. The resulting union contains 56 distinct records. Twenty-four observations are additional evaluations of previously scored inputs. The union is for bookkeeping only.

The first check counted anonymous group totals in aggregate/lineage.json. A separate recount of the two archived tables produced aggregate/local_review.json. Both used the same source records. The linkage test checks consistency between these summaries, Figure 3 and Table S2. Raw files, identifiers, file digests and per-record measurements are omitted. The released summaries cannot establish chronology, confirm identity matches or independently reproduce the measurements.

## Paired outcome bounds

The four mutually exclusive cells in each group are both, global only, local only and neither. Write n for the group size and g and l for its two pass counts. Let c be the number passing both. The cells are c, g-c, l-c and n-g-l+c. Requiring each cell to be nonnegative gives

    max(0, g + l - n) <= c <= min(g, l)
    disagreements = g + l - 2*c
    minimum disagreements = abs(g - l)

The extrema add over disjoint groups. Each integer overlap between the limits can be attained, so feasible disagreement counts differ by two. The four rows in expected/overlap_bounds.csv use the same 208 observations each time. They fix counts for the whole sample, each regime, each system or each label within its own system. Each finer level adds constraints. A group with unequal lower and upper bounds contributes one to variable_overlap.

The global and local labels are two classifications on one record. A single group with positive totals under both criteria need not have variable overlap, since one criterion can cover the entire group. In the 64-group calculation one shared pass is forced by the margins. The other three shared passes fall in the only two groups with variable overlap. These groups total eight records from one system.

This is a retrospective accounting check at the published definitions. It uses no permutations of actual records, probability model, significance threshold or new evaluation. Margins are observed, so these bounds do not establish a causal mechanism or tell us how the criteria behave on a different population.
