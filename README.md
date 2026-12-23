# TriDiff evidence checks

This repository checks the arithmetic and internal consistency of selected results in the TriDiff manuscript. It contains anonymous counts and group summaries, plotting values and statistical checks. It does not implement TriDiff, generate predictions or evaluate individual structures. Counts describe an archived computational study and do not demonstrate binding.

## Quick start

Use Python 3.10 or newer from the repository root, with assertions enabled. No dependencies beyond the standard library, network access, model files or credentials are needed.

```text
python -I audit_all.py
python -I check_lineage.py
python -I check_overlap.py
```

The three commands check summary statistics, repeated records and bounds on paired outcomes. Add `--export` to each command to save the tables in the recalculated directory. The frozen references live in expected. See [Evidence boundaries and units](SOURCES.md) for definitions and limitations.

## Checking the archived input files

All three commands first check the 11 public aggregate files against the [original data snapshot](https://github.com/Yitian12321/TriDiff-evidence/tree/2f46b08c9a6f1358cf47a5e326575a17480b6ccb/aggregate). Run `python -I check_inputs.py` for this check alone or `python -I test_inputs.py` to run the regression tests on temporary copies.

The input check catches changes that an arithmetic check can miss. For example, a zero proportion can hide an incorrect denominator. The checks include complete group labels, row totals, nonnegative cell counts, consistent denominators within series and unambiguous input fields. A separate check compares parsed content with the archived fingerprints in `expected/input_snapshot.json`. It ignores UTF-8 byte-order marks, line endings, JSON spacing and JSON key order. It retains CSV field values, column order and row order.

An input error stops the run before export. Prior exports may still be present. Use a clean checkout for each reproduction. For an independent analysis of modified data, keep it separate from these frozen release checks. Matching the snapshot establishes file consistency only. It cannot confirm the original measurements or the assumptions behind them.

## Coverage

| Manuscript item | What is checked | Output |
|---|---|---|
| Table 1, scenario I and the table beside Figure S1 | Membership of the archived cohorts by source, counts of two events and their intersection | cohort_counts.csv |
| Figure 3 | Agreement of 70 archived counts with the seven plotted series | Summary in standard output |
| Figure S1 | Event rates, leave-one-system-out comparisons, equal-opportunity counts and missing-system bounds | rates.csv, estimands.json, record_opportunities.csv, system_bounds.csv |
| Table S1 | Twenty count entries derived from four exclusive outcomes in eight systems | Summary and by_system.csv |
| Table 2 and supplement page 2 | Arithmetic of repeated records across two historical sets | cohort_lineage.csv |
| Table 3A | Anonymous group totals, mean and population SD, median scale and subset accounting | Standard output from check_table3a.py |
| Section 4.3 and Figure S2a | Joint counts and attainable disagreements at four levels of grouping | overlap_bounds.csv |
| Table S2 | Conditional allocation distribution using seven anonymous groups and fixed margins | conditional_check.csv |
| Note S1 | Internal consistency of five archived aggregate rows, number of directions and endpoint totals | Summary in standard output |
| Figure S2, Table S3 and Note S2 | Paired-criterion counts, coverage, deletions and exact empirical resampling distributions | by_system.csv, coverage.csv, omissions.csv, resampling.csv, system_distribution.csv |

The stored expected CSVs are regression references. The scripts calculate results from the aggregate inputs before reading those references. A match does not validate the original structures, their measurement, or every field in the manuscript. No new experimental observations are included. See SOURCES.md for provenance, units and limitations.

## Repeated records in Table 2 and Supplement page 2

The linkage check compares first-set, second-set and intersection totals with the archived Figure 3 and Table S2 aggregates. The first three rows of [expected/cohort_lineage.csv](expected/cohort_lineage.csv) are mutually exclusive. The second set includes 12 earlier evaluations and 24 additional evaluations of prior inputs. Neither set belongs to the main benchmark. The number of unique records is not an independent sample size. The two historical sets were assembled differently.

## What overlap is possible?

Of 208 records, 8 pass one criterion (global) and 32 pass the other (local), with 4 in common. Across all records, the two pass sets could share between 0 and 8 records given their sizes. Holding each system's two pass counts fixed narrows this to 0 through 4. All 4 possible shared passes are observed. The 32 disagreements are the minimum possible under these constraints.

Only 2 of the 8 systems permit more than one overlap count. At the finer level of 64 groups within systems, only 2 groups permit a different overlap, both in the same system. These are arithmetic constraints on the archived counts. They do not establish agreement in new systems or validate either criterion. See [the derivation](SOURCES.md#paired-outcome-bounds).

## Which summaries can the cumulative counts check?

Run `python -I check_grouped.py` to print separate lower and upper limits for five descriptive statistics per series. These limits use only the existing cumulative counts. To compare a local transcription with the counts, run `python -I check_grouped.py --summaries path/to/your.csv`. The transcription stays on your machine. Keep it outside the public checkout. The first line must be

```csv
cohort,N,passes_at_10,mean,sd_pop,q1,median,q3
```

Provide one row per series with the exact cohort name in [the count table](aggregate/figure3_counts.csv). Use integers for both counts and retain the printed decimal places for the other fields. The program checks both counts exactly. For each summary it checks whether the interval extending half a unit in the last printed place on either side intersects the possible range. This conservative check includes ties. A compatible value may differ from the original. The test does not establish that the five values are jointly attainable.

The calculation assumes nonnegative values, a common cohort at every cutoff and a last count equal to the cohort size. Consecutive differences give bin frequencies. Closed endpoints give conservative limits for bins with an open lower boundary. Componentwise lower and upper endpoints bound the mean and linearly interpolated quartiles at zero-based ranks (N − 1)p.

For population SD the program first works with variance, using divisor N. The minimum is the least mean squared distance from a common center to the intervals. Between consecutive interval endpoints the center minimizing this loss is the mean of the endpoints onto which it projects from outside. If all intervals share a point, the minimum is zero. Variance is convex in the observations, so a maximum occurs at some combination of endpoints. For each possible sum, the program retains only the largest sum of squares. Comparisons use exact fractions and squared SD limits. The displayed limits are rounded.

Run `python -I test_grouped.py` for small artificial examples, including exhaustive endpoint checks, malformed rows and decimal rounding tests.

## Table 3A group summaries

Run `python -I check_table3a.py` to print the five rows. Run `python -I test_table3a.py` for arithmetic tests and checks on altered copies. The new input is [a separate summary table](summaries/table3a.csv). This command checks the original eleven inputs and the new table. The earlier commands still use their original inputs.

T3A-01 through T3A-05 refer to Table 3A in printed order. These row labels are unrelated to system labels elsewhere in the repository. Row 3 is a subset of row 2. Adding all five sizes would count some records twice. Each row contains at least 36 observations. Only aggregate quantities are included.

The source values were recorded to at most three decimal places. Let x be a score multiplied by 1,000, n the group size, S the sum of x and Q the sum of the individual squared values of x. The count column uses x at least 700. Before aggregation, each included record had to match an entry in the corresponding historical group list. Two extra control entries outside the first list were excluded. Repeated identifiers or missing entries within a list would have stopped the check.

- Mean = S / (1,000 n).
- Population standard deviation = sqrt(nQ − S²) / (1,000 n).
- The stored group median is scaled by 2,000 to retain half steps for even group sizes. Dividing it by 2,000 recovers the reported median. Its order statistics cannot be independently verified from these totals.
- The event count and denominator are transcribed group aggregates. The check also compares the sizes in rows 2 and 3 with the archived subset accounting and checks the additive totals of their difference.

The script uses exact integer sums, high precision decimal arithmetic and half-up rounding at the display step. It checks the released summary against a fixed fingerprint. The totals support arithmetic checks only. They cannot establish individual measurements, the source group assignments or independence. Group maxima and the small control groups in Table 3B are omitted.

## Scope of review

The code was prepared with assistance from OpenAI Codex. The checks operate on supplied aggregates. Repeating them is a check on the reported summaries, not an independent replication of the underlying study. Private source file fingerprints, personal details, record identifiers and individual inputs are omitted.
