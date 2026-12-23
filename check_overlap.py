"""Descriptive paired-outcome bounds using published anonymous counts only.

Run python -I check_overlap.py [--export] with Python 3.10 or newer.
Each level fixes two marginal counts in each group. No independence,
exchangeability or random assignment is assumed.
"""
import argparse
import csv
import json
from collections import defaultdict
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIELDS = ('both', 'global_only', 'local_only', 'neither')
LEVELS = ('pooled', 'regime', 'system', 'block')


def read_csv(relative):
    with (ROOT / relative).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def totals(rows):
    return tuple(map(sum, zip(*rows, strict=True)))


def interval(row):
    """Bound the intersection and disagreement in one table with fixed margins."""
    if len(row) != 4 or any(type(x) is not int or x < 0 for x in row):
        raise ValueError('Four nonnegative integer cell counts required')
    both, only_g, only_l, neither = row
    n = sum(row)
    g, l = both + only_g, both + only_l
    lo, hi = max(0, g + l - n), min(g, l)
    return (lo, hi, abs(g - l), g + l - 2 * lo)


def grouped(blocks, depth):
    parts = defaultdict(list)
    for key, row in blocks.items():
        parts[key[:depth]].append(row)
    return {key: totals(rows) for key, rows in parts.items()}


def summarize(blocks):
    common, g_only, l_only, _ = totals(blocks.values())
    out = []
    for depth, name in enumerate(LEVELS):
        cells = grouped(blocks, depth)
        ranges = [interval(row) for row in cells.values()]
        lo, hi, dmin, dmax = totals(ranges)
        mobile = sum(a < b for a, b, _, _ in ranges)
        assert lo <= common <= hi and dmin <= g_only + l_only <= dmax
        # Count the smaller exclusive cell in each group for an independent identity.
        excess = 2 * sum(min(r[1], r[2]) for r in cells.values())
        assert excess == g_only + l_only - dmin == 2 * (hi - common)
        assert dmax - dmin == 2 * (hi - lo)
        out.append(dict(grouping=name, groups=len(cells), variable_overlap=mobile,
                        both_min=lo, both_observed=common, both_max=hi,
                        discordant_min=dmin, discordant_observed=g_only+l_only,
                        discordant_max=dmax, discordant_above_min=excess))
    return out


def verify():
    if not __debug__:
        raise SystemExit('Run without -O')
    runpy.run_path(str(ROOT / "check_inputs.py"))["check_or_exit"]()
    raw = json.loads((ROOT / 'aggregate/systems.json').read_text(encoding='utf-8-sig'))
    assert tuple(raw['columns']) == FIELDS
    blocks = {}
    for system in raw['systems']:
        label, sid = system['regime'], system['system']
        assert label in ('S1', 'S2', 'S3') and len(system['blocks']) == 8
        for i, row in enumerate(system['blocks']):
            key = (label, sid, i)
            assert key not in blocks
            interval(row)
            assert sum(row) == (2 if label == 'S1' else 4)
            blocks[key] = row
    assert len(blocks) == 64
    assert totals(blocks.values()) == (4, 4, 28, 172)
    # Check the independent margins in Table S1 and the Figure S2 reference file.
    table = read_csv('aggregate/endpoint_counts.csv')
    assert len(table) == 4
    for i, tag in enumerate(('I', 'II', 'III', 'All')):
        source = table[i]
        group = (f'S{i+1}',) if i < 3 else ()
        cells = grouped(blocks, len(group))[group]
        assert source['regime'] == tag and int(source['N']) == sum(cells)
        assert cells == tuple(int(source[f]) for f in FIELDS)
    by_system = grouped(blocks, 2)
    fig = read_csv('expected/by_system.csv')
    assert len(by_system) == len(fig) == 8
    for key, source in zip(sorted(by_system), fig, strict=True):
        assert by_system[key] == tuple(int(source[f]) for f in FIELDS)
        assert sum(by_system[key]) == int(source['n'])
    variable = {k for k, v in blocks.items() if interval(v)[0] < interval(v)[1]}
    assert len(variable) == 2 and len({k[:2] for k in variable}) == 1
    assert sum(sum(blocks[k]) for k in variable) == 8
    assert sum(v[0] for k, v in blocks.items() if k not in variable) == 1
    assert sum(interval(v)[1] for v in by_system.values()) == 4
    # A calculation on totals alone should not silently force nesting.
    assert interval((1, 1, 1, 1)) == (0, 2, 0, 4)
    assert interval((1, 1, 0, 0)) == (1, 1, 1, 1)
    assert interval((0, 0, 0, 4)) == (0, 0, 0, 0)
    rows = summarize(blocks)
    expected = read_csv('expected/overlap_bounds.csv')
    assert [{k: str(v) for k, v in row.items()} for row in rows] == expected
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export', action='store_true')
    args = parser.parse_args()
    result = verify()
    for row in result:
        print('{grouping:8s}  variable {variable_overlap}/{groups}  '
              'possible overlap {both_min}..{both_max}  '
              'possible disagreements {discordant_min}..{discordant_max} by 2'.format(**row))
    if args.export:
        destination = ROOT / 'recalculated'
        destination.mkdir(exist_ok=True)
        with (destination / 'overlap_bounds.csv').open('w', encoding='utf-8', newline='') as fp:
            writer = csv.DictWriter(fp, fieldnames=list(result[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(result)
    print('Aggregate overlap checks passed.')
