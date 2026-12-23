"""Independent audit of all reported contrasts. Python standard library, no project access needed."""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
from math import comb, prod
import csv,json
D=Path(__file__).resolve().parent
src=json.loads((D/'archive_counts.json').read_text(encoding='utf8'))
actual=json.loads((D/'estimands.json').read_text('utf8'))
def csvfile(k):
    with (D/k).open(encoding='utf8')as f:return list(csv.DictReader(f))
rates=csvfile('rates.csv')
dists=csvfile('record_opportunities.csv')
bounds=csvfile('system_bounds.csv')
def eq(a,b):assert abs(float(a)-float(b))<1e-7,(a,b)
def pairs(table,i):return [y[i]/y[0] for y in table]
for i,key in enumerate(['one_sided','overlap'],1):
    result=actual[key]
    a=[x[0] for x in src['common']]
    b=[x[1] for x in src['common']]
    c=src['comparison_only']
    assert (len(a),len(b),len(c))==(3,3,7)
    for code,panel in [('T_shared',a),('C_shared',b),('C_only',c),('C_full',b+c)]:
        row,=[r for r in rates if r['outcome']==key and r['group']==code]
        total=sum(r[0]for r in panel)
        hits=sum(r[i]for r in panel)
        assert [int(row[k])for k in ('records','events')]==[total,hits]
        eq(100*hits/total,row['record_pct'])
        eq(sum(pairs(panel,i))*100/len(panel),row['equal_system_pct'])
    da=sum(x[i] for x in a)
    db=sum(x[i]for x in b)
    independent=[100*((da-x[i])/32-(db-y[i])/8)for x,y in zip(a,b)]
    for u,v in zip(sorted(independent),result['loo_pp']):eq(u,v)
    eq((da/48-db/12)*100,result['shared_difference_pp'])
    # Linear envelope is attained at a vertex of the 7-dimensional unit cube.
    reference=sum(pairs(b+c,i))/10
    corners=[100*((sum(pairs(a,i))+sum(point))/10-reference)for point in product([0,1],repeat=7)]
    bound,=[r for r in bounds if r['outcome']==key]
    for x,num,z in zip(('lower_diff_pp','upper_diff_pp'),(min(corners),max(corners)),result['bound_pp']):
        eq(num,z);eq(num,bound[x])
    eq(max(corners)-min(corners),70)
    for unit in ('records','blocks'):
        # Derive counts by direct enumeration per group. Use products of
        # multiplicities, independently of the probability recursion.
        raw=[]
        for j,row in enumerate(src['common']):
            if unit=='records':flags=[1]*a[j][i]+[0]*(16-a[j][i]);draw=4
            else:
                h=row[2][i-1]
                flags=[v for v,n in enumerate(h) for _ in range(n)];draw=2
            assert sum(flags)==a[j][i]
            raw.append(Counter(int(sum(t)>0)for t in combinations(flags,draw)))
        cnt=Counter()
        for bitset in product([0,1],repeat=3):
            cnt[sum(bitset)]+=prod(x[v] for x,v in zip(raw,bitset))
        rows=[r for r in dists if r['outcome']==key and r['sampling_unit']==unit]
        assert len(rows)==4
        assert sum(cnt.values())==result[unit]['n_subsets']
        eq(sum(k*n for k,n in cnt.items())/sum(cnt.values()),result[unit]['expected_covered'])
        for r in rows:
            j=int(r['n_systems_any'])
            assert cnt[j]==int(r['ways']) and sum(cnt.values())==int(r['all_ways'])
            eq(cnt[j]/sum(cnt.values()),r['probability'])
            eq(r['probability'],result[unit]['probabilities'][j])
    print(key,'verified | 3 omissions, 128 extreme allocations, both sampling units')
print('All aggregate checks passed.')
