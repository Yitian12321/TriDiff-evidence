"""Reproduce the descriptive sensitivity analysis from systems.json using Python 3.9+.
No raw structures, sequences, scoring programs or scientific Python packages are used."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial as fac, prod
from decimal import Decimal as D, ROUND_HALF_UP
import json,csv
root=Path(__file__).resolve().parent
read=lambda f:(root/f).read_text(encoding='utf-8-sig')
blocks=json.loads(read('systems.json'))
meta=json.loads(read('manifest_counts.json'))
assert len(blocks['systems'])==8
assert meta['n_metrics']==meta['n_manifest']==meta['n_distinct_input_references']==meta['n_unique_strings']==meta['cid_overlap']==208
assert (meta['n_label_path_conflicts'],meta['incomplete_fields'],sum(meta['misaligned_fields'].values()))==(0,0,0)
assert meta['matched_scenario_triples']==meta['n_backbone_metadata']==meta['num_paths']==64
assert meta['key4_hist']=={'1':208} and meta['key3_hist']=={'1':48,'2':80}
assert meta['group_size_hist']=={'2':24,'4':40}
assert blocks['columns']==['both','global_only','local_only','neither']
def write(name,rows):
    with (root/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def quantile(dic,num,den=40):
    n=sum(dic.values()); cum=0
    for x,m in sorted(dic.items()):
        cum+=m
        if cum*den>=n*num: return x
def pct(x,k=6):
    return str((D(100*x.numerator)/D(x.denominator)).quantize(D(1).scaleb(-k),rounding=ROUND_HALF_UP))
def smry(dic):
    return dict(draws=str(sum(dic.values())),nonpositive=str(sum(m for v,m in dic.items()if v<=0)),
        q025=str(quantile(dic,1)),q975=str(quantile(dic,39)))
def obs(h):
    return (sum(h),h[2]-h[1])
def acc(hs):
    return tuple(map(sum,zip(*hs)))
def pooled(hs):
    den,num=obs(acc(hs))
    return F(num,den)
def equal(hs):
    return sum(pooled([h])for h in hs)/len(hs)
def name(ix):
    return 'ABC'[int(areas[ix][-1])-1]+str(areas[:ix].count(areas[ix])+1)
def unit(hs,k):
    out={'unit':k,'n':len(hs)}
    for s,idx in [('both',[0]),('global',[0,1]),('local',[0,2]),('global_only',[1]),('local_only',[2]),('either_only',[1,2])]:
        out[s]=sum(any(h[j] for j in idx) for h in hs)
    return out
areas=[x['regime'] for x in blocks['systems']]
assert areas==['S1']*3+['S2']*2+['S3']*3
nested=[x['blocks'] for x in blocks['systems']]
assert all(len(hh)==8 and all(sum(h)==(2 if r=='S1'else 4) for h in hh) for r,hh in zip(areas,nested))
systems=[acc(v) for v in nested]
weights=[sum(h) for h in systems]
allrows=[h for hh in nested for h in hh]
rows=[row for j,count in enumerate(acc(systems))for row in [tuple(int(i==j)for i in range(4))]*count]
idxs=list(range(8))
reg=[tuple(i for i,t in enumerate(areas)if t==s)for s in ['S1','S2','S3']]
core=[{'system':name(i),'regime':'I'*int(areas[i][-1]),'n':sum(h),
       **dict(zip(blocks['columns'],h)),'difference_pp':pct(pooled([h])),
       'discordant_blocks':sum(x[1]+x[2]>0 for x in nested[i])}for i,h in enumerate(systems)]
write('by_system.csv',core)
hier=[unit(hs,nm)for hs,nm in [(rows,'record'),(allrows,'block'),(systems,'system')]]
write('coverage.csv',hier)
assert acc(systems)==(4,4,28,172) and not any(m[1]*m[2]for m in systems)
assert all(acc(systems[i]for i in ix)==w for ix,w in zip(reg,[(1,4,2,41),(0,0,1,63),(3,0,25,68)]))
# Exact empirical bootstrap. Enumerate unordered multisets of system indices and weight each by its multiplicity.
def multiset(index):
    for v in combinations_with_replacement(index,len(index)):
        yield v,fac(len(index))//prod(fac(x)for x in Counter(v).values())
def multi(pools):
    a,b=Counter(),Counter()
    for choice in product(*(multiset(pool)for pool in pools)):
        m=prod(k for _,k in choice)
        h=[systems[i] for ids,_ in choice for i in ids]
        a[pooled(h)]+=m;b[equal(h)]+=m
    assert sum(a.values())==sum(b.values())==prod(len(p)**len(p)for p in pools)
    return a,b
raw,macro=multi([idxs])
raw_fixed,macro_fixed=multi(reg)
for namekey,res in [('all_systems',macro),('regime_fixed',macro_fixed)]:
    check=smry(res)
    assert all(str(v)==check[k]for k,v in blocks['server_reference'][namekey].items())
# Counterfactual independence reference: exactly resample individual records, without changing the estimand.
# Convolution of a three-point distribution on {-1,0,+1}, all probabilities represented by integer weights.
def independent(records):
    d=Counter({0:1})
    marks=Counter(h[2]-h[1]for h in records)
    for _ in range(len(records)):
        nxt=Counter()
        for v,k in d.items():
            for a,m in marks.items():nxt[v+a]+=m*k
        d=nxt
    assert sum(d.values())==len(records)**len(records)
    return Counter({F(v,len(records)):m for v,m in d.items()})
row_ref=independent(rows)
def report(k,w,point,dist):
    lo,hi=quantile(dist,1),quantile(dist,39)
    return dict(resample=k,weight=w,delta_pp=pct(point),q025_pp=pct(lo),q975_pp=pct(hi),width_pp=pct(hi-lo),resamples=str(sum(dist.values())))
bench=[report(k,w,est(systems),dist)for k,w,est,dist in [
    ('iid_record_reference','records',pooled,row_ref),('whole_system','records',pooled,raw),
    ('regime_fixed','records',pooled,raw_fixed),('whole_system','systems',equal,macro),
    ('regime_fixed','systems',equal,macro_fixed)]]
write('resampling.csv',bench)
assert sum(x*m for x,m in raw_fixed.items())/sum(raw_fixed.values())==pooled(systems)
assert sum(x*m for x,m in macro.items())/sum(macro.values())==equal(systems)
# Descriptive deletions, not re-optimisation or choice of a subset.
deletions=[]
for title,ixs in [('single',list(combinations(idxs,1))),('pair',list(combinations(idxs,2))),('regime',reg)]:
    for ix in ixs:
        keep=[s for i,s in enumerate(systems) if i not in ix]
        h=acc(keep)
        deletions.append(dict(kind=title,removed='+'.join(name(i)for i in ix),N=sum(h),**dict(zip(blocks['columns'],h)),pooled_pp=pct(pooled(keep)),equal_systems_pp=pct(equal(keep))))
write('omissions.csv',deletions)
write('system_distribution.csv',[dict(weight=label,num=x.numerator,den=x.denominator,count=w)for label,dist in [('pooled',raw),('equal',macro),('pooled_fixed',raw_fixed),('equal_fixed',macro_fixed)]for x,w in sorted(dist.items())])
print('Coverage',hier)
for v in bench:print(v['resample'],v['weight'],*[v[k]for k in ['delta_pp','q025_pp','q975_pp','width_pp']])
for key in ['single','pair','regime']:
    sub=[d for d in deletions if d['kind']==key]
    print(key,len(sub),[(k,min(float(d[k])for d in sub),max(float(d[k])for d in sub),sum(float(d[k])<=0 for d in sub))for k in ['pooled_pp','equal_systems_pp']])
print('No III',deletions[-1])
print('ALL CHECKS PASSED')
