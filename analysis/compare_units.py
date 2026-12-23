"""Independent reporting-unit audit. Python 3.10+, stdlib. No candidate or model data required."""
from pathlib import Path
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F
from statistics import mean
from math import comb, prod
import csv, json
D=Path(__file__).resolve().parent
archive=json.loads((D/'archive_counts.json').read_text('utf8'))
shared=archive['common']
missing=archive['comparison_only']
assert len(shared)==3 and len(missing)==7
assert {r[0][0]for r in shared}=={16} and {r[1][0]for r in shared}=={4}
def save(name,rows):
    with (D/name).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def pct(q):return round(100*float(q),8)
def prob(n,y,k):
    return 1-F(comb(n-y,k),comb(n,k))
def enumerate_coverage(probs):
    masses={0:F(1)}
    for q in probs:
        z=Counter()
        for k,m in masses.items():
            z[k+1]+=q*m
            z[k]+=(1-q)*m
        masses=dict(z)
    assert sum(masses.values())==1
    return [masses.get(i,F(0))for i in range(4)]
def check_domain(hist,record,mult):
    assert sum(hist)==8 and hist[1]+2*hist[2]==record
    return [int(j>0)for j,n in enumerate(hist)for _ in range(n)]if mult else [1]*record+[0]*(16-record)
reports={}
stdrows=[]
distrows=[]
support=[]
for j,key in enumerate(archive['unit_order'][1:],1):
    study=[F(s[j],s[0])for s,r,h in shared]
    base=[F(r[j],r[0])for s,r,h in shared]
    rest=[F(r[j],r[0])for r in missing]
    a=sum(s[j]for s,r,h in shared)
    b=sum(r[j]for s,r,h in shared)
    c=sum(r[j]for r in missing)
    assert (a,b,c)==[(2,2,50),(41,7,75)][j-1]
    diffs=[t-r for t,r in zip(study,base)]
    loo=[mean(diffs[:i]+diffs[i+1:])for i in range(3)]
    macro=mean(base+rest)
    micro=F(b+c,104)
    # Partial identification of equal-system contrast with the seven missing cells unrestricted.
    low=sum(study)/10-macro
    high=low+F(7,10)
    cut=-low*F(10,7)
    assert min(low,high)<0<max(low,high)
    for group,ct,n,mr in [('T_shared',a,48,mean(study)),('C_shared',b,12,mean(base)),
                           ('C_only',c,92,mean(rest)),('C_full',b+c,104,macro)]:
        stdrows.append(dict(outcome=key,group=group,events=ct,records=n,record_pct=pct(F(ct,n)),equal_system_pct=pct(mr)))
    report={'unmatched_record_difference_pp':pct(mean(study)-micro),'shared_difference_pp':pct(mean(diffs)),
        'loo_pp':sorted(map(pct,loo)),'shared_signs':[sum(x<0 for x in diffs),diffs.count(0),sum(x>0 for x in diffs)],
        'bound_pp':[pct(low),pct(high)],'unobserved_mean_tie_pct':pct(cut),
        'comparison_all_micro_pct':pct(micro),'comparison_all_macro_pct':pct(macro),
        'at_least_one_study_systems':sum(t>0 for t in study),'at_least_one_comparison_systems':sum(t>0 for t in base)}
    for units in ['records','blocks']:
        block=units=='blocks'
        n,k=(8,2)if block else (16,4)
        flags=[check_domain(h[j-1],s[j],block)for s,r,h in shared]
        rates=[prob(n,sum(x),k) for x in flags]
        # Check every within-system subset against the hypergeometric complement.
        assert all(F(sum(any(z)for z in combinations(x,k)),comb(n,k))==q for x,q in zip(flags,rates))
        dist=enumerate_coverage(rates)
        denominator=comb(n,k)**3
        expected=sum(i*q for i,q in enumerate(dist))
        assert expected==sum(rates)
        report[units]=dict(expected_covered=float(expected),probabilities=[float(x)for x in dist],n_subsets=denominator)
        for i,m in enumerate(dist):
            ct=m*denominator
            assert ct.denominator==1
            distrows.append(dict(outcome=key,sampling_unit=units,n_systems_any=i,ways=int(ct),all_ways=denominator,probability=float(m)))
    support.append(dict(outcome=key,observed=3,unobserved=7,reference_macro_pct=pct(macro),
           T_min_pct=pct(sum(study)/10),T_max_pct=pct((sum(study)+7)/10),lower_diff_pp=pct(low),upper_diff_pp=pct(high)))
    reports[key]=report
(D/'estimands.json').write_text(json.dumps(reports,sort_keys=True,indent=2)+'\n',encoding='utf8')
save('rates.csv',stdrows)
save('system_bounds.csv',support)
save('record_opportunities.csv',distrows)
for k,q in reports.items():
    print(k,q)
