"""TriDiff manuscript checks from aggregate tables only. Requires Python 3.10+."""
import runpy
from pathlib import Path
from fractions import Fraction as Q
from math import comb
from collections import Counter
from decimal import Decimal as Dec, ROUND_HALF_UP
import csv, json, re, subprocess, sys, tempfile, shutil
here=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Do not disable Python assertions.")
runpy.run_path(str(here / "check_inputs.py"))["check_or_exit"]()
read=lambda f:f.read_text(encoding='utf-8-sig')
load=lambda f:json.loads(read(f))
def data(f):
    with f.open(encoding='utf-8-sig',newline='')as t:return list(csv.DictReader(t))
def write(f,rows):
    with f.open('w',encoding='utf8',newline='')as t:
        w=csv.DictWriter(t,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def audit(where):
    inputs=here/'aggregate'
    reports={}
    with tempfile.TemporaryDirectory() as scratch:
        scratch=Path(scratch)
        for task,needed,outputs in [
          ('S1',['archive_counts.json','compare_units.py','verify_stats.py'],['rates.csv','system_bounds.csv','record_opportunities.csv','estimands.json']),
          ('S2',['systems.json','manifest_counts.json','reproduce.py'],['by_system.csv','coverage.csv','resampling.csv','omissions.csv','system_distribution.csv'])]:
            folder=scratch/task;folder.mkdir()
            for item in needed:
                src=(here/'analysis'if item.endswith('.py')else inputs)/item
                shutil.copyfile(src,folder/item)
            for item in needed:
                if item.endswith('.py'):subprocess.run([sys.executable,'-I',item],cwd=folder,check=True,capture_output=True)
            for f in outputs:shutil.copyfile(folder/f,where/f)
            reports[task]=len(outputs)
    m=load(inputs/'membership.json')
    shared=load(inputs/'archive_counts.json')
    systems=load(inputs/'systems.json')
    g=m['groups']
    assert sum(x['systems']for x in g.values())==11
    assert sum(g[key]['systems']for key in ('shared','survey_and_comparator_only'))==7
    assert g['shared']['systems']==3 and g['comparator_only_outside_survey']['systems']==3
    assert g['survey_only']['systems']==1
    assert m['old_survey']=={'reachable':8}
    assert m['survey']=={'reachable':3,'surface-only':4,'infeasible':1}
    assert sum((Counter(x['survey']) for x in g.values()),Counter())==Counter(m['survey'])
    assert g['comparator_only_outside_survey']['survey']=={}
    for name,values in g.items():
        if name!='comparator_only_outside_survey':assert sum(values['survey'].values())==values['systems']
    assert g['survey_only']['archive']['n']==0
    assert not any(g[k]['study']['n'] for k in g if k!='shared')
    assert set(g['shared']['study']['record_counts'])=={16} and set(g['shared']['archive']['record_counts'])=={4}
    assert sum(sum(x['survey'].values())for x in g.values())==sum(m['survey'].values())==8
    assert sum(x['systems']for x in g.values()if x['archive']['n'])==10
    assert sum(x['systems']for x in g.values()if x['study']['n'])==3
    rows=[]
    for k,lbl in [('shared','Both methods'),('survey_and_comparator_only','Surveyed, unshared'),('comparator_only_outside_survey','Outside survey'),('survey_only','No archived trajectories')]:
        x=g[k]
        for arm,description in [('archive','Local comparison'),('study','TriDiff')]:
            b=x[arm]
            if not b['n'] and (arm=='study'or k!='survey_only'):continue
            assert sum(b['record_counts'])==b['n']
            if b['n']:assert len(b['record_counts'])==x['systems']
            n,o,v,u=(b[s] for s in ['n','one_sided','overlap','both'])
            assert 0<=u<=min(o,v) and o+v-u<=n
            if k=='shared':assert o==u==2
            rows.append(dict(group=lbl,source=description,systems=x['systems'],n=n,one_sided=o if n else '',overlap=v if n else '',both=u if n else '',either=o+v-u if n else ''))
    write(where/'cohort_counts.csv',rows)
    def total(seq):return list(map(sum,zip(*seq)))
    agg=lambda x:[x['n'],x['one_sided'],x['overlap']]
    assert total(x[0]for x in shared['common'])==agg(g['shared']['study'])==[48,2,41]
    assert total(x[1]for x in shared['common'])==agg(g['shared']['archive'])==[12,2,7]
    assert total(agg(g[k]['archive'])for k in ['survey_and_comparator_only','comparator_only_outside_survey'])==total(shared['comparison_only'])==[92,50,75]
    assert total(agg(v['archive'])for v in g.values())==[104,52,82]
    reports['survey_coverage']=[8,10,7,3]
    # The four disjoint endpoint counts by regime and globally.
    endpoints=data(inputs/'endpoint_counts.csv')
    bysystem=data(where/'by_system.csv')
    for row in endpoints:
        chosen=[x for x in bysystem if row['regime'] in (x['regime'],'All')]
        for s in ['N','both','global_only','local_only','neither']:
            assert int(row[s])==sum(int(x[s.lower()])for x in chosen)
    reports['Table_S1_counts_verified']=len(endpoints)*5
    # Fixed margins, conditional randomisation in seven anonymous blocks.
    mix=data(inputs/'table_s2.csv')
    dist=Counter({0:1}); expected=Q(0)
    assert len(mix)==7
    for z in mix:
        m,n,y=(int(z[k]) for k in ('group1','group2','total_pass'))
        expected+=Q(m*y,m+n)
        nxt=Counter()
        for v,f in dist.items():
            for a in range(max(0,m-(m+n-y)),min(y,m)+1):
                nxt[a+v]+=f*comb(y,a)*comb(m+n-y,m-a)
        dist=nxt
    obs=sum(int(z['group1_pass'])for z in mix)
    ref=sum(int(z['group2_pass'])for z in mix)
    assert all(int(z['group1_pass'])+int(z['group2_pass'])==int(z['total_pass']) for z in mix)
    assert all(sum(int(z[k])for z in mix)==16 for k in ('group1','group2'))
    total_alloc=sum(dist.values());tail=sum(v for k,v in dist.items() if abs(k-expected)>=abs(obs-expected))
    assert (obs,ref,total_alloc,tail,expected)==(6,1,29700,17850,Q(31,6))
    reports['Table_S2']={'observed_gap_pp':100*(obs-ref)/16,'conditional_gap_pp':float((2*expected-7)*100/16),'allocations':total_alloc,'tail':tail,'tail_area':tail/total_alloc}
    write(where/'conditional_check.csv',[dict(group1_pass=k,group2_pass=7-k,allocations=v,tail=int(abs(k-expected)>=abs(obs-expected)))for k,v in sorted(dist.items())])
    # Check all chart points, independently of the v15 layout and legend.
    fig=data(inputs/'figure3_counts.csv')
    curves=load(inputs/'figure3_coordinates.json')
    assert len(fig)==70 and len(curves)==7
    for name,pts in curves.items():
        records=[y for y in fig if y['cohort']==name]
        assert len(pts)==len(records)==10
        assert [int(i['passes']) for i in records]==sorted(int(i['passes']) for i in records)
        for z,(x,y) in zip(records,pts):
            assert int(z['cutoff_A'])==int(x)
            assert (100*Dec(z['passes'])/Dec(z['N'])).quantize(Dec('0.000001'),rounding=ROUND_HALF_UP)==Dec(y)
    reports['Figure_3_coordinates_checked']=len(fig)
    control=data(inputs/'note_s1_counts.csv')
    assert len(control)==5 and all(2*int(x['n_structures'])==int(x['n_directions'])==116 for x in control)
    assert all(0<=int(x['zero_observed'])<=int(x['zero_recall'])<=116 for x in control)
    assert [int(x['displacement_A'])for x in control]==[0,5,10,15,20]
    for key in ['zero_recall','zero_observed']:
        series=[int(x[key])for x in control]
        assert sorted(series)==series and series[0]==0
    assert all(int(x['n_global_pass'])==116 for x in control)
    assert int(control[-1]['zero_recall'])==116 and int(control[-1]['zero_observed'])==105
    reports['Note_S1_aggregate_rows_checked']=len(control)
    assert len(list(where.glob('*.csv')))==10
    for f in sorted(where.glob('*.csv')):
        expected_csv=here/'expected'/f.name
        assert data(f)==data(expected_csv),f.name
    assert load(here/'expected/estimands.json')==load(where/'estimands.json')
    return reports
with tempfile.TemporaryDirectory() as tmp:
    folder=Path(tmp)
    reports=audit(folder)
    print(json.dumps(reports,indent=2))
    if '--export' in sys.argv:
        out=here/'recalculated';out.mkdir(exist_ok=True)
        for f in folder.iterdir():shutil.copyfile(f,out/f.name)
        (out/'summary.json').write_text(json.dumps(reports,indent=2)+'\n',encoding='utf8')
    print("Aggregate reproduction passed.")
