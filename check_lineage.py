"""Review the manuscript's accounting of repeated records using anonymous group totals."""
import csv,json,sys,io
import runpy
from pathlib import Path
here=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Assertions are required.")
runpy.run_path(str(here / "check_inputs.py"))["check_or_exit"]()
def readcsv(p):
    with (here/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(name):
    return json.loads((here/name).read_text(encoding='utf-8-sig'))
x=load('aggregate/lineage.json')
local=load('aggregate/local_review.json')
assert all(x[k]==v for k,v in local['independent_local_recount'].items())
assert x['n_scored']==x['n_monomer']==384 and x['n_selected_monomer']==48
assert x['outside_prior_pool']==0
first=x['early'];second=x['later'];overlap=x['common_early']
extra=x['newly_evaluated'];first_only=x['early_only']
assert x['previous_records_for_additional']==extra[0]==24
assert sum(x['common_groups'].values())==overlap[0]==x['missing_in_second']
def plus(a,b):return [i+j for i,j in zip(a,b)]
assert first==plus(overlap,first_only) and second==plus(overlap,extra)
union=plus(first,extra)
assert union==local['collapsed_union']==plus(first_only,second)
assert union[0]==x['distinct_record_keys']==x['distinct_inputs']==56
f3={r['cohort']:[int(r['N']),int(r['passes'])] for r in readcsv('aggregate/figure3_counts.csv') if r['cutoff_A']=='10'}
s2=readcsv('aggregate/table_s2.csv')
field=lambda name:sum(int(r[name]) for r in s2)
assert [field('group1'),field('group1_pass')]==f3['Monomer screen']
assert first==[field('group1')+field('group2'),field('total_pass')]==[32,7]
assert second==f3['Selected backbone']==[36,18]
shared,=[r for r in s2 if (int(r['group1']),int(r['group2']))==(x['common_groups']['filtered'],x['common_groups']['random'])]
assert overlap==[int(shared['group1'])+int(shared['group2']),int(shared['total_pass'])]==[12,5]
assert extra==[24,13] and first_only==[20,2]
buf=io.StringIO(newline='')
w=csv.writer(buf,lineterminator='\n')
w.writerow(['set','records','global_pass','interpretation'])
for label,values,note in [('First only',first_only,'exclusive'),('Reused',overlap,'exclusive'),('Second only',extra,'exclusive; previously scored inputs'),('First set',first,'includes reused'),('Second set',second,'includes reused'),('Union',union,'deduplicated counts only; not an experimental group')]:
    w.writerow([label,*values,note])
content=buf.getvalue()
if '--export' in sys.argv:
    f=here/'recalculated';f.mkdir(exist_ok=True)
    (f/'cohort_lineage.csv').write_bytes(content.encode('utf-8'))
assert (here/'expected/cohort_lineage.csv').read_text(encoding='utf-8')==content
print(content,end='')
print('Aggregate linkage checks passed. Record identities and original scores cannot be rechecked from totals.')
