"""Freeze assignments before outcomes. Login-node planning uses the Python standard library."""
import csv, heapq, sys
from pathlib import Path
B=Path(__file__).resolve().parent

def select(mode):
    with (B/'frame.csv').open(encoding="utf-8-sig",newline='') as f:
        rows=[r for r in csv.DictReader(f) if int(r['a_n'])>0]
    assert len(rows)==22126 and len(set((r['gene'],r['tissue']) for r in rows))==len(rows)
    assert all(r['primary']==r['a_lead'] and r['primary'] for r in rows)
    for i,r in enumerate(rows):
        r['id']=str(i+1)
        r['gain']='TRUE' if int(r['s_n'])>int(r['a_n']) else 'FALSE'
        r['mode']=mode
    gains=[r for r in rows if r['gain']=='TRUE']
    assert len(gains)==469 and sum(r['a_n']=='1' for r in gains)==350
    if mode=='census':return rows
    if mode=='screen':return gains
    if mode!='pilot':raise ValueError(mode)
    special={('TSKS','Skin'),('CYP4F11','Thyroid'),('CYP4F11','Adrenal Gland')}
    picked=[r for r in rows if (r['gene'],r['tissue']) in special]
    assert len(picked)==3
    for a,s in [(1,0),(1,1),(1,2),(1,3),(2,2),(2,3)]:
        pool=[r for r in rows if int(r['a_n'])==a and int(r['s_n'])==s and r not in picked]
        pool.sort(key=lambda r:(int(r['n'])*int(r['p']),r['id']))
        picked.append(pool[len(pool)//2])
    return picked

def assign(mode):
    rows=select(mode)
    # Group related tissues where possible. Split expensive genes across tasks.
    blocks={}
    for r in rows:
        key=(r['gene'],r['tissue'] if mode=='pilot' or int(r['s_n'])>=2 else '')
        blocks.setdefault(key,[]).append(r)
    def weight(r):
        expense=15 if int(r['s_n'])>=2 else (1 if r['s_converged']=='FALSE' else .10)
        return .08+expense*int(r['p'])*int(r['n'])/1000000.
    n=min(len(blocks),dict(pilot=9,screen=126,census=900)[mode])
    tasks=[(0,j+1,[]) for j in range(n)]
    for group in sorted(blocks.values(),key=lambda group:-sum(map(weight,group))):
        total,j,t=heapq.heappop(tasks)
        t.extend(dict(r,task=str(j)) for r in group)
        heapq.heappush(tasks,(total+sum(map(weight,group)),j,t))
    return [t for _,j,t in sorted(tasks,key=lambda x:x[1])]

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:raise SystemExit("plan.py pilot|screen|census OUT")
    mode,out=sys.argv[1],Path(sys.argv[2])
    tasks=assign(mode)
    with (out/'tasks.tsv').open('x') as f,(out/'plan.csv').open('x',newline='') as g:
        w=csv.DictWriter(g,fieldnames=list(tasks[0][0]),lineterminator='\n')
        w.writeheader()
        for j,block in enumerate(tasks,1):
            f.write('%d\t%d\n'%(j,len(block)))
            w.writerows(block)
    print('%s: %d gene-tissues, %d tasks'%(mode,sum(map(len,tasks)),len(tasks)))
