"""Read-only sample of completed fit controls and true convergence flags."""
import json
from pathlib import Path
import random
from collections import Counter

root=Path('/project2/mstephens/wdenault/susie_mix/results_slide_prior_smooth_em_2026-11-19')
for it in range(4):
    folder=root/('iteration_%03d'%it)/'completed'
    files=sorted(folder.glob('gene_*.json'))
    sample=random.Random(1).sample(files,min(200,len(files)))
    budgets=Counter();status=Counter();niters=[]
    for path in sample:
        receipt=json.loads(path.read_text())
        budgets[receipt.get('fit_controls',{}).get('mode','original_strict')]+=1
        for z in receipt.get('audit',[]):
            status[z['status']]+=1
            if z['status'] in ('ok','iteration_cap'):niters.append(int(z['niter']))
    print('Pass %03d: %d completed genes; sample of %d'%(it,len(files),len(sample)))
    print('  Sample gene budgets:',dict(budgets))
    print('  Sample tissue statuses:',dict(status))
    if niters:
        niters.sort()
        print('  Sample inner iterations: median=%d; p90=%d; max=%d'%(
            niters[round(.5*(len(niters)-1))],niters[round(.9*(len(niters)-1))],max(niters)))
