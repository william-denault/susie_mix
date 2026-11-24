"""Pure planning, posterior-count updates and validation for four online passes."""
import csv
import hashlib
import json
import math
from pathlib import Path
import random

COLS = ['w_%02d' % i for i in range(1,18)]
GRID = [-1+i/8 for i in range(17)]

def object_hash(value):
    return hashlib.sha256((json.dumps(value,sort_keys=True,indent=2)+'\n').encode()).hexdigest()

def valid_matrix(x,rows,probabilities=False):
    if len(x)!=rows or any(len(row)!=17 for row in x):raise RuntimeError('Wrong tissue/grid dimensions')
    for row in x:
        if any(not isinstance(v,(float,int)) or not math.isfinite(v) or v<0 for v in row):
            raise RuntimeError('Invalid nonnegative matrix')
        if probabilities and abs(math.fsum(row)-1)>1e-10:raise RuntimeError('Prior does not sum to one')
    return x

def read_priors(path):
    with Path(path).open(newline='') as f:rows=list(csv.DictReader(f))
    tissues=[r['tissue'] for r in rows]
    if not tissues or len(tissues)!=len(set(tissues)):raise RuntimeError('Invalid tissue prior rows')
    weights=[[float(r[c]) for c in COLS] for r in rows]
    return tissues,valid_matrix(weights,len(tissues),True)

def make_plan(indices,passes=4,batch_size=300,seed=20261119):
    if len(indices)!=len(set(indices)) or not indices or passes<1 or batch_size<1:raise ValueError('Invalid cohort/plan')
    groups=(len(indices)+batch_size-1)//batch_size;small,large=divmod(len(indices),groups)
    plan=[]
    for iteration in range(passes):
        shuffled=list(indices);random.Random(seed+iteration).shuffle(shuffled);pos=0
        for batch in range(1,groups+1):
            size=small+(batch<=large);selected=shuffled[pos:pos+size];pos+=size
            plan.append(dict(stage=len(plan)+1,iteration=iteration,batch=batch,indices=selected))
    return plan

def update(state,counts,n,rho):
    prior=state['priors'];nt=len(prior)
    valid_matrix(prior,nt,True);valid_matrix(counts,nt)
    if n<1 or not 0<rho<=1:raise ValueError('Invalid online update')
    if state['S'] is None:
        # Same first-batch count-scale initialization as the previous online EM.
        old=[[p*math.fsum(c)/n for p in row] for row,c in zip(prior,counts)]
    else:old=valid_matrix(state['S'],nt)
    S=[[(1-rho)*a+rho*b/n for a,b in zip(row,c)] for row,c in zip(old,counts)]
    weights=[([x/math.fsum(row) for x in row] if math.fsum(row)>0 else list(previous))
             for row,previous in zip(S,prior)]
    valid_matrix(weights,nt,True)
    return dict(state,stage=state['stage']+1,S=S,priors=weights)

def sum_counts(receipts,nt):
    for r in receipts:valid_matrix(r['counts'],nt)
    return [[math.fsum(r['counts'][t][j] for r in receipts) for j in range(17)] for t in range(nt)]

def stage_dir(root,row):
    return Path(root)/('iteration_%03d'%row['iteration'])/'batches'/('batch_%03d'%row['batch'])

def gene_file(root,row,index):
    return Path(root)/('iteration_%03d'%row['iteration'])/'results'/('gene_%06d.rds'%index)

def receipt_file(root,row,index):
    return Path(root)/('iteration_%03d'%row['iteration'])/'completed'/('gene_%06d.json'%index)

def validate_counts_csv(rows,index,stage,tissues,config_hash):
    if [r['tissue'] for r in rows]!=tissues:raise RuntimeError('Wrong count tissue order')
    if any(int(r['index'])!=index or int(r['stage'])!=stage or r['config_sha256']!=config_hash for r in rows):
        raise RuntimeError('Foreign count receipt')
    counts=[[float(r[c]) for c in COLS] for r in rows];valid_matrix(counts,len(tissues))
    for r,c in zip(rows,counts):
        if abs(math.fsum(c)-float(r['free_mass']))>1e-7:raise RuntimeError('Posterior count mass differs')
        if r['status']=='ok':
            if r['converged'] not in ('TRUE','True') or int(r['niter'])<1 or not math.isfinite(float(r['elbo'])):
                raise RuntimeError('Unconverged/nonfinite fit cannot be committed')
        elif r['status'] not in ('too_few_samples','zero_phenotype_variance','no_snps_after_global_qc',
                                 'no_snps_after_tissue_qc','expression_missing','annotation_missing','ambiguous_recovery_annotation'):
            # Cache-specific unavailable statuses are not silently accepted as model successes.
            raise RuntimeError('Unexpected gene/tissue status: '+r['status'])
        elif math.fsum(c)!=0:raise RuntimeError('QC skip contributed counts')
    hashes={r['result_md5'] for r in rows}
    if len(hashes)!=1:raise RuntimeError('Inconsistent result hashes')
    audit=[{k:v for k,v in r.items() if k not in COLS+['result_md5','config_sha256']} for r in rows]
    return counts,audit,next(iter(hashes))
