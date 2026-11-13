"""Durable full-cohort SQUAREM (method 3) with variational-bound safeguard.

No minibatches, CS filtering, or rho updates are used in these experiments.
All state transitions are pure; each evaluated map is committed atomically.
"""
import copy, math

def initial_weights(wide, thyroid):
    if not wide:return [-1+i/8 for i in range(17)],list(thyroid)
    grid=[-1.5+i/8 for i in range(25)]
    return grid,[.25/9 if abs(d)>=.5 else .5/7 for d in grid]

def proposal(p,p1,p2,stepmax,alpha=None):
    r=[b-a for a,b in zip(p,p1)];v=[c-2*b+a for a,b,c in zip(p,p1,p2)]
    vv=sum(x*x for x in v)
    a=min(stepmax,max(1.,alpha if alpha is not None else
                     (math.sqrt(sum(x*x for x in r)/vv) if vv else 1.)))
    while True:
        q=[x+2*a*y+a*a*z for x,y,z in zip(p,r,v)]
        if min(q)>=0 and all(math.isfinite(z) for z in q) and abs(sum(q)-1)<1e-8:
            return [z/sum(q) for z in q],a
        a=1+(a-1)/2
        if a-1<1e-8:return list(p2),1.

def initialize(arms):
    return dict(version=1,stage=0,turn=0,current=None,history=[],evaluations=[],
      arms=[dict(a,initial_weights=list(a['weights']),phase='e0',warm='',cycle=0,evaluations=0,stable=0,
                 stepmax=4.,status='running',bound=None) for a in arms])

def request(state,config):
    if state['current']:return state['current']
    live=[i for i,a in enumerate(state['arms']) if a['status']=='running']
    if not live:return None
    i=next((i for i in live if i>=state['turn']),live[0]);a=state['arms'][i]
    phase=a['phase']
    if phase=='e0' and (a['evaluations']>=config['max_evaluations'] or a['cycle']>=config['max_cycles']):
        phase='final'
    weights=a['weights'] if phase in ('e0','final') else a['p1'] if phase=='e1' else a['candidate']
    warm=a['warm'] if phase in ('e0','final') else a['eval0'] if phase=='e1' else a['eval1']
    return dict(stage=state['stage']+1,arm=i,phase=phase,kind='fit',name=a['name'],
      tissue=a['tissue'],grid=a['grid'],weights=weights,warm=warm,genes=a['genes'])

def advance(state,ev,result,path,config):
    s=copy.deepcopy(state);a=s['arms'][ev['arm']]
    if ev['stage']!=s['stage']+1:raise ValueError('Out-of-order map commit')
    p=list(result['weights']);n=len(ev['genes']);tol=1e-8*max(1,n)
    if len(p)!=len(ev['weights']) or any(x<0 or not math.isfinite(x) for x in p) or abs(sum(p)-1)>1e-8:
        raise ValueError('Invalid EM probability update')
    if not all(math.isfinite(result[k]) for k in ('elbo','post_m_bound','q_gain')):
        raise ValueError('Non-finite objective')
    if result['q_gain'] < -tol:raise ValueError('EM M-step decreased the variational bound')
    if ev['phase'] in ('e0','final') and a['bound'] is not None and result['elbo']<a['bound']-tol:
        raise ValueError('Warm-start refit decreased its previous bound; retain checkpoint and inspect fit accuracy')
    if ev['phase']=='e1' and result['elbo']<a['bound1']-tol:
        raise ValueError('Second EM refit decreased its warm-start bound')
    a['evaluations']+=1
    s['evaluations'].append(dict(stage=ev['stage'],arm=a['name'],phase=ev['phase'],
      input=ev['weights'],output=p,elbo=result['elbo'],post_m_bound=result['post_m_bound'],
      q_gain=result['q_gain'],genes=n,free_mass=result['free_mass'],path=path,
      max_mapping_change=max(abs(x-y) for x,y in zip(p,ev['weights'])),
      wall_seconds=result.get('wall_seconds','')))
    def accept(weights,warm,bound,method,alpha=1.):
        a['cycle']+=1;a['weights']=list(weights);a['warm']=warm;a['bound']=bound;a['phase']='e0'
        s['history'].append(dict(arm=a['name'],study=a.get('study','test'),tissue=a['tissue'],cycle=a['cycle'],
          stage=ev['stage'],method=method,alpha=alpha,evaluations=a['evaluations'],
          weights=list(weights),grid=a['grid'],bound=bound,genes=n))
        for key in ('p1','p2','eval0','eval1','bound1','bound2','candidate','alpha','trials'):
            a.pop(key,None)
        s['turn']=(ev['arm']+1)%len(s['arms'])
    if ev['phase']=='final':
        a['status']='evaluation_limit';a['warm']=path;a['bound']=result['elbo']
        s['turn']=(ev['arm']+1)%len(s['arms'])
    elif ev['phase']=='e0':
        residual=max(abs(x-y) for x,y in zip(p,ev['weights']))
        stable=residual<=config['weight_tol'] and abs(result['q_gain'])/max(1,n)<=config['bound_tol_per_gene']
        a['stable']=a['stable']+1 if stable else 0
        a['residual']=residual
        if a['stable']>=2:
            a['status']='converged';a['warm']=path;a['bound']=result['elbo']
            s['turn']=(ev['arm']+1)%len(s['arms'])
        else:
            a.update(p1=p,eval0=path,bound1=result['post_m_bound'],phase='e1')
            s['turn']=ev['arm']
    elif ev['phase']=='e1':
        a.update(p2=p,eval1=path,bound2=result['post_m_bound'])
        q,alpha=proposal(a['weights'],a['p1'],p,a['stepmax'])
        if alpha<=1.000001:
            a['stepmax']=min(32.,a['stepmax']*2)
            accept(p,path,result['post_m_bound'],'two_EM_steps')
        else:
            a.update(candidate=q,alpha=alpha,trials=0,phase='trial');s['turn']=ev['arm']
    elif ev['phase']=='trial':
        # Exact M-step improvement for this fitted q provides the objective
        # at the stabilized proposal without another whole-cohort fit.
        if result['post_m_bound']>=a['bound2']-tol:
            alpha=a['alpha'];a['stepmax']=min(32.,max(a['stepmax'],alpha*2))
            accept(p,path,result['post_m_bound'],'SQUAREM',alpha)
        else:
            a['trials']+=1;a['stepmax']=max(1.,a['alpha']/2)
            q,alpha=proposal(a['weights'],a['p1'],a['p2'],32.,1+(a['alpha']-1)/2)
            if a['trials']>=3 or alpha<=1.000001:
                accept(a['p2'],a['eval1'],a['bound2'],'EM_fallback')
            else:a.update(candidate=q,alpha=alpha)
    else:raise ValueError('Unknown phase')
    s['stage']=ev['stage'];s['current']=None
    return s

def protected_results(state):
    out=set()
    for a in state['arms']:
        for k in ('warm','eval0','eval1'):
            if a.get(k):out.add(a[k])
    if state.get('current'):out.add(state['current']['directory'])
    return out
