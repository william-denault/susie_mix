"""Batch-local safeguarded SQUAREM on the prior-weight EM map.

Each arm starts the diminishing schedule at its first unstarted batch update.
Batch and rho stay fixed across e0/e1/trial/backtracking. No full-data monotonicity or
stochastic convergence guarantee is asserted.
"""
import copy, math, random
from experiment import proposal as full_proposal


def partition(genes, groups, seed):
    if groups < 1 or len(genes) < groups or len(set(genes)) != len(genes):
        raise ValueError('Invalid frozen gene cohort/batch count')
    genes = list(genes)
    random.Random(seed).shuffle(genes)
    return [genes[i::groups] for i in range(groups)]


def schedule_rho(config, update):
    if update < 1:
        raise ValueError('Damping step must be positive')
    return config['rho0'] * (config['rho_offset'] /
           (config['rho_offset'] + update - 1)) ** config['rho_decay']


def damping_step(config, arm):
    starts = config.get('damping_start_updates')
    if starts is None:
        return arm['update']
    if arm['name'] not in starts:
        raise ValueError('Missing frozen damping boundary for '+arm['name'])
    return max(0, arm['update'] - starts[arm['name']] + 1)


def arm_rho(config, arm):
    step = damping_step(config, arm)
    return schedule_rho(config, step) if step else 1.


def initialize(arms, config):
    out = dict(minibatch_version=1, stage=0, turn=0, current=None,
               history=[], evaluations=[], arms=[])
    for i, arm in enumerate(arms):
        a = copy.deepcopy(arm)
        a.update(initial_weights=list(a['weights']), phase='e0', warm='',
                 warm_by_gene={}, cycle=0, evaluations=0, status='running',
                 pass_number=1, batch=1, update=1, seed=config['batch_seed']+i*100000,
                 batch_plan=partition(a['genes'],config['batches'],config['batch_seed']+i*100000+1))
        out['arms'].append(a)
    return out


def request(state, config):
    if state.get('current'):
        return state['current']
    live = [i for i,a in enumerate(state['arms']) if a['status']=='running']
    if not live:
        return None
    i = next((i for i in live if i >= state['turn']), live[0])
    a = state['arms'][i]
    phase = 'final' if a['pass_number'] > config['passes'] else a['phase']
    genes = list(a['genes'] if phase=='final' else a['batch_plan'][a['batch']-1])
    weights = a['weights'] if phase in ('e0','final') else a['p1'] if phase=='e1' else a['candidate']
    warm = '' if phase in ('e0','final') else a['eval0'] if phase=='e1' else a['eval1']
    warm_paths = {g:a['warm_by_gene'][g] for g in genes if g in a['warm_by_gene']} if not warm else {}
    return dict(stage=state['stage']+1, arm=i, name=a['name'], kind='fit',
                tissue=a['tissue'], grid=list(a['grid']), weights=list(weights),
                genes=genes, phase=phase, warm=warm, warm_paths=warm_paths,
                iteration=a['pass_number'] if phase!='final' else config['passes'],
                batch=a['batch'] if phase!='final' else 0, update=a['update'],
                rho=arm_rho(config,a) if phase!='final' else 1.,
                damping_step=damping_step(config,a) if phase!='final' else 0,
                method='minibatch_SQUAREM' if phase!='final' else 'final_full_refit')


def advance(state, ev, result, path, config):
    s = copy.deepcopy(state)
    a = s['arms'][ev['arm']]
    if ev['stage'] != s['stage']+1:
        raise ValueError('Out-of-order map commit')
    if ev['phase']!='final' and (ev['genes'] != a['batch_plan'][a['batch']-1] or
       ev['batch'] != a['batch'] or ev['iteration'] != a['pass_number'] or
       ev['rho'] != arm_rho(config,a)):
        raise ValueError('Batch/rho changed within a SQUAREM update')
    step = damping_step(config,a) if ev['phase']!='final' else 0
    if ev.get('damping_step',step) != step:
        raise ValueError('Frozen damping step changed')
    p = list(result['weights'])
    n = len(ev['genes']); tol = 1e-8*max(1,n)
    if len(p)!=len(ev['weights']) or any(not math.isfinite(x) or x<0 for x in p) or abs(sum(p)-1)>1e-8:
        raise ValueError('Invalid batch map output')
    if result.get('genes') != n or result.get('rho') != ev['rho']:
        raise ValueError('Aggregate cohort/rho mismatch')
    if not all(math.isfinite(result[k]) for k in ('elbo','post_m_bound','q_gain')) or result['q_gain'] < -tol:
        raise ValueError('Invalid batch variational bound')
    if ev['phase']=='e1' and result['elbo'] < a['bound1']-tol:
        raise ValueError('Same-batch warm refit decreased its previous bound')
    a['evaluations'] += 1
    s['evaluations'].append(dict(stage=ev['stage'], arm=a['name'], phase=ev['phase'],
        iteration=ev['iteration'], batch=ev['batch'], update=ev['update'], rho=ev['rho'], damping_step=step,
        input=ev['weights'], output=p, elbo=result['elbo'], post_m_bound=result['post_m_bound'],
        q_gain=result['q_gain'], genes=n, free_mass=result['free_mass'], path=path,
        max_mapping_change=max(abs(x-y) for x,y in zip(p,ev['weights'])),
        max_undamped_mapping_change=max(abs(x-y)/ev['rho'] for x,y in zip(p,ev['weights'])),
        wall_seconds=result.get('wall_seconds','')))

    def accept(weights, fitted, bound, method, alpha=1.):
        a['weights'] = list(weights)
        for g in ev['genes']:
            a['warm_by_gene'][g] = fitted
        a['cycle'] += 1
        s['history'].append(dict(arm=a['name'],study=a['study'],tissue=a['tissue'],
            cycle=a['cycle'],stage=ev['stage'],iteration=a['pass_number'],batch=a['batch'],
            update=a['update'],rho=ev['rho'],damping_step=step,method=method,alpha=alpha,
            evaluations=a['evaluations'],weights=list(weights),grid=a['grid'],bound=bound,genes=n))
        a['update'] += 1
        a['batch'] += 1
        if a['batch'] > config['batches']:
            a['batch'] = 1
            a['pass_number'] += 1
            if a['pass_number'] <= config['passes']:
                a['batch_plan'] = partition(a['genes'],config['batches'],a['seed']+a['pass_number'])
        a['phase'] = 'e0'
        for key in ('p1','p2','eval0','eval1','bound1','bound2','candidate','alpha','trials'):
            a.pop(key,None)
        # Bounds belong to this batch only: never compare across different genes.
        s['turn'] = (ev['arm']+1) % len(s['arms'])

    if ev['phase']=='final':
        a.update(status='pass_limit',warm=path,final_bound=result['elbo'],
                 full_map_residual=max(abs(x-y) for x,y in zip(p,ev['weights'])),
                 final_full_q_gain=result['q_gain'])
        a['warm_by_gene'] = {g:path for g in a['genes']}
        s['turn'] = (ev['arm']+1) % len(s['arms'])
    elif ev['phase']=='e0':
        a.update(p1=p,eval0=path,bound1=result['post_m_bound'],phase='e1')
        s['turn'] = ev['arm']
    elif ev['phase']=='e1':
        a.update(p2=p,eval1=path,bound2=result['post_m_bound'])
        q,alpha = full_proposal(a['weights'],a['p1'],p,config['alpha_max'])
        if alpha <= 1.000001:
            accept(p,path,result['post_m_bound'],'minibatch_two_EM_steps')
        else:
            a.update(candidate=q,alpha=alpha,trials=0,phase='trial')
            s['turn'] = ev['arm']
    elif ev['phase']=='trial':
        if result['post_m_bound'] >= a['bound2']-tol:
            accept(p,path,result['post_m_bound'],'minibatch_SQUAREM',a['alpha'])
        else:
            a['trials'] += 1
            q,alpha = full_proposal(a['weights'],a['p1'],a['p2'],config['alpha_max'],1+(a['alpha']-1)/2)
            if a['trials'] >= config['max_trials'] or alpha <= 1.000001:
                accept(a['p2'],a['eval1'],a['bound2'],'minibatch_EM_fallback')
            else:
                a.update(candidate=q,alpha=alpha)
    else:
        raise ValueError('Unknown evaluation phase')
    s['stage'] = ev['stage']; s['current'] = None
    return s


def protected_results(state):
    out = set()
    for a in state['arms']:
        out.update(a.get('warm_by_gene',{}).values())
        for k in ('warm','eval0','eval1'):
            if a.get(k):out.add(a[k])
    current=list(state.get('currents',{}).values())
    if state.get('current'):current.append(state['current'])
    for e in current:
        out.add(e['directory'])
        out.update(e.get('warm_paths',{}).values())
        if e.get('warm'):out.add(e['warm'])
    return out
