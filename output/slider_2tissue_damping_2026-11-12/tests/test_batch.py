import copy, json, math, sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'runtime'))
import batch_experiment as ex

CFG=dict(passes=2,batches=3,batch_seed=12,rho0=.25,rho_offset=20,rho_decay=.6,alpha_max=5.,max_trials=3)

def arms():
    return [dict(name=t,study='A' if i<2 else 'B',tissue=t,grid=[-1.,0.,1.],
            weights=[.2,.5,.3],genes=['T','F','g3','g4','g5','g6','g7'])
            for i,t in enumerate(('Kidney_A','Blood','Kidney_B','Muscle'))]

def result(e,offset=0.):
    target=[.35,.4,.25];n=len(e['genes'])
    p=[(1-e['rho'])*x+e['rho']*y for x,y in zip(e['weights'],target)]
    obj=n*sum(c*math.log(x) for c,x in zip(target,e['weights']))+offset
    gain=n*sum(c*math.log(y/x) for c,x,y in zip(target,e['weights'],p))
    return dict(weights=p,rho=e['rho'],genes=n,elbo=obj,post_m_bound=obj+gain,q_gain=gain,free_mass=n)

class BatchTests(unittest.TestCase):
    def test_shipped_schedule_matches_the_example(self):
        cfg=json.loads((Path(__file__).resolve().parents[1]/'settings.json').read_text())
        self.assertEqual(cfg,dict(rho0=.25,rho_offset=20,rho_decay=.6))
        self.assertEqual(ex.schedule_rho(cfg,1),.25)
        self.assertAlmostEqual(ex.schedule_rho(cfg,61),.25*(20./80)**.6)
        self.assertGreater(ex.schedule_rho(cfg,61),ex.schedule_rho(cfg,62))
        self.assertGreater(ex.schedule_rho(cfg,365),ex.schedule_rho(cfg,366))

    def test_upgrade_boundary_and_schedule_survive_replay_and_pass_rollover(self):
        cfg=dict(CFG,damping_start_updates=dict(Kidney_A=2,Blood=1,Kidney_B=1,Muscle=1))
        s=ex.initialize(arms(),cfg);seen={}
        for i in range(160):
            e=ex.request(s,cfg)
            if e is None:break
            key=(e['name'],e['update'])
            if e['phase']!='final':
                expected_step=max(0,e['update']-cfg['damping_start_updates'][e['name']]+1)
                expected_rho=ex.schedule_rho(cfg,expected_step) if expected_step else 1.
                self.assertEqual(e['damping_step'],expected_step)
                self.assertEqual(e['rho'],expected_rho)
                if key in seen:self.assertEqual((e['genes'],e['rho']),seen[key])
                seen[key]=(e['genes'],e['rho'])
            s['current']=e
            self.assertEqual(ex.request(json.loads(json.dumps(s)),cfg),e)
            s=ex.advance(s,e,result(e),'eval_'+str(i),cfg)
        else:self.fail('Did not terminate')
        for a in s['arms']:
            self.assertEqual(a['status'],'pass_limit')
            self.assertEqual(a['update'],7)
        self.assertEqual(s['history'][0]['rho'],1.)
        own=[h for h in s['history'] if h['arm']=='Kidney_A']
        self.assertEqual([h['damping_step'] for h in own],[0,1,2,3,4,5])
        self.assertEqual(own[1]['rho'],.25)

    def test_undamped_stationary_batches_do_not_stop_the_run_early(self):
        cfg=dict(CFG,rho0=1.,rho_decay=0.)
        s=ex.initialize(arms()[:1],cfg)
        for i in range(30):
            e=ex.request(s,cfg)
            if e is None:break
            s=ex.advance(s,e,result(e),'eval_'+str(i),cfg)
        self.assertEqual(s['arms'][0]['update']-1,6)
        self.assertEqual(s['arms'][0]['status'],'pass_limit')
        self.assertTrue(all(h['rho']==1. for h in s['history']))

    def test_real_cohorts_61_balanced_and_complete(self):
        for n in (18026,18207,18201):
            genes=list(map(str,range(n)));b=ex.partition(genes,61,12)
            self.assertEqual(len(b),61)
            self.assertEqual(sorted(g for a in b for g in a),sorted(genes))
            self.assertLessEqual(max(map(len,b))-min(map(len,b)),1)
            self.assertLessEqual(max(map(len,b)),300)
            self.assertEqual(b,ex.partition(genes,61,12))
            self.assertNotEqual(b,ex.partition(genes,61,13))

    def test_fixed_batch_rho_replay_roundrobin_and_pass_coverage(self):
        s=ex.initialize(arms(),CFG);seen={};last=None
        for i in range(160):
            e=ex.request(s,CFG)
            if e is None:break
            e['directory']='eval_'+str(e['stage']);s['current']=e
            self.assertEqual(ex.request(copy.deepcopy(s),CFG),e)
            key=(e['name'],e['iteration'],e['batch'])
            if e['phase']!='final':
                if key not in seen:seen[key]=(e['genes'],e['rho'])
                self.assertEqual(seen[key],(e['genes'],e['rho']))
            # Deliberately unrelated objective levels across arms and batches.
            r=result(e,-1000*e['batch']-100*e['arm'])
            s=ex.advance(s,e,r,e['directory'],CFG)
        else:self.fail('Did not terminate')
        for a in s['arms']:
            self.assertEqual(a['status'],'pass_limit')
            self.assertEqual(a['update']-1,6)
            self.assertEqual(len(a['warm_by_gene']),len(a['genes']))
            for iteration in (1,2):
                genes=[g for b in range(1,4) for g in seen[(a['name'],iteration,b)][0]]
                self.assertEqual(sorted(genes),sorted(a['genes']))
        self.assertEqual(len(s['history']),24)
        self.assertEqual([h['arm'] for h in s['history'][:4]],[a['name'] for a in arms()])
        self.assertTrue(all(h['rho']==ex.schedule_rho(CFG,h['update']) for h in s['history']))

    def test_rejected_proposal_uses_saved_fallback(self):
        s=ex.initialize(arms()[:1],CFG)
        for phase in ('e0','e1'):
            e=ex.request(s,CFG);self.assertEqual(e['phase'],phase)
            s=ex.advance(s,e,result(e),'eval_'+phase,CFG)
        self.assertEqual(s['arms'][0]['phase'],'trial')
        fallback=s['arms'][0]['p2'][:]
        for i in range(3):
            e=ex.request(s,CFG);r=result(e,-10000)
            s=ex.advance(s,e,r,'rejected_'+str(i),CFG)
        a=s['arms'][0]
        self.assertEqual(a['weights'],fallback)
        self.assertTrue(all(v=='eval_e1' for v in a['warm_by_gene'].values()))
        self.assertEqual(s['history'][-1]['method'],'minibatch_EM_fallback')
        self.assertFalse(any('rejected' in p for p in ex.protected_results(s)))

    def test_wrong_batch_rho_and_foreign_aggregate_rejected(self):
        s=ex.initialize(arms(),CFG);e=ex.request(s,CFG)
        for name,value in (('rho',.9),('genes',['foreign']),('batch',2)):
            bad=dict(e);bad[name]=value
            with self.assertRaises(ValueError):ex.advance(s,bad,result(e),'path',CFG)
        r=result(e);r['rho']=1
        with self.assertRaises(ValueError):ex.advance(s,e,r,'path',CFG)

    def test_final_refit_keeps_prior_and_is_not_convergence(self):
        s=ex.initialize(arms()[:1],CFG);s['arms'][0]['pass_number']=3
        e=ex.request(s,CFG);before=e['weights'][:]
        self.assertEqual(e['phase'],'final');self.assertEqual(e['rho'],1)
        s=ex.advance(s,e,result(e),'final',CFG)
        self.assertEqual(s['arms'][0]['weights'],before)
        self.assertEqual(s['arms'][0]['status'],'pass_limit')
        self.assertGreater(s['arms'][0]['full_map_residual'],0)

    def test_bound_check_only_within_batch(self):
        s=ex.initialize(arms(),CFG);e=ex.request(s,CFG)
        s=ex.advance(s,e,result(e),'e0',CFG);e=ex.request(s,CFG)
        with self.assertRaises(ValueError):ex.advance(s,e,result(e,-1000),'bad',CFG)

if __name__=='__main__':unittest.main()
