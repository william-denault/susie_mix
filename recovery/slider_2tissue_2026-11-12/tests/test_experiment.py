import copy,importlib.util,json,math,sys,tempfile,unittest
from pathlib import Path
CODE=Path(__file__).resolve().parents[1]/'code';sys.path.insert(0,str(CODE))
import experiment as ex

CFG=dict(max_cycles=30,max_evaluations=120,weight_tol=1e-8,bound_tol_per_gene=1e-8)
def fixture():
    return ex.initialize([dict(name='Kidney',tissue='Kidney',grid=[-1.,0.,1.],
      weights=[.2,.3,.5],genes=['T','F'])])
def evaluate(weights):
    # Deterministic finite mixture EM: likelihood rows, no fitted nuisance parameters.
    L=[[1.,2.,.1],[.5,.2,1.],[1.2,1.,.3],[.2,1.1,.5]]
    counts=[0.]*3;ll=0
    for row in L:
        total=sum(x*y for x,y in zip(row,weights));ll+=math.log(total)
        for j in range(3):counts[j]+=row[j]*weights[j]/total
    out=[x/len(L) for x in counts]
    gain=sum(c*math.log(b/a) for c,a,b in zip(counts,weights,out) if c)
    return dict(weights=out,elbo=ll,post_m_bound=ll+gain,q_gain=gain,free_mass=sum(counts))

class Tests(unittest.TestCase):
    def test_wide_prior_exact_regions(self):
        grid,w=ex.initial_weights(True,None)
        self.assertEqual(len(grid),25);self.assertEqual(set(round(b-a,3) for a,b in zip(grid,grid[1:])),{.125})
        self.assertAlmostEqual(sum(w),1)
        self.assertAlmostEqual(sum(v for d,v in zip(grid,w) if d<=-.5),.25)
        self.assertAlmostEqual(sum(v for d,v in zip(grid,w) if abs(d)<.5),.5)
        self.assertAlmostEqual(sum(v for d,v in zip(grid,w) if d>=.5),.25)
    def test_thyroid_seed_not_replaced(self):
        w=[i/153 for i in range(1,18)];g,x=ex.initial_weights(False,w)
        self.assertEqual(w,x);self.assertEqual(len(g),17)
    def test_alpha_one_is_two_em_steps(self):
        p=[.2,.3,.5];p1=[.3,.3,.4];p2=[.35,.3,.35]
        q,a=ex.proposal(p,p1,p2,1)
        self.assertEqual(a,1);self.assertLess(max(abs(x-y) for x,y in zip(q,p2)),1e-15)
    def test_simplex_backtracking(self):
        q,a=ex.proposal([.49,.01,.5],[.48,.03,.49],[.4,.06,.54],32,32)
        self.assertTrue(min(q)>=0);self.assertAlmostEqual(sum(q),1)
    def test_full_transitions_monotone_and_converge(self):
        s=fixture();cfg=dict(CFG,max_cycles=100,max_evaluations=500)
        bounds=[]
        for i in range(600):
            ev=ex.request(s,cfg)
            if ev is None:break
            ev['directory']='eval_'+str(i);s['current']=ev
            s=ex.advance(s,ev,evaluate(ev['weights']),ev['directory'],cfg)
            if s['history']:bounds=[h['bound'] for h in s['history']]
            # Roundtrip the exact restart state at every possible boundary.
            s=json.loads(json.dumps(s))
        self.assertEqual(s['arms'][0]['status'],'converged')
        self.assertTrue(all(b>=a-1e-7 for a,b in zip(bounds,bounds[1:])))
        self.assertTrue(any(h['method']=='SQUAREM' for h in s['history']))
        final=s['evaluations'][-1]
        self.assertEqual(final['input'],s['arms'][0]['weights'])
    def test_limits_require_final_refit(self):
        s=fixture();cfg=dict(CFG,max_cycles=0)
        ev=ex.request(s,cfg);self.assertEqual(ev['phase'],'final')
        s=ex.advance(s,ev,evaluate(ev['weights']),'final',cfg)
        self.assertEqual(s['arms'][0]['status'],'evaluation_limit')
        self.assertEqual(s['arms'][0]['weights'],ev['weights'])
    def test_no_silent_negative_objective(self):
        s=fixture();ev=ex.request(s,CFG);r=evaluate(ev['weights']);r['q_gain']=-1
        with self.assertRaises(ValueError):ex.advance(s,ev,r,'x',CFG)
    def test_warm_start_bound_drop_rejected(self):
        s=fixture();s['arms'][0]['bound']=100
        ev=ex.request(s,CFG)
        with self.assertRaises(ValueError):ex.advance(s,ev,evaluate(ev['weights']),'x',CFG)
    def test_trial_rejection_falls_back_without_skipping(self):
        s=fixture()
        for i in range(2):
            ev=ex.request(s,CFG);s=ex.advance(s,ev,evaluate(ev['weights']),'eval'+str(i),CFG)
        self.assertEqual(s['arms'][0]['phase'],'trial')
        fallback=s['arms'][0]['p2'];warm=s['arms'][0]['eval1']
        for i in range(3):
            ev=ex.request(s,CFG);r=evaluate(ev['weights']);r.update(elbo=-1e6,post_m_bound=-1e6)
            s=ex.advance(s,ev,r,'rejected'+str(i),CFG)
            if s['arms'][0]['phase']=='e0':break
        self.assertEqual(s['arms'][0]['weights'],fallback)
        self.assertEqual(s['arms'][0]['warm'],warm)
        self.assertEqual(s['history'][-1]['method'],'EM_fallback')
    def test_cleanup_retains_rejected_trial_fallback(self):
        s=fixture();a=s['arms'][0];a.update(warm='a',eval0='b',eval1='c')
        s['current']=dict(directory='d')
        self.assertEqual(ex.protected_results(s),{'a','b','c','d'})
    def test_double_commit_rejected(self):
        s=fixture();ev=ex.request(s,CFG);r=evaluate(ev['weights'])
        s=ex.advance(s,ev,r,'a',CFG)
        with self.assertRaises(ValueError):ex.advance(s,ev,r,'a',CFG)
    def test_current_request_immutable(self):
        s=fixture();ev=ex.request(s,CFG);s['current']=ev
        self.assertEqual(ex.request(s,dict(CFG,max_cycles=0)),ev)

if __name__=='__main__':unittest.main()
