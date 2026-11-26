from pathlib import Path
f=Path('experiments/slider_smooth_prior_em/stop001_2026-11-26/tests/test_schedule.py')
s=f.read_text().replace('for _ in range(3)','for _ in range(2)').replace('for it in range(3) for i in orders[it]','for it in range(2) for i in orders[it]')
a=s.index('    def test_no_final_updates_and_freeze_is_idempotent(');b=s.index('    def test_forbid_early_pass_and_short_partial_group(',a)
s=s[:a]+'''    def test_end_prior_export_is_idempotent_and_later_workers_forbidden(self):
        state=self.consume(self.state,self.done((0,1)))
        learned=s.freeze(self.root,state,self.tissues,self.orders)
        before=(self.a/'STATE.json').read_bytes()
        self.assertEqual(s.freeze(self.root,state,self.tissues,self.orders),learned)
        self.assertEqual(s.selected_update(state,{},self.orders),[])
        with self.assertRaises(RuntimeError):s.commit(self.root,state,[self.receipt(2,1)],self.tissues,self.orders)
        self.assertEqual((self.a/'STATE.json').read_bytes(),before)
        self.assertEqual(b.digest(self.root/'learned_priors_after_001.csv'),learned['prior_sha256'])
        for it in (2,3):
            with self.assertRaisesRegex(RuntimeError,'stops after iteration 001'):
                s.bind(self.root,r.task(it,1),self.m,self.tissues)
            with patch.object(b,'resolve',return_value=None):
                with self.assertRaises(RuntimeError):s.submit(self.root,self.cfg,'forbidden','worker',it,[1],1)
        self.assertFalse((self.root/'iteration_002').exists())

'''+s[b:]
s=s.replace("'w_test','worker',2", "'w_test','worker',1").replace("'w_retry','worker',2", "'w_retry','worker',1")
s=s.replace("self.assertEqual(r.old.csvrows(self.root/'iteration_002/prior_history.csv')[0]['prior_role'],'fixed_final')",
            "self.assertFalse((self.root/'iteration_002/prior_history.csv').exists())")
s=s.replace('done[r.task(1,1)]=self.receipt(1,1)', '''done[r.task(1,1)]=dict(self.receipt(1,1),gene='G1',result_sha256='preserved',
            fit_controls=dict(mode='capped100',max_iter=100,tol=.001),audit=[dict(tissue='A',status='ok')])
        r.atomic(r.binding_path(self.root,r.task(1,1)),dict(prior_version=0,prior_sha256='preserved_prior'))''')
s=s.replace('[(1,[2,3]),(2,[1,2,3])]', '[(1,[2,3])]')
s=s.replace("b.read(self.root/'DONE.json')['genes']", "b.read(self.root/'DONE.json')['genes_per_iteration']")
s=s.replace("iteration_002/final_results_manifest.csv", "iteration_001/completed_results_manifest.csv")
s=s.replace("self.root/'final_priors.csv'", "self.root/'learned_priors_after_001.csv'")
s=s.replace("s.area(self.root)/'FROZEN_PRIOR.json'", "s.area(self.root)/'END_PRIOR.json'")
s=s.replace("        self.assertEqual(b.read(self.a/'STATE.json')['scientific']['stage'],1)",
'''        self.assertEqual(b.read(self.a/'STATE.json')['scientific']['stage'],1)
        self.assertEqual(b.read(self.root/'DONE.json')['stopped_after_iteration'],1)
        self.assertFalse(b.read(self.root/'DONE.json')['common_prior_refit'])
        self.assertFalse((self.root/'iteration_002').exists())
        before=len(submissions)
        with patch.object(r,'reconcile',return_value=[]),patch.object(b,'queue',return_value=[]),patch.object(b,'lock',unlocked),patch.object(s,'submit',side_effect=AssertionError('must not restart')):
            s.launch(self.root,cfg)
        self.assertEqual(before,len(submissions))''')
f.write_text(s)
