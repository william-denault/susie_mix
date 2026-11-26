from pathlib import Path
repo=Path.cwd();src=repo/'experiments/slider_smooth_prior_em/final002_2026-11-26'
f=src/'tests/test_schedule.py';s=f.read_text()
s=s.replace('self.orders=[list(range(1,351)) for _ in range(4)]','self.orders=[list(range(1,351)) for _ in range(3)]')
a=s.index('    def test_pass_boundary_flush_and_rho_switch(');b=s.index('    def test_no_final_updates_and_freeze_is_idempotent(',a)
s=s[:a]+'''    def test_preserve_old_updates_then_switch_rho_without_resetting_S(self):
        done=self.done((0,1))
        selected=sorted(done.values(),key=lambda z:(z['iteration'],z['index']))[:300]
        old=r.commit_completions(self.root,self.state,selected,self.tissues)
        path=self.a/'updates/update_000001.json';original=path.read_bytes()
        r.atomic(s.area(self.root)/'TRANSITION.json',dict(old_update_hashes=[b.digest(path)]))
        next_group=s.selected_update(old,done,self.orders)
        new=s.commit(self.root,old,next_group,self.tissues,self.orders)
        self.assertEqual(new['scientific'],r.update(old['scientific'],r.sum_counts(next_group,1),300,.3))
        final=self.consume(new,done)
        self.assertEqual(s.phase_for(final,self.orders),2)
        records=[b.read(f) for f in sorted((self.a/'updates').glob('*.json'))]
        self.assertEqual([x['rho'] for x in records],[.8,.3,.3])
        self.assertEqual([x['n_genes'] for x in records],[300,300,100])
        self.assertEqual(path.read_bytes(),original)
        self.assertEqual(s.recover(self.root,self.m,self.tissues,self.orders),final)

'''+s[b:]
s=s.replace('self.done((0,1,2))','self.done((0,1))')
s=s.replace('self.done((3,))','self.done((2,))').replace('self.receipt(3,1)','self.receipt(2,1)').replace('r.task(3,1)','r.task(2,1)')
# Tampering must now use .8, because NEW records use .3.
s=s.replace("c['rho']=.3;r.atomic(file,c)","c['rho']=.8;r.atomic(file,c)")
s=s.replace("patch.object(r,'reconcile',return_value=[]),patch.object(s,'launch'):",
            "patch.object(r,'reconcile',return_value=[]),patch.object(s,'verify_predecessor'),patch.object(s,'launch'):")
s=s.replace("{z['rho'] for z in history if z['iteration']=='2'}", "{z['rho'] for z in history if z['prior_role']=='updated'}")
s=s.replace('iteration_003/', 'iteration_002/')
s=s.replace('orders=[list(range(1,4)) for _ in range(4)]','orders=[list(range(1,4)) for _ in range(3)]')
s=s.replace('for it in range(4) for i in orders[it]', 'for it in range(3) for i in orders[it]')
s=s.replace('[(1,[2,3]),(2,[1,2,3]),(3,[1,2,3])]', '[(1,[2,3]),(2,[1,2,3])]')
s=s.replace("['scientific']['stage'],2)","['scientific']['stage'],1)")
f.write_text(s)
builder=repo/'experiments/slider_smooth_prior_em/build_finish_v2_bundle.py'
s=builder.read_text().replace('finish_v2_2026-11-24','final002_2026-11-26')
s=s.replace('slider_smooth_prior_em_finish_v2_midway3_2026-11-24','slider_smooth_prior_em_final002_midway3_2026-11-26')
s=s.replace('slider_smooth_prior_em_finish_v2_midway3_rcc_2026-11-24','slider_smooth_prior_em_final002_midway3_rcc_2026-11-26')
s=s.replace("(SRC/'inner100_SHA256SUMS').write_bytes((BASE/'SHA256SUMS').read_bytes())",
'''(SRC/'inner100_SHA256SUMS').write_bytes((BASE/'SHA256SUMS').read_bytes())
    (SRC/'finish_v2_SHA256SUMS').write_bytes((REPO/'output/slider_smooth_prior_em_finish_v2_midway3_2026-11-24/SHA256SUMS').read_bytes())''')
s=s.replace('using .8 through 001 and .3 for 002','preserving all old updates and using .3 for remaining 001 updates')
s=s.replace('iteration_003 fits use the frozen final iteration_002 prior','iteration_002 fits use the frozen final iteration_001 prior; iteration_003 is not run')
s=s.replace('(2026,11,24,0,0,0)','(2026,11,26,0,0,0)')
(repo/'experiments/slider_smooth_prior_em/build_final002_bundle.py').write_text(s)
print('Prepared new schedule tests and builder')
