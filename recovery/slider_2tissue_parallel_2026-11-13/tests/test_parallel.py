import copy,json,random,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE/'runtime'))
import parallel_arms as pa,batch_experiment as ex,minibatch as mb,run
from test_batch import CFG,arms,result

class ParallelTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        self.cfg=dict(CFG,id='fixture',workers=298,scheduler='parallel_independent_arms_v1')
        self.s=pa.upgrade_state(ex.initialize(arms(),self.cfg))
        mb.atomic(self.root/'config.json',self.cfg)
    def tearDown(self):self.tmp.cleanup()
    def reserve(self):
        self.s=pa.reserve(self.s,self.cfg,self.root);mb.atomic(self.root/'state.json',self.s)
        return pa.current_evaluations(self.s)
    def test_out_of_order_commit_and_no_duplicate_evaluation(self):
        evs=self.reserve();before=copy.deepcopy(self.s)
        e=evs[3];self.s=pa.advance(self.s,e,result(e),self.cfg)
        self.assertEqual(self.s['arms'][:3],before['arms'][:3])
        self.assertEqual(len(self.s['currents']),3)
        with self.assertRaisesRegex(RuntimeError,'already committed'):pa.advance(self.s,e,result(e),self.cfg)
        self.s=pa.advance(self.s,evs[0],result(evs[0]),self.cfg)
        self.assertEqual(self.s['stage'],4)
        self.reserve();self.assertEqual(self.s['next_stage'],7)
        self.assertEqual(len({e['stage'] for e in pa.current_evaluations(self.s)}),4)
        self.assertEqual(self.s['currents']['1'],evs[1])
        self.assertEqual(self.s['currents']['0']['phase'],'e1')
    def test_invalid_input_cannot_commit_even_if_state_registered_it(self):
        e=self.reserve()[0];e['weights']=[.1,.6,.3]
        with self.assertRaisesRegex(RuntimeError,'Frozen arm'):pa.advance(self.s,e,result(e),self.cfg)
    def test_serial_and_interleaved_have_identical_scientific_trajectories(self):
        serial=ex.initialize(arms(),self.cfg)
        while True:
            e=ex.request(serial,self.cfg)
            if e is None:break
            serial=ex.advance(serial,e,result(e),'serial_'+str(e['stage']),self.cfg)
        rng=random.Random(9)
        for _ in range(200):
            evs=self.reserve()
            if not evs:break
            e=rng.choice(evs)
            self.s=pa.advance(self.s,e,result(e),self.cfg)
            self.s=json.loads(json.dumps(self.s)) # resume at every map
        else:self.fail('Nontermination')
        for a,b in zip(serial['arms'],self.s['arms']):
            for k in ('weights','initial_weights','phase','cycle','evaluations','status','pass_number','batch','update','batch_plan','full_map_residual'):
                self.assertEqual(a[k],b[k],k)
            h1=[{k:v for k,v in h.items() if k!='stage'} for h in serial['history'] if h['arm']==a['name']]
            h2=[{k:v for k,v in h.items() if k!='stage'} for h in self.s['history'] if h['arm']==a['name']]
            self.assertEqual(h1,h2)
        self.assertEqual(len(self.s['history']),24)
    def test_water_fill_and_global_cap(self):
        self.assertEqual(pa.allocation([(1,0,296),(2,0,299),(3,0,296),(4,0,299)],298),{1:75,2:75,3:74,4:74})
        shares=pa.allocation([(1,6,0),(2,0,296),(3,0,299),(4,0,299)],292)
        self.assertEqual(shares[1],0);self.assertEqual(sum(shares.values()),292)
        self.assertEqual(sum(pa.allocation([(1,0,2),(2,0,3)],298).values()),5)
    def test_capacity_reserves_successor_with_external_jobs_and_lag(self):
        rows=[dict(name=mb.names(self.cfg)[0])]+[dict(name='other_worker') for _ in range(10)]
        with mock.patch.object(mb,'submission_budget',return_value=300):
            self.assertEqual(pa.capacity(rows,self.cfg),288)
            rows.append(dict(name=mb.names(self.cfg)[0]))
            self.assertEqual(pa.capacity(rows,self.cfg),288)
            rows.extend(dict(name=mb.names(self.cfg)[1]) for _ in range(288))
            self.assertEqual(pa.capacity(rows,self.cfg),0)
    def register(self,e,job):
        d=Path(e['directory']);td=self.root/'tasks'/('task_'+job)
        task=dict(stage=e['stage'],stage_dir=str(d),genes=e['genes'],directory=str(td))
        mb.atomic(td/'submission.json',dict(job=job,task=task));mb.atomic(d/'task_index.json',[str(td)])
        return task
    def test_other_arms_workers_recognized_unknown_arrays_rejected(self):
        evs=self.reserve();rows=[]
        for j,e in enumerate(evs,10):
            self.register(e,str(j));rows.append(dict(name=mb.names(self.cfg)[1],array=str(j),job=str(j)+'_1'))
        e=evs[0];active,attempts,n=run.active_assignments(self.root,Path(e['directory']),rows,e['stage'])
        self.assertEqual(active,{e['genes'][0]});self.assertEqual(n,4)
        self.assertEqual(attempts,{g:1 for g in e['genes']})
        with self.assertRaisesRegex(RuntimeError,'Unregistered'):
            run.active_assignments(self.root,Path(e['directory']),rows+[dict(name=mb.names(self.cfg)[1],array='999',job='999_1')],e['stage'])
    def test_acknowledged_submissions_reserve_slots_during_visibility_delay(self):
        e=self.reserve()[0];task=self.register(e,'10')
        rows=pa.acknowledged_rows([], [('10',task)], self.cfg)
        self.assertEqual(len(rows),len(e['genes']))
        self.assertEqual(pa.acknowledged_rows(rows,[('10',task)],self.cfg),rows)
    def test_cleanup_protects_every_current_and_warm_source(self):
        evs=self.reserve()
        for e in evs:
            d=Path(e['directory']);(d/'results').mkdir(parents=True)
            (d/'results/T.rds').write_bytes(b'fit');mb.atomic(d/'aggregate.json',{})
        run.cleanup(self.root,self.s)
        self.assertTrue(all((Path(e['directory'])/'results/T.rds').exists() for e in evs))
    def test_submission_round_respects_cap_even_if_queue_is_stale(self):
        aa=arms()
        for a in aa:a['genes']=list(map(str,range(900)))
        self.s=pa.upgrade_state(ex.initialize(aa,self.cfg))
        mb.atomic(self.root/'state.json',self.s)
        controllers=[dict(job='1',array='1',name=mb.names(self.cfg)[0]),dict(job='2',array='2',name=mb.names(self.cfg)[0])]
        submitted=[]
        def prep(root,e):
            d=Path(e['directory']);d.mkdir(parents=True,exist_ok=True);(d/'input.rds').write_bytes(b'input');return d
        def submit(root,kind,rows,task):
            self.assertLessEqual(len(rows)+len(task['genes']),300)
            jid=str(10+len(submitted));submitted.append(task)
            mb.atomic(Path(task['directory'])/'submission.json',dict(job=jid,task=task));return jid
        with mock.patch.object(run,'prepare_input',side_effect=prep),mock.patch.object(mb,'queue',return_value=controllers),mock.patch.object(mb,'safe_window',return_value=True),mock.patch.object(mb,'submission_budget',return_value=300),mock.patch.object(mb,'submit',side_effect=submit):
            pa.step(self.root,self.s,self.cfg,run)
        self.assertEqual(len(submitted),4)
        self.assertEqual(sum(len(t['genes']) for t in submitted),298)
        self.assertEqual(sorted(len(t['genes']) for t in submitted),[74,74,75,75])
        self.assertEqual(len({t['stage'] for t in submitted}),4)
    def test_scheduler_drives_all_arms_to_final_refits_with_restarts(self):
        cfg=dict(self.cfg,passes=1,batches=2)
        mb.atomic(self.root/'config.json',cfg)
        state=pa.upgrade_state(ex.initialize(arms(),cfg));mb.atomic(self.root/'state.json',state)
        controllers=[dict(job='1',array='1',name=mb.names(cfg)[0]),dict(job='2',array='2',name=mb.names(cfg)[0])]
        live={};counter=[10];rng=random.Random(5)
        def queue():
            return controllers+[dict(job=j+'_'+str(i),array=j,name=mb.names(cfg)[1]) for j,t in live.items() for i in range(1,len(t['genes'])+1)]
        def prep(root,e):
            d=Path(e['directory']);d.mkdir(parents=True,exist_ok=True)
            mb.atomic(d/'input.json',e)
            if not (d/'input.rds').exists():(d/'input.rds').write_bytes(json.dumps(e).encode())
            return d
        def submit(root,kind,rows,task):
            jid=str(counter[0]);counter[0]+=1;live[jid]=task
            self.assertLessEqual(len(rows)+len(task['genes']),300)
            mb.atomic(Path(task['directory'])/'submission.json',dict(job=jid,task=task));return jid
        def collect(root,mode,d):
            self.assertEqual(mode,'collect');e=mb.read(d/'input.json')
            self.assertTrue(all(run.check_receipt(root,d,g) for g in e['genes']))
            mb.atomic(d/'aggregate.json',result(e))
            mb.writecsv(d/'audit.csv',[dict(gene=g,fit_reused='FALSE') for g in e['genes']])
        with mock.patch.object(run,'prepare_input',side_effect=prep),mock.patch.object(run,'rrun',side_effect=collect),mock.patch.object(mb,'queue',side_effect=queue),mock.patch.object(mb,'safe_window',return_value=True),mock.patch.object(mb,'submission_budget',return_value=300),mock.patch.object(mb,'submit',side_effect=submit):
            for _ in range(150):
                pa.step(self.root,mb.read(self.root/'state.json'),cfg,run)
                if (self.root/'COMPLETE.json').exists():break
                self.assertTrue(live,'Stopped with no successor work')
                j=rng.choice(sorted(live));task=live.pop(j);d=Path(task['stage_dir'])
                for g in task['genes']:
                    mb.atomic(d/'receipts'/(g+'.json'),dict(gene=g,input_sha256=mb.sha(d/'input.rds'),files={},seconds=1))
            else:self.fail('Pipeline failed to finish')
        state=mb.read(self.root/'state.json')
        self.assertFalse(live);self.assertFalse(state['currents'])
        self.assertEqual(len(state['history']),8)
        self.assertTrue(all(a['status']=='pass_limit' and a['update']==3 for a in state['arms']))

if __name__=='__main__':unittest.main()
