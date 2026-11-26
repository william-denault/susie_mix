import copy
from unittest.mock import patch
import unittest
import test_schedule as fixture
s,r,b,p=fixture.s,fixture.r,fixture.b,fixture.p


class CancelTests(unittest.TestCase):
    setUp=fixture.Tests.setUp
    tearDown=fixture.Tests.tearDown

    def jobs(self):
        return [dict(kind='worker',job='10',iteration=1,indices=[1,2,3,4],
                     attempt=1,time=1.,name='first'),
                dict(kind='worker',job='20',iteration=1,indices=[2,3],
                     attempt=2,time=2.,name='retry')]

    def test_cancelled_jobs_resume_without_using_failure_retry(self):
        orders=[[1,2,3,4] for _ in range(3)];jobs=self.jobs();before=copy.deepcopy(jobs)
        done={r.task(0,i):{} for i in orders[0]}
        # Gene 1 cancelled at 24G: resume 24G. Gene 2 failed at 24G and
        # cancelled at 48G: resume 48G. Gene 3 failed at BOTH: remains failed.
        # Gene 4 completed its receipt despite cancellation: never rerun.
        done[r.task(1,4)]={}
        states={'10_0':'CANCELLED','10_1':'OUT_OF_MEMORY','10_2':'FAILED',
                '10_3':'CANCELLED','20_0':'CANCELLED','20_1':'FAILED'}
        seen={'10_1':0.,'20_1':0.}
        candidates,failed=s.candidate_work(self.root,orders,jobs,[],done,states,seen,1000.)
        self.assertEqual([x for x in candidates if x[0]==1],[(1,1,1),(1,2,2)])
        self.assertEqual(set(failed),{r.task(1,3)})
        self.assertEqual(jobs,before)
        self.assertIn('20_0',b.read(s.area(self.root)/'CANCELLED_TASKS.json'))

    def test_active_or_unknown_tasks_are_not_resubmitted(self):
        orders=[[1] for _ in range(3)]
        jobs=[dict(kind='worker',job='10',iteration=1,indices=[1],attempt=1,time=1.,name='worker')]
        done={r.task(0,1):{}}
        for rows,states in [([],{}),([dict(job='10_0',state='COMPLETING')],{'10_0':'CANCELLED'})]:
            candidates,failed=s.candidate_work(self.root,orders,jobs,rows,done,states,{},1000.)
            self.assertEqual(candidates,[]);self.assertEqual(failed,{})

    def test_inherit_completed_quarantine_without_repairing_absent_receipt(self):
        previous=self.root/s.PREVIOUS_PATCH/'repair_gene_000262/REPAIR.json'
        outcome=dict(action='quarantined_for_refit',task=s.REPAIR_TASK,previous_jobs=['10'],time=123.)
        r.atomic(previous,outcome);before=previous.read_bytes()
        with patch('repair_fit.repair',side_effect=AssertionError('must not re-quarantine')):
            s.repair_known_fit(self.root,self.m,{},self.tissues)
            s.repair_known_fit(self.root,self.m,{},self.tissues)
        jobs=[dict(kind='worker',iteration=1,indices=[1,262,3],job='10')]
        self.assertEqual(s.recovery_records(self.root,jobs)[0]['indices'],[1,-262,3])
        self.assertEqual(previous.read_bytes(),before)
        r.atomic(previous,dict(outcome,time=124.))
        with self.assertRaisesRegex(RuntimeError,'repair record changed'):
            s.repair_known_fit(self.root,self.m,{},self.tissues)

    def test_future_bound_work_and_iteration003_submission_refused(self):
        path=r.binding_path(self.root,r.task(2,1));r.atomic(path,dict(prior='old-learning-prior'))
        with self.assertRaisesRegex(RuntimeError,'saved/bound work'):
            s.assert_future_unstarted(self.root,[])
        with patch.object(b,'resolve',return_value=None):
            with self.assertRaisesRegex(RuntimeError,'Invalid final-schedule'):
                s.submit(self.root,self.cfg,'w_bad','worker',3,[1],1)


if __name__=='__main__':unittest.main()
