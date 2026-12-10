"""Behavioral tests: temporal blinding, sparse support, and coupled missing outcomes."""
import unittest
from datetime import date
from audit import D,training,rebuild,brute_bounds,historical_cues
from tuned_model import fit,mix_pdf
from risk_audit import predict

class AuditTests(unittest.TestCase):
    def test_closed_cycle_embargo_is_strict(self):
        freeze=date(2015,1,1)
        values={('1',freeze-15*D):{'a':freeze-14*D},('1',freeze-14*D):{'a':freeze-13*D},
                ('1',freeze+100*D):{'a':freeze+101*D}}
        result=training(values,{1:{'Latitude':1}},'1',freeze)
        self.assertEqual([m for m,y,v in result],[freeze-15*D])

    def test_current_outcome_does_not_enter_forecast(self):
        cue,target='A cue','B target'
        moon=date(2010,5,1);current=date(2015,5,1)
        past=[(moon,2010,{cue:moon+D,target:moon+3*D}),
              (date(2011,5,1),2011,{cue:date(2011,5,3),target:date(2011,5,5)})]
        row=dict(target=target,cue=cue,moon=str(current),issue=str(current+D),target_first=str(current+2*D))
        one=rebuild(row,past,{cue:current+D,target:current+2*D})
        # A future outcome can move arbitrarily without influencing available observations.
        row['target_first']=str(current+12*D)
        two=rebuild(row,past,{cue:current+D,target:current+12*D})
        self.assertEqual(one,two)

    def test_roster_requires_two_historical_seasons(self):
        m=date(2010,4,1)
        rows=[(m,2010,{'t':m+2*D,'c':m+D}),(m+30*D,2010,{'t':m+33*D,'c':m+31*D})]
        self.assertEqual(historical_cues(rows),{})

    def test_identical_unknown_watches_are_coupled(self):
        self.assertEqual(brute_bounds({1,2},{1,2},set(),set()),(0,0))
        self.assertEqual(brute_bounds({1},{2},set(),set()),(-1,1))
        self.assertEqual(brute_bounds({1},{2},{2},set()),(0,1))
        self.assertEqual(brute_bounds({1},{2},{1},{2}),(-1,-1))

    def test_sparse_cv_falls_back_to_target_calendar(self):
        m=date(2010,4,1)
        rows=[(m,2010,{'t':m+2*D,'c':m+D}),
              (date(2011,4,1),2011,{'t':date(2011,4,4),'c':date(2011,4,2)})]
        targets,joint,p=fit(rows,'t','c')
        self.assertEqual((p['alpha'],p['beta'],p['bandwidth']),(0.,0.,1.))
        pdf=mix_pdf(targets,joint,4,1,1,0,0)
        self.assertAlmostEqual(sum(pdf),1)
        self.assertTrue(all(p==0 for phase,p in zip(range(-15,15),pdf) if phase<=1))

    def test_nightly_prediction_blind_to_current_visit_and_outcome(self):
        r=dict(phase=3,month=5,previous_visits=2,states=(1,),observed=1,surveyed=True)
        sample=[dict(r,observed=0,phase=2,states=(0,)),dict(r,observed=1,phase=4,states=(1,))]
        self.assertEqual(predict(r,sample),predict(dict(r,observed=0,surveyed=False),sample))

if __name__=='__main__':unittest.main()
