"""Numerical validation, not an independent-agent check.

Run after audit.py: python validate.py
Requires the base dependencies plus statsmodels==0.14.4.
"""
import json, math, unittest
import numpy as np
from scipy import special, stats, optimize
import audit

class ScientificChecks(unittest.TestCase):
    def test_beta_binomial_against_scipy_distribution(self):
        X=np.array([[1.,-1.],[1.,0.],[1.,2.]])
        y=np.array([0.,2.,17.]); n=np.array([10.,12.,30.]); theta=np.array([-2.,.4,math.log(8)])
        mu=special.expit(X@theta[:-1]); k=math.exp(theta[-1])
        reference=-stats.betabinom.logpmf(y,n,mu*k,(1-mu)*k).sum()
        combinatorial=(special.gammaln(n+1)-special.gammaln(y+1)-special.gammaln(n-y+1)).sum()
        self.assertAlmostEqual(audit.bb_nll(theta,X,y,n)-combinatorial,reference,places=10)

    def test_binomial_limit_at_one_trial(self):
        X=np.column_stack([np.ones(10),np.linspace(-2,2,10)])
        y=np.array([0,0,0,1,0,1,0,1,1,1]); beta=np.array([-.5,.7]); eta=X@beta
        reference=np.sum(np.logaddexp(0,eta)-y*eta)
        for concentration in [.1,5,100]:
            self.assertAlmostEqual(audit.bb_nll(np.r_[beta,np.log(concentration)],X,y,np.ones(10)),reference,places=9)

    def test_logistic_against_statsmodels(self):
        import statsmodels.api as sm
        a,b=audit.load()
        for d,order in [(a,False),(a,True),(b[b.Class.eq('Mammalia')],False)]:
            X,names=audit.design(d,order=order); y=d.y.to_numpy(); n=d.n.to_numpy()
            beta,cov,extra=audit.logistic(X,y,n)
            fit=sm.GLM(np.column_stack([y,n-y]),X,family=sm.families.Binomial()).fit(maxiter=200,tol=1e-10)
            # Separated order intercepts need not be finite/equal; compare the
            # scientific target (mass slope) and all fitted probabilities.
            self.assertAlmostEqual(beta[1],fit.params[1],places=7)
            np.testing.assert_allclose(special.expit(X@beta),fit.fittedvalues,atol=1e-8)
            # Independent sandwich construction using the reference fit.
            residual=y-n*fit.fittedvalues
            meat=sum(np.outer(x*r,x*r) for x,r in zip(X,residual))
            bread=fit.normalized_cov_params
            reference_cov=bread@meat@bread*len(d)/(len(d)-X.shape[1])
            self.assertAlmostEqual(cov[1,1],reference_cov[1,1],places=7)

    def test_mass_conversion_and_counts(self):
        a,b=audit.load()
        self.assertEqual(len(a),191); self.assertEqual(len(b),263)
        self.assertEqual(b.groupby('Class').size().to_dict(),{'Amphibia':31,'Aves':79,'Mammalia':90,'Reptilia':63})
        self.assertAlmostEqual(b.loc[b.Species.eq('Acinonyx_jubatus'),'mass'].iloc[0],math.log10(math.exp(10.7514994446561)/1000))

    def test_phylogeny_covariance_is_valid(self):
        a,b=audit.load(); names=b.loc[b.Class.eq('Mammalia'),'Species'].tolist()
        C=audit.phylo_correlation(names,'prevalence.nex','nexus')
        np.testing.assert_allclose(C,C.T); np.testing.assert_allclose(np.diag(C),1)
        self.assertGreater(np.linalg.eigvalsh(C).min(),-1e-9)
        self.assertLessEqual(C.max(),1+1e-10)

    def test_mechanistic_compensation(self):
        output=audit.mechanism(); scenarios=output['scenarios']
        self.assertAlmostEqual(scenarios[1]['hazard_mass_exponent'],1)
        for case in scenarios[2:]:
            self.assertAlmostEqual(case['min_risk'],.1)
            self.assertAlmostEqual(case['max_risk'],.1)

    def test_zero_case_bound_exact_coverage(self):
        for row in audit.sample_size():
            self.assertAlmostEqual((1-row['zero_case_upper_95'])**row['n'],.05)

    def test_cloglog_independent_optimizer(self):
        import scaling
        a,b=audit.load()
        for d in [a,b[b.Class.eq('Mammalia')]]:
            X=np.column_stack([np.ones(len(d)),np.log(10)*d.mass]); y=d.y.to_numpy(); n=d.n.to_numpy()
            def objective(beta):
                h=np.exp(X@beta)
                return -np.sum(y*np.log(-np.expm1(-h))-(n-y)*h)
            def jac(beta):
                h=np.exp(X@beta)
                return -X.T@(y*h/np.expm1(h)-(n-y)*h)
            fit=optimize.minimize(objective,[-3,0],jac=jac,method='BFGS',options={'gtol':1e-6})
            self.assertLess(np.max(np.abs(jac(fit.x))),.001)
            reference=scaling.scaling_fit(d,'validation')
            self.assertAlmostEqual(fit.x[1],reference['mass_cumulative_hazard_exponent'],places=6)

if __name__=='__main__': unittest.main(verbosity=2)
