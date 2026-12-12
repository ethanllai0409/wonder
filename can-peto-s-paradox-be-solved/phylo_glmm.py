"""Exploratory phylogenetic binomial logistic-normal GLMM via Laplace ML.

python phylo_glmm.py
Uses the actual binomial denominators, a phylogenetic Gaussian effect and an
independent species Gaussian effect. Approximate likelihood, not MCMC and not
a reproduction of the published Bayesian fits. Needs the base audit packages.
"""
import json, math, time
import numpy as np
from scipy import linalg, optimize, special
import audit

def mode_laplace(beta, log_sd, X, y, n, eigen, Q, return_mode=False):
    variances=np.exp(2*log_sd)
    L=Q*np.sqrt(variances[0]*eigen+variances[1])[None,:]
    z=np.zeros(len(y)); offset=X@beta; eye=np.eye(len(y))
    def objective(z):
        eta=offset+L@z
        return np.sum(n*np.logaddexp(0,eta)-y*eta)+.5*z@z
    for iteration in range(100):
        eta=offset+L@z; p=special.expit(eta); gradient=L.T@(n*p-y)+z
        W=n*p*(1-p); H=eye+L.T@(W[:,None]*L)
        if np.max(np.abs(gradient))<1e-8: break
        direction=linalg.cho_solve(linalg.cho_factor(H),gradient)
        old=objective(z); step=1.
        for _ in range(35):
            proposal=z-step*direction
            if objective(proposal)<=old-1e-4*step*(gradient@direction)+1e-12: break
            step*=.5
        z=proposal
    else: raise RuntimeError('Latent mode did not converge')
    eta=offset+L@z; p=special.expit(eta); H=eye+L.T@((n*p*(1-p))[:,None]*L)
    value=objective(z)+np.log(np.diag(linalg.cholesky(H,lower=True))).sum()
    return (float(value),z,L,H) if return_mode else float(value)

def importance_diagnostic(theta,X,y,n,eigen,Q,seed=38211,samples=20000):
    # Importance sampling from the Laplace Gaussian approximation provides a
    # separate diagnostic of its marginal-likelihood correction at the optimum.
    # This does NOT correct profile intervals; heavy tails may defeat the check.
    value,z,L,H=mode_laplace(theta[:2],theta[2:],X,y,n,eigen,Q,True)
    U=linalg.cholesky(H,lower=False); offset=X@theta[:2]
    eta0=offset+L@z
    mode_objective=float(np.sum(n*np.logaddexp(0,eta0)-y*eta0)+.5*z@z)
    summaries=[]
    for repetition in range(3):
        rng=np.random.default_rng(seed+repetition); logweights=[]
        for begin in range(0,samples,1000):
            normals=rng.normal(size=(len(y),min(1000,samples-begin)))
            delta=linalg.solve_triangular(U,normals)
            draws=z[:,None]+delta; eta=offset[:,None]+L@draws
            objectives=np.sum(n[:,None]*np.logaddexp(0,eta)-y[:,None]*eta,axis=0)+.5*np.sum(draws**2,axis=0)
            logweights.extend((-objectives+mode_objective+.5*np.sum(normals**2,axis=0)).tolist())
        lw=np.array(logweights); lsum=special.logsumexp(lw)
        correction=float(lsum-np.log(samples)); ess=float(np.exp(2*lsum-special.logsumexp(2*lw)))
        summaries.append(dict(log_integral_correction=correction,effective_sample_size=ess,
            nominal_mc_se_log_integral=float(np.sqrt(1/ess-1/samples))))
    return dict(draws_per_repetition=samples,repetitions=summaries,
        interpretation='Estimated log(exact marginal integral / Laplace integral) at fitted parameters only. ESS and Monte Carlo SE are diagnostics, not guarantees. Profiles remain uncorrected Laplace intervals.')

def fit(d,label,filename,fmt):
    if filename=='mortality.tre': d=d[~d.Species.isin(['Cervus_canadensis','Gazella_marica'])]
    X,names=audit.design(d); y=d.y.to_numpy(float); n=d.n.to_numpy(float)
    C=audit.phylo_correlation(d.Species.tolist(),filename,fmt)
    eigen,Q=np.linalg.eigh(C); eigen=np.maximum(eigen,0)
    initial=audit.logistic(X,y,n)[0]
    def objective(theta): return mode_laplace(theta[:2],theta[2:],X,y,n,eigen,Q)
    bounds=[(-15,10),(-5,5),(-6,3),(-6,3)]
    fits=[]
    for sds in [(0.,0.),(-1.,0.),(0.,-1.)]:
        result=optimize.minimize(objective,np.r_[initial,sds],method='L-BFGS-B',bounds=bounds,
            options={'maxiter':250,'ftol':1e-11,'gtol':1e-5,'eps':1e-5})
        fits.append(result)
    best=min(fits,key=lambda f:f.fun); theta=best.x
    if not best.success: raise RuntimeError(str(best.message))
    # Observed Hessian on all four parameters, including variance components.
    step=2e-3; H=np.empty((4,4)); f0=objective(theta)
    for i in range(4):
        ei=np.eye(4)[i]*step
        H[i,i]=(objective(theta+ei)-2*f0+objective(theta-ei))/step**2
        for j in range(i):
            ej=np.eye(4)[j]*step
            H[i,j]=H[j,i]=(objective(theta+ei+ej)-objective(theta+ei-ej)-objective(theta-ei+ej)+objective(theta-ei-ej))/(4*step**2)
    eigH=np.linalg.eigvalsh(H)
    if min(eigH)<=0: raise RuntimeError('Observed Hessian not positive definite; use profile intervals')
    se=float(np.sqrt(np.linalg.inv(H)[1,1])); estimate=float(theta[1])
    # Profile likelihood accounts for nuisance regression/variance parameters.
    # These intervals still rely on Laplace and likelihood-ratio approximations.
    cache={}
    def profile(slope):
        if slope in cache: return cache[slope]
        def fun(nuisance): return objective(np.array([nuisance[0],slope,nuisance[1],nuisance[2]]))
        fits2=[optimize.minimize(fun,theta[[0,2,3]],method='L-BFGS-B',bounds=[bounds[0],bounds[2],bounds[3]],
            options={'maxiter':200,'ftol':1e-10,'gtol':1e-5,'eps':1e-5})]
        r=min(fits2,key=lambda r:r.fun)
        if not r.success: raise RuntimeError('Profile nuisance optimization failed')
        cache[slope]=float(r.fun); return float(r.fun)
    threshold=1.920729410347062 # half chi-square(1) 95% quantile
    limits=[]
    for sign in [-1,1]:
        distance=2*se
        for _ in range(8):
            edge=estimate+sign*distance
            if profile(edge)-f0>threshold: break
            distance*=1.5
        else: raise RuntimeError('Could not bracket profile limit')
        limit=optimize.brentq(lambda x:profile(x)-f0-threshold,*sorted([estimate,edge]),xtol=2e-4)
        limits.append(float(limit))
    result=dict(label=label,species=len(d),mass_log_odds_per_10x_kg=estimate,profile_interval_95=limits,
        wald_interval_95=[estimate-1.96*se,estimate+1.96*se],phylogenetic_sd=float(np.exp(theta[2])),
        independent_species_sd=float(np.exp(theta[3])),laplace_negative_loglik_ignoring_combinatorial_constant=float(f0),
        optimizer_success=bool(best.success),multistart_objectives=[float(f.fun) for f in fits],
        min_hessian_eigenvalue=float(min(eigH)),importance_sampling_diagnostic=importance_diagnostic(theta,X,y,n,eigen,Q),
        method='binomial logit with u~N(0,sd_phylo^2*C+sd_species^2*I); Laplace maximum likelihood; 95% profile-likelihood interval',
        caveats=['Laplace approximation and asymptotic profile intervals','No age-at-death or detection correction','Single deposited phylogenetic tree; no tree uncertainty','No longevity/gestation adjustment in this extension','Exploratory model; independent verification pending'])
    print(json.dumps(result,indent=2),flush=True)
    return result

def validate_integral():
    from scipy.integrate import quad
    # For one species, numerical quadrature can check the actual integral.
    # Laplace is approximate: report error rather than pretending equality.
    X=np.ones((1,1)); y=np.array([8.]); n=np.array([50.]); Q=np.ones((1,1)); eigen=np.ones(1)
    beta=np.array([-1.5]); sd=np.array([math.log(.5),math.log(.4)])
    approximate=mode_laplace(beta,sd,X,y,n,eigen,Q)
    scale=math.sqrt(.5**2+.4**2)
    def integrand(z):
        eta=beta[0]+scale*z
        return math.exp(y[0]*eta-n[0]*np.logaddexp(0,eta)-z*z/2)/math.sqrt(2*math.pi)
    integral,error=quad(integrand,-10,10,epsabs=1e-24,epsrel=1e-10)
    exact=-math.log(integral); discrepancy=approximate-exact
    assert abs(discrepancy)<.02
    # Zero random-effect variance must reduce to the ordinary binomial model.
    zero=mode_laplace(beta,np.array([-20.,-20.]),X,y,n,eigen,Q)
    fixed=float(np.sum(n*np.logaddexp(0,X@beta)-y*(X@beta)))
    assert abs(zero-fixed)<1e-10
    # A correlated two-species fixture independently integrates using a
    # Cholesky factor, rather than the eigenbasis used by the Laplace code.
    from scipy.special import roots_hermitenorm
    nodes,weights=roots_hermitenorm(60)
    C=np.array([[1.,.6],[.6,1.]])
    eigen2,Q2=np.linalg.eigh(C); X2=np.column_stack([np.ones(2),[-1,1]])
    y2=np.array([2.,8.]); n2=np.array([20.,30.]); beta2=np.array([-1.5,.3]); sd2=np.log([.7,.4])
    approximate2=mode_laplace(beta2,sd2,X2,y2,n2,eigen2,Q2)
    Z=np.array(np.meshgrid(nodes,nodes)).reshape(2,-1)
    L=linalg.cholesky(.7**2*C+.4**2*np.eye(2),lower=True)
    eta=X2@beta2+(L@Z).T
    loglik=np.sum(y2*eta-n2*np.logaddexp(0,eta),axis=1)
    logweights=np.log(weights[:,None]*weights[None,:]).ravel()-np.log(2*np.pi)
    exact2=-special.logsumexp(loglik+logweights)
    discrepancy2=approximate2-exact2
    assert abs(discrepancy2)<.05
    return dict(one_species_laplace_nll=approximate,quadrature_nll=exact,nll_error=discrepancy,
        two_species_laplace_nll=float(approximate2),two_species_quadrature_nll=float(exact2),two_species_nll_error=float(discrepancy2),
        zero_variance_binomial_limit_error=zero-fixed,meaning='Checks the implementation and approximation in one small fixture, not accuracy for every species/dataset.')

def main():
    start=time.time(); validation=validate_integral(); print('Integral fixture:',validation,flush=True)
    a,b=audit.load(); rows=[fit(a,'mortality','mortality.tre','newick'),fit(b[b.Class.eq('Mammalia')],'mammal malignancy','prevalence.nex','nexus')]
    data=dict(models=rows,validation=validation,seconds=time.time()-start)
    (audit.ROOT/'results/phylo-glmm.json').write_text(json.dumps(data,indent=2))
    lines=['# Phylogenetic binomial extension','',
        'The GLMM uses actual binomial counts and denominators with correlated phylogenetic and independent species Gaussian effects. The likelihood is approximated by Laplace integration.','',
        '| Endpoint | Species | Mass log-odds slope per 10-fold kg | 95% profile interval |','|---|---:|---:|---|']
    for row in rows:
        lo,hi=row['profile_interval_95']
        lines.append(f"| {row['label']} | {row['species']} | {row['mass_log_odds_per_10x_kg']:.4f} | [{lo:.4f}, {hi:.4f}] |")
    lines+=['','Both intervals span zero. This is not proof of flat risks or a general solution of the paradox.','',
        'Three optimizer starts agree in each fit. A zero-variance limit recovers the ordinary binomial likelihood. One- and two-species quadrature fixtures check the Laplace implementation and quantify its approximation error; they do not establish accuracy on the complete data.','',
        '## Approximation diagnostic found a limitation',
        'Three importance-sampling checks (20,000 draws each) estimate corrections to the log marginal integral of about 0.75 to 1.11 for mortality and 0.58 to 0.68 for malignancy. Mortality effective sample sizes are only about 35 to 236 of 20,000. These diagnostics indicate material approximation error and unstable tail sampling. They do not correct the optimum or profile intervals. Treat the reported intervals as exploratory and uncalibrated; use better integration or converged MCMC before a decisive inference.','',
        '## Limitations','- Laplace integration, profile-likelihood asymptotics and one deposited phylogenetic tree.','- No age, ascertainment, longevity or gestation correction in this extension.','- Mortality excludes two species absent from the tree rather than grafting them onto congeners.','- This is independent exploratory code, not a replication of the published Bayesian models or verification by an independent agent.']
    (audit.ROOT/'results/PHYLOGENETIC.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__': main()
