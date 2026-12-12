"""Scaling and competing-risk counterexamples; run AFTER audit.py.

python scaling.py  # requires statsmodels==0.14.4 in addition to audit deps
These are observational sensitivity fits and unfitted toy models, not causal
mechanisms or experimental biological discoveries.
"""
import json, math
import numpy as np
import statsmodels.api as sm
from scipy import stats
import audit

def scaling_fit(d,label,covars=(),classes=False):
    d=d.dropna(subset=list(covars)).copy()
    # Natural-log mass makes the coefficient the exponent of cumulative hazard:
    # cloglog(p)=log[-log(1-p)]=intercept+alpha*log(M).
    X=np.column_stack([np.ones(len(d)),np.log(10)*d.mass]+[d[c] for c in covars])
    if classes:
        X=np.column_stack([X,pd_dummies(d.Class)])
    response=np.column_stack([d.y,d.n-d.y])
    fit=sm.GLM(response,X,family=sm.families.Binomial(link=sm.families.links.CLogLog())).fit(cov_type='HC0',maxiter=300,tol=1e-10)
    assert fit.converged
    alpha=float(fit.params[1]); se=float(fit.bse[1])*math.sqrt(len(d)/(len(d)-X.shape[1]))
    critical=stats.t.ppf(.975,len(d)-X.shape[1]); ci=[alpha-critical*se,alpha+critical*se]
    return dict(label=label,species=len(d),mass_cumulative_hazard_exponent=alpha,interval_95=ci,
        fixed_per_cell_mass_proportional_hazard_exponent=1,flat_hazard_exponent=0,
        contains_mass_proportional_hazard=bool(ci[0]<=1<=ci[1]),contains_flat_hazard=bool(ci[0]<=0<=ci[1]),
        covariates=list(covars),class_intercepts=classes,
        method='binomial complementary-log-log GLM, species sandwich HC1, t(N-P) interval')

def pd_dummies(series):
    import pandas as pd
    return pd.get_dummies(series,drop_first=True,dtype=float).to_numpy()

def competing_risks(seed=823193,N=250000):
    # Healthy --lambda--> cancer present --delta--> cancer death.
    # Background death at rate mu from either state. Constant hazards and
    # no cure: necropsy prevalence=lambda/(lambda+mu), whereas cancer-specific
    # mortality also contains the progression competition delta/(delta+mu).
    rng=np.random.default_rng(seed); rows=[]
    for mass in [.01,.1,1,10,1000]:
        initiation=.002*mass**.15
        background=.05*mass**(-.2)
        progression=.001*mass**(-1.)
        expected_prevalence=initiation/(initiation+background)
        expected_mortality=expected_prevalence*progression/(progression+background)
        onset=rng.exponential(1/initiation,N)
        other=rng.exponential(1/background,N)
        cancer_present=onset<other
        cancer_death=cancer_present & (rng.exponential(1/progression,N)<rng.exponential(1/background,N))
        observed=[float(cancer_present.mean()),float(cancer_death.mean())]
        expected=[expected_prevalence,expected_mortality]
        for obs,exp in zip(observed,expected):
            assert abs(obs-exp)<6*math.sqrt(exp*(1-exp)/N)+4/N
        rows.append(dict(mass_kg=mass,initiation_rate=initiation,background_death_rate=background,
            progression_death_rate=progression,expected_necropsy_prevalence=expected_prevalence,
            expected_cancer_mortality=expected_mortality,simulated_necropsy_prevalence=observed[0],
            simulated_cancer_mortality=observed[1],simulated_animals=N))
    assert all(rows[i]['initiation_rate']<rows[i+1]['initiation_rate'] for i in range(len(rows)-1))
    assert all(rows[i]['expected_necropsy_prevalence']<rows[i+1]['expected_necropsy_prevalence'] for i in range(len(rows)-1))
    assert all(rows[i]['expected_cancer_mortality']>rows[i+1]['expected_cancer_mortality'] for i in range(len(rows)-1))
    return dict(seed=seed,parameters_fitted_to_real_data=False,
        prevalence_formula='lambda/(lambda+mu)',mortality_formula='lambda/(lambda+mu) * delta/(delta+mu)',
        meaning='Constructive example: increasing initiation and prevalence can coexist with decreasing cancer mortality when progression and background mortality vary. This proves possibility, not the cause of observed data.',
        assumptions=['constant exponential hazards','no remission','complete ascertainment of malignancy at every death','mass-dependent progression imposed, not estimated','no age structure, phylogeny or tissue heterogeneity'],rows=rows)

def main():
    a,b=audit.load(); mamm=b[b.Class.eq('Mammalia')]; endo=b[b.Class.isin(['Mammalia','Aves'])]
    fits=[scaling_fit(a,'mortality'),scaling_fit(mamm,'mammal malignancy'),
        scaling_fit(mamm,'mammal malignancy + gestation',('gestation',)),
        scaling_fit(endo,'endotherms',classes=True),
        scaling_fit(endo[~endo.Species.isin(audit.EXCLUDED)],'endotherms published exclusions',classes=True)]
    out=audit.ROOT/'results'; out.mkdir(exist_ok=True)
    data=dict(scaling=fits,competing_risks=competing_risks(),mechanistic_compensation=audit.mechanism(),
        interpretation='A positive size association is compatible with strong compensation relative to mass-proportional cumulative hazard. Neither exact-zero nor exponent-one hypotheses identify the biological mechanism.',
        cautions=['The mass-proportional null assumes target cells proportional to mass and identical cell-level exposure, progression and detection.','Necropsy prevalence and mortality are not a common lifetime initiation probability.','Robust species intervals do not control phylogeny or age/ascertainment confounding.','These counterexamples demonstrate non-identifiability; neither model has been validated as an account of the real data.'])
    (out/'scaling.json').write_text(json.dumps(data,indent=2,allow_nan=False))
    text=['# Scaling is a different question from a zero correlation','',
        'The complementary-log-log link writes p=1-exp(-c*M^alpha). A mass-proportional cumulative hazard has alpha=1; a flat hazard has alpha=0.','',
        '| Endpoint/model | Species | Exponent | 95% species interval |','|---|---:|---:|---|']
    for r in fits:
        lo,hi=r['interval_95']; text.append(f"| {r['label']} | {r['species']} | {r['mass_cumulative_hazard_exponent']:.4f} | [{lo:.4f}, {hi:.4f}] |")
    text+=['','These are exploratory fits to zoo endpoints, not estimates of cell-level causal effects. Rejecting a naive size-only null does not identify enhanced DNA repair, immunity, target-cell scaling or any other specific mechanism.','',
        '## A competing-risk counterexample','An unfitted healthy-to-cancer-to-death model gives prevalence=lambda/(lambda+mu) and cancer mortality=prevalence*delta/(delta+mu). Here lambda rises with mass while progression slows enough for prevalence to rise and cancer mortality to fall. A seeded Monte Carlo check validates both formulas.','',
        'This shows endpoint sign reversals can occur without decreasing cancer initiation. It does not explain the measured species.','',
        '## Multistage compensation','Under H=c*M*(u*T)^k/S, with T~M^b, u~M^-a, S~M^s, flat H requires 1+k*(b-a)-s=0. Setting a=b alone leaves a mass exponent of one. Many combinations of mutation, progression, cell-target or suppression changes are observationally indistinguishable under a single cross-species slope.','',
        '## Limits']+['- '+x for x in data['cautions']]
    (out/'SCALING.md').write_text('\n'.join(text)+'\n')
    print(json.dumps(fits,indent=2)); print('Competing-risk Monte Carlo and compensation checks passed.')

if __name__=='__main__': main()
