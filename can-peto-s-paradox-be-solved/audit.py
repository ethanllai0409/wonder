"""Independent, reproducible endpoint/model audit of Peto's paradox.

Python >=3.10. Install numpy pandas scipy matplotlib biopython, then:
    python audit.py --bootstrap 400
Only downloads small, pinned public research datasets; executes no remote code.
All generated files stay beside this script. Code: MIT; upstream data retain
their original terms. This is exploratory comparative biology, not a cure.
"""
from pathlib import Path
import argparse, hashlib, io, json, math, os, platform, re, sys, urllib.request, urllib.parse
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

ROOT = Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'))
SOURCES = {
    'mortality.csv': ('OrsolyaVincze/VinczeEtal2021Nature', 'd2f8e2dff8e64393ce3512f8b8490507fa9ae803', 'data.csv'),
    'mortality.tre': ('OrsolyaVincze/VinczeEtal2021Nature', 'd2f8e2dff8e64393ce3512f8b8490507fa9ae803', 'consensus_phylogeny.tre'),
    'prevalence.csv': ('george-butler/terrestrial_vertebrate_cancer', 'ded6aacb9137a210b8f31984b81a11cc9a3649c2', 'data/species_data.csv'),
    'prevalence.nex': ('george-butler/terrestrial_vertebrate_cancer', 'ded6aacb9137a210b8f31984b81a11cc9a3649c2', 'data/terrestrial_vertebrate_tree.nexus.trees'),
    'compton.csv': ('adujon/PetoVertebrates', '0d16a63ebbe7a8529d534c8bb231c5cff9abb319', 'Rawdata/Compton et al Vertebrates.csv'),
}
EXCLUDED = {'Atelerix_albiventris','Gallus_gallus','Melopsittacus_undulatus','Mustela_putorius','Rattus_norvegicus'}

def fetch():
    dest = ROOT / 'data'; dest.mkdir(exist_ok=True)
    manifest = []
    for name, (repo, commit, path) in SOURCES.items():
        url = f'https://raw.githubusercontent.com/{repo}/{commit}/{urllib.parse.quote(path)}'
        target = dest / name
        if not target.exists():
            with urllib.request.urlopen(url, timeout=60) as response:
                data = response.read(5_000_001)
            if len(data) > 5_000_000: raise ValueError('Unexpected source size')
            target.write_bytes(data)
        data = target.read_bytes()
        manifest.append(dict(name=name,url=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
    return manifest

def load():
    a = pd.read_csv(ROOT/'data/mortality.csv')
    a['mass'] = np.log10((a.FemaleMeanMass+a.MaleMeanMass)/2)
    a['life'] = np.log10(a.lifeexp/365.25)
    a['y'] = a.Neoplasia; a['n'] = a.knownDeaths
    a['endpoint'] = 'mortality'
    b = pd.read_csv(ROOT/'data/prevalence.csv')
    b['mass'] = (b.log_bm-np.log(1000))/np.log(10)
    b['y'] = b.mal; b['n'] = b.rec; b['endpoint'] = 'malignancy'
    c = pd.read_csv(ROOT/'data/compton.csv')
    c = c[['Species','Orders','Gestation(months)','max_longevity(months)','adult_weight(g)']]
    b = b.merge(c,on='Species',how='left',validate='one_to_one')
    b['order'] = b.Orders
    b['life'] = np.log10(b['max_longevity(months)'].where(b['max_longevity(months)']>0)/12)
    b['gestation'] = np.log10(b['Gestation(months)'].where(b['Gestation(months)']>0))
    for d in [a,b]:
        assert d.Species.is_unique
        assert ((d.y>=0)&(d.y<=d.n)&(d.n>0)).all()
        assert np.allclose(d.y,np.round(d.y)) and np.allclose(d.n,np.round(d.n))
    assert np.allclose(a.CMR,a.y/a.n)
    assert np.allclose(b.log_rec,np.log(b.rec))
    return a,b

def design(d, covars=('mass',), order=False, class_effect=False):
    columns = ['intercept'] + list(covars)
    X = np.column_stack([np.ones(len(d))]+[d[c].to_numpy(float) for c in covars])
    for flag, name in [(order,'order'),(class_effect,'Class')]:
        if flag:
            dummy = pd.get_dummies(d[name].fillna('unknown'),drop_first=True,dtype=float)
            X = np.column_stack([X,dummy.to_numpy()]); columns += [name+':'+c for c in dummy.columns]
    assert np.linalg.matrix_rank(X)==X.shape[1]
    return X, columns

def logistic(X,y,n):
    # Aggregate binomial likelihood; each row is one species, not one animal.
    def fun(beta):
        eta = X@beta
        return np.sum(n*np.logaddexp(0,eta)-y*eta)
    def jac(beta): return X.T@(n*special.expit(X@beta)-y)
    def hess(beta):
        p=special.expit(X@beta)
        return X.T@((n*p*(1-p))[:,None]*X)
    start=np.zeros(X.shape[1]); start[0]=special.logit(np.clip(y.sum()/n.sum(),1e-6,1-1e-6))
    fit=optimize.minimize(fun,start,jac=jac,hess=hess,method='trust-exact',options={'gtol':1e-7})
    grad=np.max(np.abs(jac(fit.x)))
    if not np.isfinite(fit.fun) or grad>0.005: raise RuntimeError(f'Logistic convergence: {fit.message}; gradient {grad}')
    p=special.expit(X@fit.x); H=hess(fit.x); inv=np.linalg.pinv(H)
    scores=X*(y-n*p)[:,None]
    robust=inv@scores.T@scores@inv*len(y)/(len(y)-X.shape[1])
    phi=float(np.sum((y-n*p)**2/(n*p*(1-p)))/(len(y)-X.shape[1]))
    return fit.x,robust,dict(dispersion=phi,max_abs_gradient=float(grad))

def bb_nll(theta,X,y,n):
    mu=np.clip(special.expit(X@theta[:-1]),1e-10,1-1e-10)
    concentration=np.exp(theta[-1]); aa=mu*concentration; bb=(1-mu)*concentration
    return -np.sum(special.betaln(y+aa,n-y+bb)-special.betaln(aa,bb))

def beta_binomial(X,y,n,start=None):
    if start is None:
        start=logistic(X,y,n)[0]
    fits=[optimize.minimize(bb_nll,np.r_[start,np.log(k)],args=(X,y,n),method='L-BFGS-B',
            bounds=[(-30,30)]*X.shape[1]+[(-5,15)], options={'maxiter':1500,'ftol':1e-11,'gtol':1e-6}) for k in (5,50)]
    fit=min(fits,key=lambda f:f.fun)
    if not fit.success: raise RuntimeError('Beta-binomial did not converge: '+fit.message)
    return fit.x, float(fit.fun)

def fit_row(d,label,covars=('mass',),order=False,class_effect=False,bb=False,B=0,rng=None):
    d=d.dropna(subset=list(covars)).copy()
    X,names=design(d,covars,order,class_effect); y=d.y.to_numpy(float); n=d.n.to_numpy(float)
    beta,cov,extra=logistic(X,y,n); j=names.index('mass')
    estimate=float(beta[j]); se=float(np.sqrt(cov[j,j])); ci=[estimate-1.96*se,estimate+1.96*se]
    model='binomial logit with species sandwich HC1'
    if bb:
        theta,nll=beta_binomial(X,y,n,beta); estimate=float(theta[j]); draws=[]; failed=0
        for _ in range(B):
            idx=rng.integers(0,len(d),len(d))
            if np.linalg.matrix_rank(X[idx])<X.shape[1]: failed+=1; continue
            try: draws.append(beta_binomial(X[idx],y[idx],n[idx],theta[:-1])[0][j])
            except (RuntimeError,np.linalg.LinAlgError): failed+=1
        ci=np.quantile(draws,[.025,.975]).tolist() if len(draws)>=20 else [None,None]
        extra.update(concentration=float(np.exp(theta[-1])),bootstrap_success=len(draws),bootstrap_failed=failed)
        model='beta-binomial logit with species percentile bootstrap'
    row=dict(label=label,model=model,species=len(d),animals=int(n.sum()),cases=int(y.sum()),
             mass_log_odds_per_10x_kg=estimate,interval_95=ci,odds_ratio_per_10x=math.exp(estimate),
             covariates=list(covars),order_fixed_effects=order,class_fixed_effects=class_effect,**extra)
    print(label,len(d),round(estimate,4),ci,flush=True)
    return row

def ols_species(d,label):
    # Species equally weighted; descriptive HC3 interval on proportion scale.
    X,names=design(d); y=(d.y/d.n).to_numpy(); beta=np.linalg.lstsq(X,y,rcond=None)[0]
    inv=np.linalg.inv(X.T@X); resid=y-X@beta; leverage=np.sum((X@inv)*X,axis=1)
    scores=X*(resid/(1-leverage))[:,None]; cov=inv@scores.T@scores@inv
    se=np.sqrt(cov[1,1])
    return dict(label=label,model='unweighted species OLS HC3',species=len(d),
                prevalence_change_per_10x_kg=float(beta[1]),interval_95=[float(beta[1]-1.96*se),float(beta[1]+1.96*se)])

def phylo_correlation(names,filename,fmt):
    from Bio import Phylo
    text=(ROOT/'data'/filename).read_text()
    if text.lstrip().upper().startswith('BEGIN TAXA'):
        text='#NEXUS\n'+text; fmt='nexus'
    # The Vincze consensus embeds BEAST metadata after branch lengths. Bio's
    # Nexus reader can mistake length+annotation for a string; remove only
    # bracket comments before parsing, retaining numeric branch lengths.
    text=re.sub(r'\[[^\]]*\]','',text)
    tree=Phylo.read(io.StringIO(text),fmt); depths=tree.depths()
    tips={t.name.strip("'"):t for t in tree.get_terminals()}
    # Nexus translation and names checked explicitly; never silently drop taxa.
    missing=set(names)-set(tips)
    if missing: raise ValueError(f'Unmatched phylogeny taxa: {sorted(missing)}')
    C=np.empty((len(names),len(names)))
    for i,a in enumerate(names):
        for j in range(i+1):
            b=names[j]; C[i,j]=C[j,i]=depths[tree.common_ancestor(tips[a],tips[b])]
    scale=np.sqrt(np.diag(C)); C=C/scale[:,None]/scale[None,:]
    assert np.allclose(np.diag(C),1)
    return C

def pgls(d,label,filename,fmt,covars=('mass',)):
    # Approximate phylogenetic sensitivity on continuity-corrected empirical
    # logits, NOT a replication of a phylogenetic binomial mixed model.
    excluded=[]
    if filename=='mortality.tre':
        # Upstream R code grafts these onto congeners. This independent
        # sensitivity instead explicitly excludes the two absent taxa.
        excluded=['Cervus_canadensis','Gazella_marica']
        d=d[~d.Species.isin(excluded)]
    d=d.dropna(subset=list(covars)); X,names=design(d,covars)
    y=np.log((d.y.to_numpy()+.5)/(d.n.to_numpy()-d.y.to_numpy()+.5))
    C=phylo_correlation(d.Species.tolist(),filename,fmt); eigen,Q=np.linalg.eigh(C)
    eigen=np.maximum(eigen,0); qX=Q.T@X; qy=Q.T@y; N=len(y); P=X.shape[1]
    def evaluate(lam,full=False):
        w=1/((1-lam)+lam*eigen+1e-8)
        info=qX.T@(w[:,None]*qX); inv=np.linalg.inv(info)
        beta=inv@(qX.T@(w*qy)); r=qy-qX@beta; sigma=np.sum(w*r*r)/(N-P)
        nll=(N-P)*np.log(sigma)+np.sum(np.log(1/w))+np.linalg.slogdet(info)[1]
        return (beta,inv*sigma,sigma) if full else nll
    opt=optimize.minimize_scalar(evaluate,bounds=(0,1),method='bounded')
    lam=min([0.,1.,float(opt.x)],key=evaluate); beta,cov,sigma=evaluate(lam,True)
    se=np.sqrt(cov[1,1]); t=stats.t.ppf(.975,N-P)
    row=dict(label=label,model='approximate empirical-logit PGLS REML, sampling variances omitted',species=N,
             mass_log_odds_per_10x_kg=float(beta[1]),interval_95=[float(beta[1]-t*se),float(beta[1]+t*se)],
             phylogenetic_lambda=lam,covariates=list(covars),excluded_missing_tree_taxa=excluded)
    print(label,'lambda',lam,'slope',beta[1],flush=True)
    return row

def mechanism():
    # Toy rare multistage initiation model: H=c*M*(u*T)^k, P=1-exp(-H).
    # T~M^b, u~M^-a, extra suppression S~M^s => H~M^[1+k(b-a)-s].
    # Identical flat risks admit infinitely many (a,s) combinations.
    grid=[]; masses=np.logspace(-3,5,121); k=6; b=.2; H0=-np.log(.9)
    for name,a,s in [('constant rates',0,0),('lifespan inverse rate',b,0),('rate compensation',b+1/k,0),('suppression compensation',b,1)]:
        exponent=1+k*(b-a)-s
        H=H0*masses**exponent; p=-np.expm1(-H)
        grid.append(dict(name=name,k=k,b=b,a=a,s=s,hazard_mass_exponent=exponent,
                         min_risk=float(p.min()),max_risk=float(p.max())))
    assert np.allclose(grid[2]['min_risk'],.1) and np.allclose(grid[2]['max_risk'],.1)
    assert np.allclose(grid[3]['min_risk'],.1) and np.allclose(grid[3]['max_risk'],.1)
    # Independent direct formula agrees with power-law simplification.
    a=b+1/k
    direct=H0*masses*((masses**(-a))*(masses**b))**k
    assert np.allclose(direct,H0)
    return dict(equation='H = c M (u T)^k / S; P = 1-exp(-H)',
        exponent='1 + k*(b-a) - s',flat_risk_condition='a = b + (1-s)/k',
        assumptions=['rare sequential initiation','same k and target-cell mass scaling','no competing risks or clonal selection','toy model; parameters not estimated from cancer data'],scenarios=grid)

def sample_size():
    # Exact one-sided 95% upper bounds after observing zero malignancies.
    return [dict(n=n,zero_case_upper_95=float(-np.expm1(np.log(.05)/n))) for n in [10,20,50,100,500]]

def paired_endpoint_interaction(overlap):
    # Same species and same mass estimate for both endpoints. Cluster scores
    # by species to allow dependence between its two outcome measurements.
    m=overlap.mass_mort.to_numpy(); N=len(m)
    X=np.column_stack([np.ones(2*N),np.tile(m,2),np.repeat([0,1],N),np.r_[np.zeros(N),m]])
    y=np.r_[overlap.y_mort,overlap.y_mal]; n=np.r_[overlap.n_mort,overlap.n_mal]
    beta,_,_=logistic(X,y,n); p=special.expit(X@beta)
    bread=np.linalg.inv(X.T@((n*p*(1-p))[:,None]*X))
    scores=X*(y-n*p)[:,None]; clusters=scores[:N]+scores[N:]
    cov=bread@clusters.T@clusters@bread*N/(N-1)*(2*N-1)/(2*N-X.shape[1])
    se=np.sqrt(cov[3,3]); critical=stats.t.ppf(.975,N-1)
    return dict(species=N,mass_source='Vincze arithmetic mean adult sex-specific mass for both endpoints',
        mortality_slope=float(beta[1]),malignancy_slope=float(beta[1]+beta[3]),
        difference=float(beta[3]),difference_interval_95=[float(beta[3]-critical*se),float(beta[3]+critical*se)],
        method='stacked binomial logit, endpoint*mass interaction, species cluster sandwich, t(55) interval')

def plot(a,b,rows,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    for ax,d,title in [(axes[0],a,'Cancer mortality (191 mammal species)'),(axes[1],b[b.Class.eq('Mammalia')],'Necropsy malignancy (90 mammal species)')]:
        ax.scatter(d.mass,d.y/d.n,s=12+2*np.sqrt(d.n),alpha=.5)
        ax.set(xlabel='Adult body mass, log10 kg',ylabel='Observed proportion',title=title,ylim=(-.02,.75))
        ax.grid(alpha=.2)
    fig.suptitle('Different endpoints, different samples: descriptive plots are not causal effects')
    fig.savefig(out/'endpoints.svg',metadata={'Date':None}); plt.close(fig)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--bootstrap',type=int,default=400); ap.add_argument('--seed',type=int,default=20261211)
    args=ap.parse_args(); rng=np.random.default_rng(args.seed)
    out=ROOT/'results'; out.mkdir(exist_ok=True); manifest=fetch(); a,b=load()
    mamm=b[b.Class.eq('Mammalia')].copy(); endo=b[b.Class.isin(['Mammalia','Aves'])].copy()
    rows=[]
    for d,label in [(a,'mortality'),(mamm,'mammal malignancy')]:
        rows.append(ols_species(d,label+' equal species'))
        rows.append(fit_row(d,label+' binomial'))
        rows.append(fit_row(d,label+' + longevity',covars=('mass','life')))
        rows.append(fit_row(d,label+' + order',order=True))
        rows.append(fit_row(d[d.n>=50],label+' n>=50'))
        rows.append(fit_row(d,label+' beta-binomial',bb=True,B=args.bootstrap,rng=rng))
        loo=[]
        for order in sorted(d.order.dropna().unique()):
            row=fit_row(d[d.order!=order],label+' omit '+order)
            loo.append(dict(omitted_order=order,slope=row['mass_log_odds_per_10x_kg']))
        (out/(label.replace(' ','_')+'_leave_order_out.json')).write_text(json.dumps(loo,indent=2))
    rows.append(fit_row(mamm,'mammal malignancy + gestation',covars=('mass','gestation')))
    rows.append(fit_row(endo,'endotherms all',class_effect=True))
    rows.append(fit_row(endo[~endo.Species.isin(EXCLUDED)],'endotherms published exclusions',class_effect=True))
    # The published Poisson models estimate a log(sample size) coefficient.
    # A binomial model instead uses the exact denominator, with no such freedom.
    endo['sample_size']=np.log(endo.n)
    rows.append(fit_row(endo,'endotherms + sample size',covars=('mass','sample_size'),class_effect=True))
    rows.append(pgls(a,'mortality phylogeny','mortality.tre','newick'))
    rows.append(pgls(a,'mortality phylogeny + longevity','mortality.tre','newick',('mass','life')))
    rows.append(pgls(mamm,'malignancy phylogeny','prevalence.nex','nexus'))
    rows.append(pgls(mamm,'malignancy phylogeny + longevity','prevalence.nex','nexus',('mass','life')))
    overlap=a[['Species','y','n','mass']].merge(mamm[['Species','y','n','mass']],on='Species',suffixes=('_mort','_mal'))
    overlap.to_csv(out/'overlap.csv',index=False)
    for endpoint in ['mort','mal']:
        d=pd.DataFrame({'mass':overlap['mass_'+endpoint],'y':overlap['y_'+endpoint],'n':overlap['n_'+endpoint]})
        rows.append(fit_row(d,'overlap '+endpoint))
    result=dict(purpose='Exploratory sensitivity audit; no claim of solving cancer or reproducing published phylogenetic MCMC',
        seed=args.seed,bootstrap=args.bootstrap,sources=manifest,models=rows,mechanism=mechanism(),zero_cases=sample_size(),
        paired_endpoint_interaction=paired_endpoint_interaction(overlap),
        caveats=['Zoo samples are not population lifetime incidence.','Mortality and necropsy prevalence are different endpoints and age structures.',
        'Longevity covariates differ: adult life expectancy versus maximum longevity.','Species bootstrap assumes independent species; it does not remove phylogenetic dependence.',
        'PGLS is a transform-based sensitivity only and omits sampling variances.','No causal molecular mechanism is identified; a flat slope is not proof of equality.',
        'Many exploratory models are reported; intervals are not multiplicity adjusted.'],
        environment=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__))
    (out/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    lines=['# Peto endpoint audit','', 'Independent code; exploratory analyses of pinned public summary datasets.','',
        '| Model | Species | Mass coefficient | 95% interval |','|---|---:|---:|---|']
    for r in rows:
        value=r.get('mass_log_odds_per_10x_kg',r.get('prevalence_change_per_10x_kg'))
        lo,hi=r['interval_95']; interval=f'[{lo:.4f}, {hi:.4f}]' if lo is not None else 'bootstrap not requested'
        lines.append(f"| {r['label']} ({r['model']}) | {r['species']} | {value:.4f} | {interval} |")
    lines+=['','Logit coefficients are per 10-fold mass increase; OLS coefficients are proportion changes. Intervals use the method named in the table.','',
        '## Interpretation','The sign depends on endpoint, weighting, model and covariates. A single mass slope cannot establish or refute all formulations of Peto\'s paradox. The model also shows that inverse-lifespan mutation rates alone leave a mass term; additional compensation is needed under its stated assumptions.','',
        '## Limitations']+['- '+c for c in result['caveats']]
    (out/'REPORT.md').write_text('\n'.join(lines)+'\n')
    plot(a,b,rows,out)
    print('Saved',out,flush=True)

if __name__=='__main__': main()
