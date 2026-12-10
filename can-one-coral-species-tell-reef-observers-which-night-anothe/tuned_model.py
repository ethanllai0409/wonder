"""Exploratory historical-season CV of cue adjustment, on a fixed alert roster.

All training cycles end before the pre-season freeze. Select bandwidth from
target-only forecasts, then select cue mixture and shift using that bandwidth.
Internal validation holds out entire historical years and averages their log
loss equally. Fewer than four historical cue-before-target examples or fewer
than two scorable years forces the original target-only model. The current
target outcome is never passed into fitting or prediction.
"""
import json,math
from collections import Counter,defaultdict
from datetime import date
from statistics import mean
from audit import HERE,D,PHASE,day,ledger,source_cycles,taiwan_source,training,weighted,write_csv,error,matched_width

BANDWIDTHS=(1.,.5,2.)  # Prefer original bandwidth on an exact tie.
ALPHAS=(0.,.25,.5,1.)
BETAS=(0.,.25,.5,.75,1.)

def mix_pdf(targets,joint,month,issue_phase,bandwidth,alpha,beta):
    def kernel(centers,w):
        if not centers:raise ValueError('No historical support')
        components=[]
        for center,weight in zip(centers,w):
            p=[2.**(-abs(x-center)/bandwidth) for x in PHASE]
            z=sum(p);components.append([weight*v/z for v in p])
        return [sum(v)/sum(w) for v in zip(*components)]
    wt=weighted(targets,month)
    base=kernel([r[2] for r in targets],wt)
    if alpha:
        wj=weighted(joint,month)
        cue=kernel([r[2][0]+beta*(issue_phase-r[2][1]) for r in joint],wj)
        base=[(1-alpha)*p+alpha*q for p,q in zip(base,cue)]
    pdf=[p if phase>issue_phase else 0. for phase,p in zip(PHASE,base)]
    z=sum(pdf)
    return [p/z for p in pdf]

def summary(pdf,moon):
    result={};cumulative=0
    for phase,p in zip(PHASE,pdf):
        cumulative+=p
        for field,quantile in [('lo',.1),('night',.5),('hi',.9)]:
            if cumulative>=quantile and field not in result:result[field]=moon+phase*D
    return result

def fit(past,target,cue):
    targets=[(m,y,(v[target]-m).days) for m,y,v in past if target in v]
    joint=[(m,y,((v[target]-m).days,(v[cue]-m).days)) for m,y,v in past if target in v and cue in v]
    validation=[r for r in joint if r[2][0]>r[2][1]]
    folds={}
    for year in sorted({r[1] for r in validation}):
        a=[r for r in targets if r[1]!=year];b=[r for r in joint if r[1]!=year]
        test=[r for r in validation if r[1]==year]
        if a and b:folds[year]=(a,b,test)
    meta=dict(cv_years=len(folds),cv_examples=sum(len(v[2]) for v in folds.values()),
              train_target_cycles=len(targets),train_joint_cycles=len(joint))
    if len(folds)<2 or meta['cv_examples']<4:
        return targets,joint,dict(bandwidth=1.,alpha=0.,beta=0.,selection='insufficient_history',**meta)
    def loss(bandwidth,alpha,beta):
        scores=[]
        for a,b,test in folds.values():
            local=[]
            for moon,year,(t,c) in test:
                pdf=mix_pdf(a,b,moon.month,c,bandwidth,alpha,beta)
                local.append(-math.log2(pdf[t+15]))
            scores.append(mean(local))
        return mean(scores)
    bandwidth=min(BANDWIDTHS,key=lambda bw:loss(bw,0.,0.))
    candidates=[(a,b) for a in ALPHAS for b in BETAS if a or b==0]
    alpha,beta=min(candidates,key=lambda pair:(loss(bandwidth,*pair),pair[0],pair[1]))
    return targets,joint,dict(bandwidth=bandwidth,alpha=alpha,beta=beta,selection='historical_year_cv',
        cv_baseline_bits=loss(bandwidth,0,0),cv_selected_bits=loss(bandwidth,alpha,beta),**meta)

def evaluate(rows,firsts,sites,label,freeze_by=None):
    cache={};out=[]
    for row in rows:
        if not row['issue']:continue
        site,freeze,target,cue=row['site_id'],day(row['freeze_date']),row['target'],row['cue']
        if freeze_by:assert freeze<=freeze_by
        key=site,freeze,target,cue
        if key not in cache:
            past=training(firsts,sites,site,freeze)
            assert all(m+14*D<freeze for m,_,_ in past)
            cache[key]=fit(past,target,cue)
        targets,joint,params=cache[key]
        moon,issue=day(row['moon']),day(row['issue']);phase=(issue-moon).days
        # Current target_first enters only the output ledger and scoring below.
        result={k:row[k] for k in ['site_id','country','site','subsite','season','freeze_date','moon','issue','target','cue','target_first','status']}
        result.update(params)
        for method,bw,alpha,beta in [('original',1.,0.,0.),('tuned_calendar',params['bandwidth'],0.,0.),
                ('tuned_cue',params['bandwidth'],params['alpha'],params['beta'])]:
            pdf=mix_pdf(targets,joint,moon.month,phase,bw,alpha,beta)
            result.update({method+'_'+k:v for k,v in summary(pdf,moon).items()})
            if row['target_first']:
                true=(day(row['target_first'])-moon).days
                result[method+'_bits']=-math.log2(pdf[true+15])
        assert result['original_night']==day(row['target_only_night'])
        out.append(result)
    paired=[r for r in out if r['status']=='advance']
    def err(r,m):return abs((r[m+'_night']-day(r['target_first'])).days)
    report=dict(study=label,issues=len(out),paired=len(paired),fits=len(cache),
        selected_parameters=dict(Counter(f"bw={r['bandwidth']},a={r['alpha']},b={r['beta']}" for r in paired)),
        selection=dict(Counter(r['selection'] for r in paired)))
    for method in ['original','tuned_calendar','tuned_cue']:
        delta=[err(r,method)-err(r,'tuned_calendar') for r in paired]
        report[method]=dict(mae=mean(err(r,method) for r in paired),bits=mean(r[method+'_bits'] for r in paired),
            wins=sum(d<0 for d in delta),ties=delta.count(0),losses=sum(d>0 for d in delta))
    write_csv('tuned_'+label+'_forecasts.csv',out)
    return report

def main():
    cycles,firsts,sites,audit=source_cycles()
    csd=ledger('results/community/csd/forecasts.csv')
    result={'csd':evaluate(csd,firsts,sites,'csd')}
    tw=ledger('results/community/taiwan/forecasts.csv')
    positive,visits,_=taiwan_source(firsts,sites,tw)
    ids={r['site_id'] for r in tw}
    all_firsts={k:v.copy() for k,v in firsts.items() if k[0] in ids}
    for key in visits:all_firsts.setdefault(key,{})
    for (s,m,sp),ds in positive.items():all_firsts.setdefault((s,m),{})[sp]=min(ds)
    result['taiwan']=evaluate(tw,all_firsts,sites,'taiwan',freeze_by=date(2016,12,17))
    (HERE/'tuned_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
