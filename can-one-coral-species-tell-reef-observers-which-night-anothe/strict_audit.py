"""Independently reconstruct the original one-pair empirical-lag forecasts (R1/R2)."""
import json,math
from collections import defaultdict
from datetime import date
from fractions import Fraction
from statistics import mean
from audit import HERE,D,day,ledger,source_cycles,landaa_source,season,training,matched_width

def selected(past):
    targets=defaultdict(list);pairs=defaultdict(list)
    for moon,year,firsts in past:
        for target,night in firsts.items():
            targets[target].append((night-moon).days)
            for cue,d in firsts.items():
                if cue!=target:pairs[target,cue].append((year,(night-d).days))
    chosen={}
    for (target,cue),history in sorted(pairs.items()):
        positive=[(y,lag) for y,lag in history if lag>0]
        years={y for y,lag in positive}
        if len(years)<2 or len(positive)*2<=len(history):continue
        rank=(-len(years),-len({y for y,lag in history}),-Fraction(len(positive),len(history)),cue)
        item=dict(cue=cue,rank=rank,target_phases=targets[target],lags=[lag for y,lag in positive])
        if target not in chosen or rank<chosen[target]['rank']:chosen[target]=item
    return chosen

def quantile(values,q):
    return sorted(values)[max(0,math.ceil(len(values)*q)-1)]

def replay(firsts,sites,rows,first_test=None,freeze_by=None):
    published={(r['site_id'],r['moon'],r['target']):r for r in rows}
    reconstructed={};fits={};date_fields=0
    for (s,moon),current in sorted(firsts.items()):
        year=season(moon,sites[int(s)])
        if first_test and year<first_test:continue
        freeze=date(year,7 if sites[int(s)]['Latitude']<0 else 1,1)-15*D
        if freeze_by:freeze=min(freeze,freeze_by)
        if (s,freeze) not in fits:fits[s,freeze]=selected(training(firsts,sites,s,freeze))
        for target,fit in fits[s,freeze].items():
            cue=fit['cue'];t=current.get(target);c=current.get(cue)
            issue=c if c and c<moon+14*D and (not t or c<t) else None
            status=('advance' if t else 'issued_target_unrecorded') if issue else ('horizon_closed' if c else 'neither_recorded') if not t else 'cue_unrecorded' if not c else 'same_night' if t==c else 'target_before_cue'
            key=s,str(moon),target
            reconstructed[key]=(issue,status)
            assert key in published,('missing policy-cycle',key)
            row=published[key]
            assert day(row['freeze_date'])==freeze and row['cue']==cue
            assert day(row['target_first'])==t and day(row['issue'])==issue and row['status']==status
            if issue:
                phase=(issue-moon).days
                calendar=[p for p in fit['target_phases'] if p>phase] or [phase+1]
                delays=[min(14,phase+lag) for lag in fit['lags']]
                for method,values in [('calendar',calendar),('cue',delays)]:
                    for field,q in [('night',.5),('lo',.1),('hi',.9)]:
                        assert day(row[method+'_'+field])==moon+quantile(values,q)*D
                        date_fields+=1
    assert len(published)==len(rows) and set(published)==set(reconstructed)
    paired=[r for r in rows if r['status']=='advance']
    result=dict(policy_cycles=len(rows),eligible_targets=sum(bool(r['target_first']) for r in rows),
        issues=sum(bool(r['issue']) for r in rows),paired=len(paired),date_fields_verified=date_fields,
        eligible_denominator_verified=True)
    if paired:
        errors={m:[abs((day(r[m+'_night'])-day(r['target_first'])).days) for r in paired] for m in ['calendar','cue']}
        diffs=[a-b for a,b in zip(errors['cue'],errors['calendar'])]
        result.update(calendar_mae=mean(errors['calendar']),cue_mae=mean(errors['cue']),delta=mean(diffs),
            wins=sum(d<0 for d in diffs),ties=diffs.count(0),losses=sum(d>0 for d in diffs),
            calendar_width80=matched_width(rows,'calendar'),cue_width80=matched_width(rows,'cue'))
    return result

def main():
    _,firsts,sites,_=source_cycles()
    result={'csd':replay(firsts,sites,ledger('results/csd/forecasts.csv'))}
    _,landaa,lsites=landaa_source(ledger('results/community/landaa/forecasts.csv'),return_data=True)
    result['maldives']=replay(landaa,lsites,ledger('results/maldives/forecasts.csv'),first_test=2024,freeze_by=date(2023,12,17))
    fixed=ledger('results/csd/forecasts.csv')
    broad=ledger('results/community/csd/forecasts.csv')
    eligible={(r['site_id'],r['moon'],r['target']) for r in fixed if r['target_first']}
    result['same_roster_reach']=dict(eligible=len(eligible),
        broad_advance=sum(r['status']=='advance' and (r['site_id'],r['moon'],r['target']) in eligible for r in broad),
        any_earlier_species=sum(any(d<firsts[s,day(m)][t] for sp,d in firsts[s,day(m)].items() if sp!=t) for s,m,t in eligible))
    (HERE/'strict_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
