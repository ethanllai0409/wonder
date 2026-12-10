"""Independent, source-pinned replication of Wonder coral results R6, R9, R10.

No upstream Python is executed or imported. Public ledgers are inputs, not truth:
the source workbook is independently filtered and every CSD forecast is rebuilt.
"""
from __future__ import annotations
import argparse, csv, hashlib, io, itertools, json, math, random, re
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta
from pathlib import Path
from statistics import mean, median
from urllib.request import urlopen, Request
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from fractions import Fraction

COMMIT = '1cae81ae6ad7403598b97854f9cd2b10fd19fc47'
FOLDER = 'can-one-coral-species-tell-reef-observers-which-night-anothe'
BASE = f'https://raw.githubusercontent.com/byrohan/wonder/{COMMIT}/{FOLDER}/'
SOURCE = 'https://ndownloader.figshare.com/files/25048202'
SOURCE_HASH = 'a771879c77c7d360d891c77bb752b130165afac6c10cbba7d73c4d029147b5c0'
D = timedelta(days=1)
PHASE = range(-15, 15)
HERE = Path(__file__).resolve().parent
CACHE = HERE / '.cache'
MANIFEST = {}

def fetch(url, name, expected=None):
    CACHE.mkdir(exist_ok=True)
    path = CACHE / name
    if not path.exists():
        with urlopen(Request(url, headers={'User-Agent':'Wonder-independent-replication'}), timeout=90) as f:
            content = f.read()
        path.write_bytes(content)
    content = path.read_bytes()
    digest = hashlib.sha256(content).hexdigest()
    if expected and digest != expected:
        raise ValueError(f'Source hash mismatch: {name}')
    MANIFEST[name] = dict(url=url, sha256=digest, bytes=len(content))
    return content

def ledger(relative):
    return list(csv.DictReader(io.StringIO(fetch(BASE+relative, relative.replace('/','__')).decode('utf-8-sig'))))

def day(value):
    return date.fromisoformat(value) if value else None

def write_csv(name, rows):
    rows = list(rows)
    with (HERE / name).open('w', newline='', encoding='utf-8') as f:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        writer = csv.DictWriter(f, keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def source_cycles():
    import openpyxl, ephem
    raw = fetch(SOURCE, 'CSD_Tables.xlsx', SOURCE_HASH)
    wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    def table(name):
        rows = iter(wb[name].values)
        columns = next(rows)
        return [dict(zip(columns, row)) for row in rows]
    species = {r['Coral_ID']:r for r in table('tblCoralSpecies')}
    sites = {r['Subsite_ID']:r for r in table('tblSitesForSpawningObservations')}
    obs = table('tblSpawningObservations')
    joined = {r['Obs_ID']:r for r in table('SpawningObservationsBySite')}
    wb.close()
    cycles = defaultdict(lambda:defaultdict(set))
    audit = Counter(source_records=len(obs))
    moon_cache = {}
    retained = set()
    for row in obs:
        taxon, loc = species[row['Coral_ID']], sites[row['Subsite_ID']]
        for k in ('Date','Genus','Species','Situation','DoNFM','DoSRtNFM'):
            assert row[k] == joined[row['Obs_ID']][k]
        genus, epithet = taxon['Current_Genus'].strip(), taxon['Current_Species'].strip()
        assert (genus,epithet) == (row['Genus'].strip(),row['Species'].strip())
        night = datetime.strptime(row['Date'],'%d/%m/%Y').date()
        moon = row['DoNFM'].date()
        assert (night-moon).days == row['DoSRtNFM']
        if row['Situation'].strip().lower() != 'in situ': continue
        audit['in_situ'] += 1
        if row['O_n'].strip() or taxon['O_n'].strip(): continue
        if not re.fullmatch('[A-Z][a-z]+',genus) or not re.fullmatch('[a-z]+',epithet): continue
        mk = moon,row['Timezone']
        if mk not in moon_cache:
            instant = ephem.next_full_moon(datetime.combine(moon-3*D,datetime.min.time())).datetime()
            moon_cache[mk] = (instant+timedelta(hours=row['Timezone'])).date()
        if moon_cache[mk] != moon: continue
        if re.search(r'\b(traps?|inference|inferred)\b',row['Comments'],re.I): continue
        if row['Gamete_release'].strip().lower() == 'not recorded': continue
        audit['retained_source_observations'] += 1
        s = str(row['Subsite_ID'])
        name = genus+' '+epithet
        cycles[s,moon][name].add(night)
        retained.add((s,moon,name,night))
    audit.update(distinct_species_nights=len(retained),cycles=len(cycles),subsites=len({s for s,_ in cycles}))
    public = ledger('results/csd/recorded_nights.csv')
    expected = {(r['site_id'],day(r['moon']),r['species'],day(r['night'])) for r in public}
    assert retained == expected, f'Raw source and released night ledger differ: {len(retained ^ expected)}'
    firsts = {k:{sp:min(ds) for sp,ds in species.items()} for k,species in cycles.items()}
    return cycles,firsts,sites,dict(audit)

def season(moon, loc):
    return moon.year-int(loc['Latitude']<0 and moon.month<7)

def training(firsts, sites, site, freeze):
    return [(moon,season(moon,sites[int(site)]),values) for (s,moon),values in sorted(firsts.items())
            if s==site and moon+14*D<freeze]

def weighted(records, month):
    counts = Counter(y for _,y,_ in records)
    return [(1/(1+(min(abs(m.month-month),12-abs(m.month-month))/2)**2))/counts[y] for m,y,_ in records]

def density(centers, weights):
    # Independent matrix formulation: normalize each donor on the full cycle.
    terms=[]
    for center,w in zip(centers,weights):
        component=[2.**(-abs(p-center)) for p in PHASE]
        z=sum(component)
        terms.append([w*v/z for v in component])
    total=sum(weights)
    return [sum(col)/total for col in zip(*terms)]

def dates_from_pdf(pdf, moon, issue):
    masked=[p if moon+i*D>issue else 0 for i,p in zip(PHASE,pdf)]
    z=sum(masked)
    result={}
    acc=0
    for phase,p in zip(PHASE,masked):
        acc+=p/z
        for key,q in [('lo',.1),('night',.5),('hi',.9)]:
            if key not in result and acc>=q: result[key]=moon+phase*D
    return result

def historical_cues(past):
    pairs=defaultdict(list)
    for moon,year,values in past:
        for target,cue in itertools.permutations(sorted(values),2):
            pairs[target,cue].append((year,values[cue]<values[target]))
    ranks={}
    for (t,c),rows in pairs.items():
        years={y for y,_ in rows}
        leads=[y for y,yes in rows if yes]
        if len(years)>=2 and leads:
            ranks[t,c]=(-len(set(leads)),-len(years),-len(leads)/len(rows),c)
    return ranks

def rebuild(row,past,first):
    target, cue = row['target'],row['cue']
    moon,issue = day(row['moon']),day(row['issue'])
    donors=[(m,y,v) for m,y,v in past if target in v]
    wt=weighted(donors,moon.month)
    phases=[(v[target]-m).days for m,_,v in donors]
    base=density(phases,wt)
    result={'target_only':dates_from_pdf(base,moon,issue)}
    # Single-cue mixture, with regression ridge and shrinkage fixed by upstream policy.
    joint=[(m,y,v) for m,y,v in donors if cue in v]
    wj=weighted(joint,moon.month)
    cp=[(v[cue]-m).days for m,_,v in joint]
    tp=[(v[target]-m).days for m,_,v in joint]
    z=sum(wj)
    xc=sum(w*p for w,p in zip(wj,cp))/z
    xt=sum(w*p for w,p in zip(wj,tp))/z
    cov=sum(w*(c-xc)*(t-xt) for w,c,t in zip(wj,cp,tp))
    var=sum(w*(c-xc)**2 for w,c in zip(wj,cp))
    beta=max(0,min(1,cov/(var+4)))
    n=len({y for _,y,_ in joint}); a=n/(n+4)
    for name,b in [('calendar',0),('cue',beta)]:
        pdf=density([t+b*((issue-moon).days-c) for t,c in zip(tp,cp)],wj)
        result[name]=dates_from_pdf([(1-a)*p+a*q for p,q in zip(base,pdf)],moon,issue)
    seen={s:(d-moon).days for s,d in first.items() if d<=issue}
    supported={s for s in seen if len({y for _,y,v in donors if s in v})>=2}
    shifts=[]; cw=[]
    for (m,y,v),w in zip(donors,wt):
        delta=[seen[s]-(v[s]-m).days for s in supported if s in v and v[s]<v[target]]
        n=len(delta)
        shifts.append((median(delta) if delta else 0)*n/(n+2))
        cw.append(w*(1+n/max(1,len(supported))))
    result['community_identity']=dates_from_pdf(density(phases,cw),moon,issue)
    result['community_shift']=dates_from_pdf(density([p+s for p,s in zip(phases,shifts)],cw),moon,issue)
    return result

def verify_csd(firsts, sites, rows, freeze_by=None, first_test=None, targets=None):
    cache={}; forecast_fields=0; issue_rows=0
    # Reconstruct the entire eligible denominator, including cycles with no issue.
    expected=set()
    for (s,moon),current in sorted(firsts.items()):
        year=season(moon,sites[int(s)])
        if first_test and year<first_test:continue
        freeze=date(year,7 if sites[int(s)]['Latitude']<0 else 1,1)-15*D
        if freeze_by:freeze=min(freeze,freeze_by)
        key=s,freeze
        if key not in cache:
            past=training(firsts,sites,s,freeze)
            cache[key]=past,historical_cues(past)
        eligible={t for t,c in cache[key][1]}
        for t in eligible:
            if targets is None or t in targets:expected.add((s,str(moon),t))
    actual={(r['site_id'],r['moon'],r['target']) for r in rows}
    assert len(actual)==len(rows), 'Duplicate policy-cycle rows'
    assert actual==expected, f'Eligible policy-cycle denominator mismatch: missing {len(expected-actual)}, extra {len(actual-expected)}'
    for row in rows:
        s,moon=row['site_id'],day(row['moon'])
        loc=sites[int(s)]
        year=int(row['season'])
        freeze=date(year,7 if loc['Latitude']<0 else 1,1)-15*D
        if freeze_by: freeze=min(freeze,freeze_by)
        assert day(row['freeze_date'])==freeze
        key=s,freeze
        if key not in cache:
            past=training(firsts,sites,s,freeze)
            cache[key]=past,historical_cues(past)
        past,ranks=cache[key]
        assert all(m+14*D<freeze for m,_,_ in past)
        target=row['target']
        roster=sorted([c for t,c in ranks if t==target],key=lambda c:ranks[target,c])
        assert len(roster)==int(row['candidate_cues'])
        current=firsts[s,moon]
        assert day(row['target_first'])==current.get(target)
        possible=[(current[c],ranks[target,c],c) for c in roster if c in current and current[c]<moon+14*D
                  and (target not in current or current[c]<current[target])]
        if not possible:
            assert not row['issue']
            cue_dates=[current[c] for c in roster if c in current]
            true=current.get(target)
            status=('neither_recorded' if not cue_dates else 'horizon_closed') if not true else 'cue_unrecorded' if not cue_dates else 'same_night' if min(cue_dates)==true else 'target_before_cue'
            assert row['status']==status
            continue
        issue,_,cue=min(possible)
        assert day(row['issue'])==issue and row['cue']==cue
        assert row['status']==('advance' if target in current else 'issued_target_unrecorded')
        issue_rows+=1
        predicted=rebuild(row,past,current)
        for method,fields in predicted.items():
            for field,d in fields.items():
                assert day(row[method+'_'+field])==d,(s,moon,target,method,field)
                forecast_fields+=1
    return dict(policy_cycles=len(rows),eligible_denominator_verified=True,training_fits=len(cache),issued=issue_rows,independently_rebuilt_date_fields=forecast_fields)

def taiwan_source(csd_firsts,sites,rows):
    import openpyxl,ephem
    base='https://static-content.springer.com/esm/art%3A10.1007%2Fs00338-023-02349-9/MediaObjects/'
    excel=fetch(base+'338_2023_2349_MOESM2_ESM.xlsx','taiwan.xlsx','a45e678ce0177c5e2a865ca08252eed11f49067ba8bef743bdd1099f885693a4')
    word=fetch(base+'338_2023_2349_MOESM1_ESM.docx','taiwan.docx','7ecaa188b03a88c0c3f620275aa12b8acdad078ca0f81ada29ebe0507ae10d2f')
    ids={r['subsite']:r['site_id'] for r in rows}
    wb=openpyxl.load_workbook(io.BytesIO(excel),read_only=True,data_only=True)
    releases=defaultdict(set)
    n=0
    for sheet in wb:
        values=list(sheet.values)
        species=values[0][0]
        for record in values[3:]:
            if not record[0] or record[1].year<2017:continue
            reef,dt,year,month,phase,minutes,count=record[:7]
            assert dt.year==year and count>0
            night=dt.date(); moon=night-int(phase)*D
            # Independently check each published lunar phase at UTC+8.
            instant=ephem.next_full_moon(datetime.combine(moon-3*D,datetime.min.time())).datetime()+timedelta(hours=8)
            assert instant.date()==moon
            releases[ids[reef],moon,species].add(night)
            n+=1
    wb.close()
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(io.BytesIO(word)) as z: root=ET.fromstring(z.read('word/document.xml'))
    tables=root.findall('.//w:tbl',ns); assert len(tables)==1
    grid=[]
    for tr in tables[0].findall('w:tr',ns):
        grid.append([''.join(t.text or '' for t in tc.findall('.//w:t',ns)).strip() for tc in tr.findall('w:tc',ns)])
    month_phases=[(m,p) for m,nights in [(4,12),(5,12),(6,8)] for p in range(nights)]
    assert grid[2][2:]==['FM' if p==0 else str(p) for m,p in month_phases]
    visits=defaultdict(set)
    for record in grid[3:]:
        if record[0]:year=int(record[0])
        if year<2017:continue
        reef={'North':'Gonggan','South':'Dabaisha'}[record[1]]
        for (month,phase),value in zip(month_phases,record[2:],strict=True):
            assert value in ('','●')
            if value:
                instant=ephem.next_full_moon(datetime(year,month,1)-timedelta(hours=8)).datetime()
                moon=(instant+timedelta(hours=8)).date()
                visits[ids[reef],moon].add(moon+phase*D)
    firsts={k:v.copy() for k,v in csd_firsts.items() if k[0] in ids.values()}
    for k in visits:firsts.setdefault(k,{})
    for (s,m,sp),ds in releases.items():firsts.setdefault((s,m),{})[sp]=min(ds)
    focal={'Acropora gemmifera','Acropora hyacinthus','Dipsastraea speciosa','Favites pentagona'}
    replay=verify_csd(firsts,sites,rows,freeze_by=date(2016,12,17),first_test=2017,targets=focal)
    return releases,visits,dict(positive_species_dates=n,listed_reef_visits=sum(map(len,visits.values())),independent_replay=replay)

def landaa_source(rows, return_data=False):
    import ephem,openpyxl
    old=fetch('https://pmc-oa-opendata.s3.amazonaws.com/PMC10621594.1/peerj-11-16315-s001.csv','monfared.csv',
        '7146fc32036e2f2de1a76354d49bdb2f14819f360417550d399a0502428bbd20')
    new=fetch('https://ndownloader.figshare.com/files/58241500','errington.xlsx',
        '895934b77fabf20bc08b7e27a5bfdbd42535868be496e5e4efd61c96ebe1b6d0')
    book=openpyxl.load_workbook(CACHE/'CSD_Tables.xlsx',read_only=True,data_only=True)
    grid=iter(book['tblCoralSpecies'].values);cols=next(grid)
    taxa=[dict(zip(cols,r)) for r in grid];book.close()
    known={r['Current_Species'].strip() for r in taxa if r['Current_Genus'].strip()=='Acropora' and not r['O_n'].strip()}
    raw_old=list(csv.DictReader(io.StringIO(old.decode('latin1'))))
    book=openpyxl.load_workbook(io.BytesIO(new),read_only=True,data_only=True)
    grid=iter(book['Sheet1'].values);cols=next(grid)
    raw_new=[dict(zip(cols,r)) for r in grid];book.close()
    cycles=defaultdict(lambda:defaultdict(set))
    for r in raw_old+raw_new:
        if not r.get('Year'):continue
        if r.get('Atoll','Baa').strip()!='Baa' or r['Genus'].strip()!='Acropora':continue
        sp=r['Species'].strip()
        if not re.fullmatch('[a-z]+',sp) or sp not in known:continue
        if not re.fullmatch(r'\d{1,2}:\d{2}(:\d{2})?',str(r['Spawned_Male_Time']).strip()):continue
        night=datetime.strptime(str(int(r['Spawn_Date'])),'%Y%m%d').date()
        utc=datetime.combine(night,datetime.min.time())+timedelta(hours=7)
        moons=[(fn(utc).datetime()+timedelta(hours=5)).date() for fn in (ephem.previous_full_moon,ephem.next_full_moon)]
        moon=min(moons,key=lambda m:(abs((m-night).days),-m.toordinal()))
        cycles['1',moon]['Acropora '+sp].add(night)
    firsts={k:{s:min(ds) for s,ds in taxa.items()} for k,taxa in cycles.items()}
    sites={1:{'Latitude':5.2862}}
    replay=verify_csd(firsts,sites,rows,freeze_by=date(2023,12,17),first_test=2024)
    result=dict(independent_replay=replay,source_species_nights=sum(len(ds) for taxa in cycles.values() for ds in taxa.values()),cycles=len(cycles))
    return (result,firsts,sites) if return_data else result

def error(row,method):
    return abs((day(row[method+'_night'])-day(row['target_first'])).days)

def score(rows):
    paired=[r for r in rows if r['status']=='advance']
    output=dict(paired=len(paired),issues=sum(bool(r['issue']) for r in rows),eligible=sum(bool(r['target_first']) for r in rows))
    for method in ['target_only','calendar','cue','community_shift']:
        output[method+'_mae']=mean(error(r,method) for r in paired)
        diffs=[error(r,method)-error(r,'target_only') for r in paired]
        output[method+'_wins_ties_losses']=[sum(d<0 for d in diffs),diffs.count(0),sum(d>0 for d in diffs)]
    return output

def matched_width(rows, method, coverage=.8):
    paired=[r for r in rows if r['status']=='advance']
    points=[(0.,0.)]
    for radius in range(30):
        windows=[(max(day(r['issue'])+D,day(r[method+'_night'])-radius*D),
                  min(day(r['moon'])+14*D,day(r[method+'_night'])+radius*D),day(r['target_first'])) for r in paired]
        now=(mean(lo<=t<=hi for lo,hi,t in windows),mean((hi-lo).days+1 for lo,hi,t in windows))
        if now[0]>=coverage:
            prev=points[-1]
            mix=(coverage-prev[0])/(now[0]-prev[0])
            return prev[1]+mix*(now[1]-prev[1])
        points.append(now)

def uncertainty(rows):
    paired=[r for r in rows if r['status']=='advance']
    summaries=[]
    for method in ['cue','community_shift']:
        for unit in ['site','site_season','issue_visit']:
            def key(r):
                return (r['country'],r['site']) if unit=='site' else (r['country'],r['site'],r['season']) if unit=='site_season' else (r['site_id'],r['issue'])
            groups=defaultdict(list)
            for r in paired: groups[key(r)].append(error(r,method)-error(r,'target_only'))
            totals=[(sum(v),len(v)) for _,v in sorted(groups.items())]
            rng=random.Random(20261210)
            boot=[]
            for _ in range(20000):
                draw=rng.choices(totals,k=len(totals))
                boot.append(sum(s for s,n in draw)/sum(n for s,n in draw))
            boot.sort()
            sums=[sum(v) for v in groups.values()]
            nonzero=[v for v in sums if v]
            # Exact two-sided cluster sign-flip reference; descriptive, not a causal randomization test.
            observed=abs(sum(sums))
            extremes=sum(abs(sum(s*z for s,z in zip(nonzero,signs)))>=observed for signs in itertools.product([-1,1],repeat=len(nonzero)))
            p=extremes/(2**len(nonzero))
            summaries.append(dict(model=method,cluster=unit,clusters=len(groups),nonzero_clusters=len(nonzero),
                pooled_delta=mean(error(r,method)-error(r,'target_only') for r in paired),
                equal_cluster_delta=mean(mean(v) for v in groups.values()),
                bootstrap_low=boot[499],bootstrap_high=boot[19499],cluster_signflip_p=p))
    write_csv('uncertainty.csv',summaries)
    jack=[]
    for method in ['cue','community_shift']:
        for unit in ['site','season']:
            for value in sorted({r[unit] for r in paired}):
                keep=[r for r in paired if r[unit]!=value]
                jack.append(dict(model=method,omit_unit=unit,omitted=value,n=len(keep),
                    delta=mean(error(r,method)-error(r,'target_only') for r in keep)))
    write_csv('leave_one_out.csv',jack)
    return summaries

def brute_bounds(a,b,positive,negative):
    # Enumerate only unknown bits inside the union, independently of upstream feasibility logic.
    unknown=sorted((a|b)-positive-negative)
    outcomes=[]
    for bits in itertools.product([0,1],repeat=len(unknown)):
        complete=positive|{d for d,bit in zip(unknown,bits) if bit}
        outcomes.append(int(bool(b&complete))-int(bool(a&complete)))
    return min(outcomes),max(outcomes)

def bounds(rows, releases, visits):
    out=[]
    for rule in ['point','interval']:
        low=high=same=0
        for r in rows:
            if not r['issue']:continue
            def watch(method):
                lo=day(r[method+('_night' if rule=='point' else '_lo')])
                hi=day(r[method+('_night' if rule=='point' else '_hi')])
                return {lo+i*D for i in range((hi-lo).days+1)}
            a,b=watch('target_only'),watch('cue')
            positive=releases.get((r['site_id'],day(r['moon']),r['target']),set())
            negative=visits.get((r['site_id'],day(r['moon'])),set())-positive
            lower,upper=brute_bounds(a,b,positive,negative)
            low+=lower;high+=upper;same+=a==b
        out.append(dict(rule=rule,issues=sum(bool(r['issue']) for r in rows),identical=same,min_extra_hits=low,max_extra_hits=high))
    return out

def watches(rows):
    plans=ledger('results/watches/issued_windows.csv')
    reported=ledger('results/watches/workload.csv')
    result=[]
    fit_cache={}
    source={(r['site_id'],r['moon'],r['target']):r for r in rows}
    for plan in plans:
        row=source[plan['site_id'],plan['moon'],plan['target']]
        m=plan['method']; first=day(row['issue'])+D; last=day(row['moon'])+14*D
        if m=='next':
            lo,hi=first,min(last,first+(int(plan['window'])-1)*D)
        elif plan['window']=='raw':
            lo,hi=day(row[m+'_lo']),day(row[m+'_hi'])
        else:
            key=row['site_id'],row['freeze_date'],m
            if key not in fit_cache:
                eligible=[r for r in rows if r['status']=='advance' and day(r['moon'])+14*D<day(row['freeze_date'])]
                local=[r for r in eligible if r['site_id']==row['site_id']]
                sample=[];kind='published_quantiles'
                for name,candidates in [('subsite',local),('pooled',eligible)]:
                    if len({(r['site_id'],r['issue']) for r in candidates})>=4:
                        sample=candidates;kind=name;break
                counts=Counter((r['site_id'],r['issue']) for r in sample)
                radius=None
                if sample:
                    errors=defaultdict(Fraction)
                    for r in sample:errors[error(r,m)]+=Fraction(1,counts[r['site_id'],r['issue']])
                    mass=Fraction()
                    for e,w in sorted(errors.items()):
                        mass+=w
                        if mass>=Fraction(4,5)*(len(counts)+1):radius=e;break
                    assert radius is not None
                fit_cache[key]=(radius,kind,len(counts),len(sample))
            radius,kind,nvis,ntarg=fit_cache[key]
            assert plan['calibration']==kind
            assert int(plan['past_visits'])==nvis and int(plan['past_targets'])==ntarg
            assert (None if plan['radius']=='' else int(plan['radius']))==radius
            lo,hi=(day(row[m+'_lo']),day(row[m+'_hi'])) if radius is None else (max(first,day(row[m+'_night'])-radius*D),min(last,day(row[m+'_night'])+radius*D))
        assert (day(plan['lo']),day(plan['hi']))==(lo,hi),(plan,lo,hi)
    for reported_row in reported:
        group=[r for r in plans if r['method']==reported_row['method'] and r['window']==reported_row['window']]
        paired=[r for r in group if r['target_first']]
        hits=sum(r['lo']<=r['target_first']<=r['hi'] for r in paired)
        nights={(r['site_id'],r['moon'],day(r['lo'])+i*D) for r in group for i in range((day(r['hi'])-day(r['lo'])).days+1)}
        expected={'paired_hits':hits,'paired':len(paired),'issues':len(group),'distinct_planned_reef_nights':len(nights)}
        for key,value in expected.items(): assert value==int(reported_row[key]),(key,value,reported_row)
        assert all(not r['max_old_cycle_end'] or r['max_old_cycle_end']<r['freeze_date'] for r in group)
        result.append(dict(method=reported_row['method'],window=reported_row['window'],**expected))
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-source',action='store_true',help='Ledger-only diagnostic; omits raw-source reconstruction')
    args=parser.parse_args()
    csd=ledger('results/community/csd/forecasts.csv')
    result={'upstream_commit':COMMIT,'csd':score(csd),'matched_width_80':{m:matched_width(csd,m) for m in ['target_only','cue','community_shift']}}
    if not args.skip_source:
        cycles,firsts,sites,audit=source_cycles()
        result['source_audit']=audit
        result['independent_replay']=verify_csd(firsts,sites,csd)
        releases={(s,m,sp):ds for (s,m),taxa in cycles.items() for sp,ds in taxa.items()}
        result['csd_bounds']=bounds(csd,releases,{})
    result['watches']=watches(csd)
    tw=ledger('results/community/taiwan/forecasts.csv')
    result['taiwan']=score(tw)
    if not args.skip_source:
        releases,visits,validation=taiwan_source(firsts,sites,tw)
        result['taiwan_source_audit']=validation
        result['taiwan_bounds']=bounds(tw,releases,visits)
    landaa=ledger('results/community/landaa/forecasts.csv')
    result['landaa']=score(landaa)
    if not args.skip_source: result['landaa_source_audit']=landaa_source(landaa)
    result['uncertainty']=uncertainty(csd)
    result['input_manifest']=MANIFEST
    (HERE/'audit_results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['input_manifest','uncertainty']},indent=2))

if __name__=='__main__':main()
