"""Independent reconstruction of R8's observed and nondetected Taiwan trials.

Fits a frozen pre-2017 empirical kernel model without importing upstream code.
Adds visit/cycle bootstrap uncertainty and an explicit sensitivity for a positive
source record missing from the survey grid. No unlisted zeros are scored.
"""
import csv, io, itertools, json, math, random
from collections import Counter,defaultdict
from datetime import date,datetime,timedelta
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import ephem,openpyxl
from audit import D,HERE,CACHE,fetch,ledger,write_csv,MANIFEST

TAXA=['Acropora gemmifera','Acropora hyacinthus','Dipsastraea speciosa','Favites pentagona']
REEFS=['Dabaisha','Gonggan']
MODELS=['local_rate','lunar','lunar_effort','lunar_effort_cues']

def fullmoon(year,month):
    return (ephem.next_full_moon(datetime(year,month,1)-timedelta(hours=8)).datetime()+timedelta(hours=8)).date()

def sources():
    base='https://static-content.springer.com/esm/art%3A10.1007%2Fs00338-023-02349-9/MediaObjects/'
    xls=fetch(base+'338_2023_2349_MOESM2_ESM.xlsx','taiwan.xlsx','a45e678ce0177c5e2a865ca08252eed11f49067ba8bef743bdd1099f885693a4')
    doc=fetch(base+'338_2023_2349_MOESM1_ESM.docx','taiwan.docx','7ecaa188b03a88c0c3f620275aa12b8acdad078ca0f81ada29ebe0507ae10d2f')
    positives=defaultdict(set)
    book=openpyxl.load_workbook(io.BytesIO(xls),read_only=True,data_only=True)
    for sheet in book:
        rows=list(sheet.values);taxon=rows[0][0];assert taxon in TAXA
        for r in rows[3:]:
            if not r[0]:continue
            reef,dt,year,month,phase,minutes,n=r[:7]
            moon=dt.date()-int(phase)*D
            assert reef in REEFS and n>0
            positives[reef,moon,dt.date()].add(taxon)
    book.close()
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with ZipFile(io.BytesIO(doc)) as archive:root=ET.fromstring(archive.read('word/document.xml'))
    table,=root.findall('.//w:tbl',ns)
    grid=[[''.join(t.text or '' for t in cell.findall('.//w:t',ns)).strip() for cell in row.findall('w:tc',ns)] for row in table.findall('w:tr',ns)]
    columns=[(m,p) for m,n in [(4,12),(5,12),(6,8)] for p in range(n)]
    assert grid[2][2:]==['FM' if p==0 else str(p) for m,p in columns]
    visits=set()
    for row in grid[3:]:
        if row[0]:year=int(row[0])
        reef={'North':'Gonggan','South':'Dabaisha'}[row[1]]
        for (month,phase),value in zip(columns,row[2:],strict=True):
            if value:
                assert value=='●'
                moon=fullmoon(year,month)
                visits.add((reef,moon,moon+phase*D))
    return dict(positives),visits

def roster(positives):
    firsts=defaultdict(dict)
    for (reef,moon,night),taxa in positives.items():
        if night.year>=2017:continue
        for taxon in taxa:
            key=(reef,moon)
            firsts[key][taxon]=min(firsts[key].get(taxon,night),night)
    history=defaultdict(list)
    for (reef,moon),values in firsts.items():
        for target,cue in itertools.permutations(sorted(values),2):
            history[reef,target,cue].append((moon.year,values[cue]<values[target]))
    output=defaultdict(list)
    for (reef,target,cue),rows in sorted(history.items()):
        if len({y for y,_ in rows})>=2 and any(lead for _,lead in rows):output[reef,target].append(cue)
    return output

def grid_rows(positives,visits,cues):
    output=[]
    for year in range(2010,2021):
        for month,nights in [(4,12),(5,12),(6,8)]:
            moon=fullmoon(year,month)
            for reef in REEFS:
                firsts={};nvisits=0
                for phase in range(nights):
                    night=moon+phase*D
                    today=positives.get((reef,moon,night),set())
                    for target in TAXA:
                        if target in firsts:continue
                        eligible=cues.get((reef,target),[])
                        states=tuple(0 if c not in firsts else 1 if firsts[c]==night-D else 2 for c in eligible)
                        output.append(dict(site=reef,moon=moon,night=night,issue=night-D,phase=phase,year=year,month=month,
                            target=target,previous_visits=nvisits,cues=tuple(eligible),states=states,
                            surveyed=(reef,moon,night) in visits,observed=int(target in today)))
                    for species in today:firsts.setdefault(species,night)
                    nvisits+=int((reef,moon,night) in visits or bool(today))
    return output

def predict(row,sample):
    parent=(sum(r['observed'] for r in sample)+.5)/(len(sample)+1)
    lunar=[2.**(-abs(r['phase']-row['phase'])-abs(r['month']-row['month'])) for r in sample]
    effort=[w*2.**(-abs(min(2,r['previous_visits'])-min(2,row['previous_visits']))) for r,w in zip(sample,lunar)]
    cueweights=effort.copy()
    if any(row['states']):
        cueweights=[w*2.**(-sum(a!=b for a,b in zip(row['states'],r['states'],strict=True))) for r,w in zip(sample,effort)]
        factor=sum(effort)/sum(cueweights)
        cueweights=[w*factor for w in cueweights]
    output={'local_rate':parent}
    for method,weights in zip(MODELS[1:],[lunar,effort,cueweights]):
        output[method]=(2*parent+sum(w*r['observed'] for w,r in zip(weights,sample)))/(2+sum(weights))
    return output

def metrics(rows):
    result=dict(trials=len(rows),positives=sum(r['observed'] for r in rows),visits=len({(r['site'],r['night']) for r in rows}))
    for m in MODELS:
        result[m+'_brier']=mean((r[m]-r['observed'])**2 for r in rows)
        result[m+'_expected']=sum(r[m] for r in rows)
        result[m+'_bits']=mean(-math.log2(r[m] if r['observed'] else 1-r[m]) for r in rows)
    result['cue_minus_effort_brier']=result['lunar_effort_cues_brier']-result['lunar_effort_brier']
    return result

def bootstrap(rows,unit):
    blocks=defaultdict(list)
    for r in rows:
        k=(r['site'],r['night']) if unit=='visit' else (r['site'],r['moon']) if unit=='cycle' else r['year']
        blocks[k].append((r['lunar_effort_cues']-r['observed'])**2-(r['lunar_effort']-r['observed'])**2)
    blocks=[(sum(v),len(v)) for _,v in sorted(blocks.items())]
    rng=random.Random(20261210);draws=[]
    for _ in range(20000):
        draw=rng.choices(blocks,k=len(blocks))
        draws.append(sum(s for s,n in draw)/sum(n for s,n in draw))
    draws.sort()
    return dict(unit=unit,clusters=len(blocks),low=draws[499],high=draws[19499])

def main():
    positives,visits=sources();cues=roster(positives)
    rows=grid_rows(positives,visits,cues)
    historical=defaultdict(list)
    for row in rows:
        if row['year']<=2016 and row['surveyed']:historical[row['site'],row['target']].append(row)
    test=[r for r in rows if r['year']>=2017]
    for r in test:
        sample=historical[r['site'],r['target']]
        assert sample and max(s['night'] for s in sample)<r['issue']
        r.update(predict(r,sample))
        r['training_trials']=len(sample)
    published=ledger('results/survey_risk/nightly_predictions.csv')
    compare={(r['site'],r['night'],r['target']):r for r in published}
    assert len(compare)==len(test)
    for r in test:
        expected=compare[r['site'],str(r['night']),r['target']]
        for field in ['moon','phase','year','month','issue','previous_visits','surveyed','training_trials']:
            assert str(r[field])==expected[field],(field,r,expected)
        assert '|'.join(map(str,r['states']))==expected['states']
        assert '|'.join(r['cues'])==expected['cues']
        if r['surveyed'] or r['observed']:assert r['observed']==int(expected['observed'])
        else:assert expected['observed']==''
        for m in MODELS:assert math.isclose(r[m],float(expected[m]),abs_tol=1e-14)
    checked=[r for r in test if r['surveyed']]
    after=[r for r in checked if any(r['states'])]
    report={'reconstructed_heldout_rows':len(test),'training_trials':sum(map(len,historical.values())),
        'all':metrics(checked),'after_cue':metrics(after),
        'uncertainty_after_cue':[bootstrap(after,u) for u in ['visit','cycle','year']],
        'by_reef_after_cue':{reef:metrics([r for r in after if r['site']==reef]) for reef in REEFS},
        'unlisted_positive_rows':[{'site':r['site'],'night':str(r['night']),'species':r['target']} for r in test if not r['surveyed'] and r['observed']],
        'manifest':MANIFEST}
    (HERE/'risk_results.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ['manifest','by_reef_after_cue']},indent=2))

if __name__=='__main__':main()
