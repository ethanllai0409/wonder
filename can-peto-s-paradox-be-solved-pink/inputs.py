"""Rebuild all species inputs, including path-incidence representation of the tree."""
import csv, io, json, hashlib, re, urllib.request
from pathlib import Path
import numpy as np
from Bio import Phylo

HERE=Path(__file__).resolve().parent
def fetch(folder):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    for item in json.loads((HERE/'sources.json').read_text()):
        f=folder/item['name']
        b=f.read_bytes() if f.exists() else urllib.request.urlopen(item['url'],timeout=60).read()
        assert hashlib.sha256(b).hexdigest()==item['sha256'], f
        if not f.exists(): f.write_bytes(b)

class Data:
    def __init__(self, folder, endpoint, adjust=(), exclude=()):
        folder=Path(folder)
        mort=endpoint=='mortality'
        self.endpoint=endpoint
        with (folder/('mortality.csv' if mort else 'prevalence.csv')).open() as f:
            rows={r['Species']:r for r in csv.DictReader(f) if mort or r['Class']=='Mammalia'}
        if not mort:
            with (folder/'compton.csv').open(encoding='utf-8-sig') as f:
                traits={r['Species']:r for r in csv.DictReader(f)}
            for name,r in rows.items():
                c=traits[name]
                r['gestation']=c['Gestation(months)']
                r['longevity']=c['max_longevity(months)']
                r['order']=c['Orders']
                assert all(float(r[k])==float(c[v]) for k,v in
                    [('mal','Malignant'),('neo','NeoplasiaWithDenominators'),('rec','RecordsWithDenominators')])
            rows={s:r for s,r in rows.items() if all(float(r[k])>0 for k in adjust if k in ('gestation','longevity'))
                  and (endpoint!='fraction' or float(r['neo'])>0)}
        if mort:
            raw=(folder/'mortality.tre').read_text().split('TREE 1 =')[1].split(';')[0]
            t=Phylo.read(io.StringIO(re.sub(r'\[.*?\]','',raw)+';'),'newick')
        else:
            t=Phylo.read(str(folder/'prevalence.nex'),'nexus')
        tips={v.name:v for v in t.get_terminals()}
        self.missing=sorted(set(rows)-set(tips))
        self.names=sorted(set(rows).intersection(tips).difference(exclude))
        leaves=[tips[k] for k in self.names]
        def col(k):return np.array([float(rows[s][k]) for s in self.names])
        if mort:
            self.y,self.n=col('Neoplasia'),col('knownDeaths')
            assert np.allclose(self.y/self.n,col('CMR'))
            mass=np.log10((col('FemaleMeanMass')+col('MaleMeanMass'))/2)
            extras={'life':np.log10(col('lifeexp')),'coverage':np.log10(self.n/col('Deaths'))}
        else:
            self.y,self.n=col('mal'),col('rec')
            mass=col('log_bm')/np.log(10)-3
            if endpoint=='neoplasia':self.y=col('neo')
            if endpoint=='fraction':self.n=col('neo')
            extras={'path':col('log_pl')/np.log(10)}
            for k in ('gestation','longevity'):
                if k in adjust:extras[k]=np.log10(col(k))
        self.orders=np.array([rows[s]['order'] for s in self.names])
        assert np.all((self.y>=0)&(self.n>0)&(self.y<=self.n))
        self.mass=mass
        self.X=np.column_stack([np.ones(len(mass)),mass-mass.mean()]+
            [extras[k]-extras[k].mean() for k in adjust])
        # Preserve the original root, including branches shared by all retained tips.
        self.paths=[t.get_path(v) for v in leaves]
        edges=list(dict.fromkeys(v for path in self.paths for v in path))
        self.length={v:float(v.branch_length or 0) for v in edges}
        assert min(self.length.values())>=0
        B=np.array([[np.sqrt(self.length[v]) if v in path else 0 for v in edges]
                    for path in self.paths])
        self.depth=(B*B).sum(1)
        B/=np.sqrt(self.depth[:,None])
        self.C=B@B.T
        assert np.allclose(np.diag(self.C),1)
        self.root=t.root
        self.leaves=leaves

if __name__=='__main__':
    import sys
    fetch(sys.argv[1])
    for endpoint in ('mortality','malignancy'):
        d=Data(sys.argv[1],endpoint)
        print(endpoint,len(d.y),d.y.sum(),d.n.sum(),d.missing,d.depth.min(),d.depth.max())

