"""Print compact tables for the four coupled runs or the split runs."""
import sys,csv,collections
from pathlib import Path
def summarize(name):
    print(name)
    with open(name,newline='') as f:
        reader=csv.DictReader(f)
        groups=collections.defaultdict(list)
        for row in reader:
            if 'q_bin' in row:
                if float(row['width'])>.125:continue
                print(*(row[k] for k in 'chart north ft v early end sd aim upper'.split()))
                continue
            key=tuple(row[k] for k in 'chart early speed sd end aim ft'.split())
            if row['upper']!='empty':
                groups[key].append((float(row['s']),float(row['upper'])))
            else:groups[key]=[]
        if groups:
            print('chart early speed sd end aim ft | max, max s>=0, max s>=30')
            for key,vals in groups.items():
                print(*key,'|',*(max((q for s,q in vals if s>=l),default='empty') for l in (-60,0,30)))
if __name__=='__main__':
    for a in sys.argv[1:]:summarize(a)

