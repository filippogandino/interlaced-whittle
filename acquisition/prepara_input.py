#!/usr/bin/env python3
import argparse,csv,hashlib,math,shutil,json
from pathlib import Path
EVENTS=('2021-04-23','2023-03-07','2024-07-24')
EXPECTED={'storico.csv':'ce1db408b2ebb217b7ccb19d82d7fd0c56932457384d927d778536e24ee0e4e6','anno26.csv':'987364c36cd5e622c390d86e618602aa25b228876f9207bdbed730994cbd4955'}
def correct(src,dst):
    with src.open(newline='',encoding='utf-8') as f:
        reader=csv.DictReader(f); cols=reader.fieldnames; rows=list(reader)
    dates=[r['seduta_New_York'] for r in rows]; prices=[float(r['VXX_CFD']) for r in rows]
    if dates!=sorted(dates) or not all(math.isfinite(x) and x>0 for x in prices): raise ValueError('Invalid dates or prices')
    positions=[]
    for event in EVENTS:
        i=next((i for i in range(1,len(rows)) if dates[i]==event and dates[i-1]<event),None)
        if i is None or abs(math.log(prices[i]/prices[i-1])-math.log(4))>.25: raise ValueError('Missing or incompatible split: '+event+'; do not adjust automatically')
        positions.append(i)
    with dst.open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=cols); w.writeheader()
        for i,row in enumerate(rows):
            row['VXX_CFD']=format(prices[i]/4**sum(i>=j for j in positions),'.17g'); w.writerow(row)
    return positions

def main():
    p=argparse.ArgumentParser(); p.add_argument('--historical',type=Path,required=True); p.add_argument('--2026',dest='recent',type=Path,required=True); p.add_argument('--output',type=Path,required=True); a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    positions=correct(a.historical,a.output/'storico.csv')
    shutil.copyfile(a.recent,a.output/'anno26.csv')
    report={'split_rows':positions,'files':{}}
    for name,expected in EXPECTED.items():
        actual=hashlib.sha256((a.output/name).read_bytes()).hexdigest(); report['files'][name]={'actual':actual,'expected':expected,'match':actual==expected}
    (a.output/'verification.json').write_text(json.dumps(report,indent=2)); print(json.dumps(report,indent=2))
    return 0 if all(x['match'] for x in report['files'].values()) else 2
if __name__=='__main__': raise SystemExit(main())
