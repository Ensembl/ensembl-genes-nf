#!/usr/bin/env python3
import argparse, json
def rows(path):
    with open(path) as h: yield from (json.loads(x) for x in h if x.strip())
def main():
    p=argparse.ArgumentParser(); p.add_argument('--instances',required=True); p.add_argument('--peptides',required=True); p.add_argument('--output',required=True); p.add_argument('--axis', default='peptide_uniqueness'); a=p.parse_args()
    by_id={x['peptide_id']: x.get(a.axis, {'state':'unattributable','reason':f'missing {a.axis} result'}) for x in rows(a.peptides)}
    with open(a.output,'w') as out:
        for x in rows(a.instances):
            key=f"{x['interval_id']}|{x.get('translation',{}).get('frame',x.get('frame','.'))}"
            x['axes']=x.get('axes',{}); x['axes'][a.axis]=by_id.get(key,{'state':'unattributable','reason':f'no peptide product for instance'})
            out.write(json.dumps(x,sort_keys=True)+'\n')
if __name__=='__main__': main()
