from hela_calls import *
def run_sens():
 q=read('shared_balanced.tsv').query('gene=="DPH5"').iloc[0];keys=[]
 for part in q.chains.split(';'):
    keys.append([(abs(y)+1,abs(x)-1)for x,y in (map(int,u.split(':'))for u in part.split(','))][3:])
 rows=[]
 for f in sorted(raw.d.glob('ERR*/local.sam')):
    md=json.loads((f.parent/'checked.json').read_bytes());sample=md['sample_title'];counts=Counter()
    for line in f.read_text().splitlines():
        if line.startswith('@'):continue
        row=line.split('\t');gene=row[2]
        if gene!='DPH5' or int(row[1])&(4|256|2048) or int(row[4])<20:continue
        pos=int(row[3])+raw.loci[gene][1]-1
        edges=anchors(row[5],pos)
        for tol,mode in it.product([0,3,6],['full','two_events']):
            def match(t):
                return all(any(max(abs(a-x),abs(b-y))<=tol for x,y in edges)for a,b in t)
            hits=[k for k,t in zip('abcd',keys)if match(t if mode=='full' else [t[0],t[2]])]
            if len(hits)==1:counts[tol,mode,hits[0]]+=1
    for tol,mode in it.product([0,3,6],['full','two_events']):
        rows.append([sample,tol,mode,*[counts[tol,mode,k]for k in 'abcd']])
 v=pd.DataFrame(rows,columns='sample tolerance mode a b c d'.split());write(v,'hela_sensitivity.tsv')
 print(v[v['sample'].isin(['UPF1_KD','Scr_1','Scr_2'])].to_string(index=False))
if __name__=='__main__':run_sens()

