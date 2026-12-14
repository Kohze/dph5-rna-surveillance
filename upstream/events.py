from reference import *
from itertools import combinations
def read(n):return pd.read_table(p/n)
def put(t,n):t.to_csv(p/n,sep='\t',index=False)
def edgeid(c,s,x,y):
 a,b=(x+1,y-1) if s=='+' else (-y+1,-x-1)
 return f'{c}:{a}-{b}:{s}'
def path(r):
 blocks=[list(map(int,t.split(':')))for t in r.path.split(',')]
 return tuple(edgeid(r.chrom,r.strand,t[1],u[0]) for t,u in zip(blocks,blocks[1:]))
def make():
 z=read('reference.tsv.gz')
 z=z[z.chrom.str.fullmatch(r'chr(?:[0-9]+|X|Y)')].copy()
 z['key']=[path(r)for r in z.itertuples()]
 amb=defaultdict(set);counts=defaultdict(set)
 for r in z.itertuples():
    for k in r.key:
        amb[k].add((r.gene,r.stop,r.distance>=55));counts[k].add(r.tx)
 # Add conflicts where a junction also occurs in the coding sequence or 5' UTR.
 from isal import igzip
 prev=None
 with igzip.IGzipFile(h/'annotation.gz') as f:
    for l in f:
        if b'\texon\t' not in l:continue
        c,_,feat,a,b,_,s,_,info=l.split(b'\t',8)
        t=info.split(b'transcript_id "')[1].split(b'"')[0].decode()
        if t==prev:
            k=('%s:%s-%s:%s'%(c.decode(),b0+1,int(a)-1,'+'))if s==b'+' else ('%s:%s-%s:%s'%(c.decode(),int(b)+1,a0-1,'-'))
            if k in amb and t not in counts[k] and (b'transcript_type "protein_coding"' in info or b'transcript_type "nonsense_mediated_decay"' in info):amb[k].add(('other',0,False))
        a0,b0,prev=int(a),int(b),t
 t=z[z.trailing.between(1,4)].sort_values(['mane','canonical','tx'],ascending=[False,False,True]).drop_duplicates(['gene','chrom','strand','coding','stop','key'])
 rows={}
 for _,g in t.groupby(['gene','chrom','strand','coding','stop']):
    if len(g)<2:continue
    for a,b in combinations(g.sort_values(['distance','tx']).itertuples(),2):
        l=[x for x in a.key if x not in b.key]; r=[x for x in b.key if x not in a.key]
        if not l or not r or len(l)>2 or len(r)>2:continue
        flag='cross' if a.distance<=49 and b.distance>=56 else 'near' if b.distance<=49 else 'far' if a.distance>=56 else 'buffer'
        if len(a.key)==len(b.key)==1:
            kind='donor' if a.finalstart==b.finalstart else 'acceptor' if a.right==b.right else 'different_end'
        elif len(a.key)==1 and len(b.key)==2 and a.right==b.right and a.finalstart==b.finalstart:kind='cassette'
        else:kind='complex'
        clean=all(len(amb[k])==1 for k in l+r)
        ident=(a.gene,a.stop,tuple(l),tuple(r),a.distance,b.distance)
        row=[a.gene,a.chrom,a.strand,a.stop,kind,flag,a.distance,b.distance,','.join(l),','.join(r),a.tx,b.tx,clean,max(a.mane,b.mane),a.nmd,b.nmd,a.finalstart==b.finalstart]
        if ident not in rows or row[13]>rows[ident][13]:rows[ident]=row
 v=pd.DataFrame(rows.values(),columns='gene chrom strand stop kind group d0 d1 arm0 arm1 tx0 tx1 clean mane nmd0 nmd1 same_end_entry'.split())
 v=v.sort_values(['gene','d0','d1','arm0','arm1']).reset_index(drop=True);v.insert(0,'event',v.index)
 put(v,'events.tsv')
 print(v.groupby(['kind','group']).size().unstack())
 print(v[v.clean].groupby(['kind','group']).size().unstack())
 print(v[(v.group=='cross')&(v.kind.isin(['donor','cassette']))].gene.unique(),flush=True)
if __name__=='__main__':make()
