from full_chain import *
def verify(folder):
    src=pd.read_table(data/'hela_files.tsv')
    rows=[]
    for row in src.itertuples():
        for l in (folder/row.run_accession/'local.sam').read_text().splitlines():
            if l.startswith('@'):continue
            u=l.split('\t')
            if u[2]!='DPH5' or int(u[1])&(4|256|2048) or int(u[4])<20:continue
            pos=100987999+int(u[3]);edges=set()
            for n,op in re.findall(r'(\d+)([MIDNSHP=X])',u[5]):
                n=int(n)
                if op=='N':edges.add((pos,pos+n-1))
                if op in 'MDN=X':pos+=n
            for scope in ['two_sites','local','all']:
                hit=[]
                for name,t in zip('abcd',chains):
                    j=[t[3],t[5]]if scope=='two_sites'else t[3:]if scope=='local'else t
                    if set((abs(y)+1,abs(x)-1)for x,y in j)<=edges:hit.append(name)
                if len(hit)==1:rows.append([row.run_accession,row.sample_title,scope,u[0],hit[0]])
    v=pd.DataFrame(rows,columns='run condition scope name form'.split());v.to_csv(data/'hela_phased.tsv',sep='\t',index=False)
    print(v.groupby(['condition','scope','form']).size().unstack().fillna(0).to_string())
if __name__=='__main__':
 import sys
 verify(Path(sys.argv[1]))

