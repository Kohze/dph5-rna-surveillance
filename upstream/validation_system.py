from system_inputs import *
rng=np.random.default_rng(20261214)
def report():
 paths=read('verified_paths.tsv.gz')
 sets=[];rows=[]
 for split in ['train','LAE','hct_new']:
    panel='hct' if split=='hct_new'else 'lung'
    g=read(split+'_extended_genes.tsv.gz').set_index('gene')
    s=set(paths[(paths.panel==panel)&paths.gene.isin(g.index)].gid)
    assert len(s)==len(g)
    if sets:
        assert not sets[0].intersection(s)
        if split=='hct_new':assert len(sets[1].intersection(s))==890
    sets.append(s)
    for a,b in [('unchanged','curve'),('binary','curve'),('per_junction','curve'),('geometry_without_multi','geometry'),('binary','two_step')]:
        v=(g['tv_'+a]-g['tv_'+b]).to_numpy()
        draws=np.concatenate([rng.choice(v,size=(200,len(v))).mean(1)for _ in range(25)])
        rows.append([split,a,b,len(v),v.mean(),np.quantile(draws,.025),np.quantile(draws,.975),(v>1e-8).mean()])
 write(pd.DataFrame(rows,columns='split baseline alternative genes mean_advantage low high better_fraction'.split()),'paired_tv.tsv')
 for src in ['lung','hct']:
    a=read(src+'_balanced.tsv.gz').query('pattern=="new"')
    g=a.groupby('gene')[['aligned','gain','residual']].mean()
    write(g.reset_index(),src+'_balanced_genes.tsv')
    print(src,g.drop(index=['DPH5','VCPKMT']).mean())
    v=read(src+'_exact.tsv')
    e=v.groupby(['gene','quartet','donor']).mean(numeric_only=True).groupby(['gene','quartet']).mean().groupby('gene').mean()
    write(e.reset_index(),src+'_exact_genes.tsv')
 z=read('locus_counts.tsv')
 a=z[(z.lib=='pooled')&z.eligible].groupby(['panel','gene','donor','time'])[['logOR','exon_ab','exon_cd']].mean()
 b=a.xs(1,level=3)-a.xs(0,level=3)
 print(b.round(3))
 write(b.reset_index(),'donor_differences.tsv')
 print(read('paired_tv.tsv').tail(10).round(5).to_string(index=False))
if __name__=='__main__':report()

