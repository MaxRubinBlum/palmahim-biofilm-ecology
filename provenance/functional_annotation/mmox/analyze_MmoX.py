from pathlib import Path
from collections import Counter
import sys, copy, tarfile
import pandas as pd
from Bio import Phylo, SeqIO
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
p=pd.read_csv(root/'metadata/SDIMO_reference_provenance.tsv',sep='\t')
assert p.Tree_tip.is_unique
p=p.set_index('Tree_tip'); groups=p.Group.to_dict()
q=pd.read_csv(root/'inputs/MmoX_query_summary.tsv',sep='\t'); names=q.Query.tolist()
qc=pd.read_csv(root/'metadata/alignment_QC.tsv',sep='\t').set_index('Tree_tip')
genes=pd.read_csv(root/'inputs/MmoX_gene_crosswalk.tsv',sep='\t')
assert len(genes)==23 and genes.Gene.is_unique
rows=[]; clades=[]
for typ,ext in [('ML','treefile'),('Consensus','contree')]:
    t=Phylo.read(root/f'trees/MmoX_SDIMO_LG.{ext}','newick')
    assert set(x.name for x in t.get_terminals())==set(groups)|set(names)
    t.root_with_outgroup(next(x for x in t.get_terminals() if groups.get(x.name)=='Group I_IsoA'))
    qs=t.common_ancestor(names); iii=t.common_ancestor([x for x in t.get_terminals() if groups.get(x.name,'').startswith('Group III_')]+names)
    for label,node in [('Query-containing MmoX clade',qs),('Group III',iii)]:
        c=Counter(groups.get(x.name,'Query') for x in node.get_terminals()); clades.append(dict(Tree=typ,Clade=label,Support=node.name or node.confidence,**c))
    assert Counter(groups.get(x.name,'Query') for x in qs.get_terminals())=={'Query':5,'Group III_MmoX':15}
    refs=[x for x in t.get_terminals() if x.name in groups]
    for name in names:
        best=min(refs,key=lambda r:t.distance(name,r)); bmo=min((x for x in refs if groups[x.name]=='Group III_BmoX'),key=lambda r:t.distance(name,r))
        rows.append(dict(Tree=typ,Query=name,Classification='Group III_MmoX-like',Nearest_reference=best.name,Nearest_reference_header=p.loc[best.name,'Original_header'],Patristic_distance=t.distance(name,best),Nearest_BmoX_reference=bmo.name,Nearest_BmoX_distance=t.distance(name,bmo),Alignment_occupancy=qc.loc[name,'Occupancy'],Query_clade_support=qs.name or qs.confidence))
    if typ=='ML':
        st=copy.deepcopy(iii); st.branch_length=0; st.name=None; st.confidence=None
        tree=Phylo.BaseTree.Tree(root=st,rooted=True); Phylo.write(tree,out/'Group_III_ML.nwk','newick')
        tree.ladderize()
        fig,ax=plt.subplots(figsize=(12,16))
        def label(c):
            if not c.is_terminal(): return None
            if c.name in names:
                r=q.set_index('Query').loc[c.name]; mag=r.Exact_MAGs if pd.notna(r.Exact_MAGs) else 'unbinned'; return f'{c.name} | {mag} | {r.Gene_copies} copies'
            return p.loc[c.name,'Original_header'].split(' - ',1)[-1].split(' (Group')[0]+f' [{c.name}]'
        for n in tree.get_terminals():
            n.color=(178,34,34) if n.name in names else ((123,106,63) if groups[n.name]=='Group III_BmoX' else (39,91,121))
        Phylo.draw(tree,axes=ax,do_show=False,label_func=label,show_confidence=False)
        ax.set_title('SDIMO Group III: MmoX and BmoX reference subtree\nQueries red | MmoX references blue | BmoX references brown',fontsize=14)
        ax.set_ylabel(''); ax.set_xlabel('Substitutions per site'); ax.set_yticks([])
        fig.tight_layout(); fig.savefig(out/'MmoX_Group_III.svg',bbox_inches='tight'); fig.savefig(out/'MmoX_Group_III.png',dpi=160,bbox_inches='tight'); plt.close(fig)
res=pd.DataFrame(rows); res.to_csv(out/'query_classification.tsv',sep='\t',index=False)
pd.DataFrame(clades).to_csv(out/'clade_support.tsv',sep='\t',index=False)
genes.merge(res[res.Tree=='ML'].drop(columns='Tree'),on='Query',validate='many_to_one').to_csv(out/'gene_classification.tsv',sep='\t',index=False)
print(res.to_string(index=False));print(pd.DataFrame(clades).to_string(index=False))
