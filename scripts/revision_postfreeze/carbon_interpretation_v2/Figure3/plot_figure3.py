#!/usr/bin/env python3
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path as MPath
from matplotlib.colors import to_rgb

root=Path(__file__).resolve().parent
src=root/'source_data'
d=pd.read_csv(src/'MAG_trait_matrix.tsv',sep='\t').set_index('MAG')
left=['Methane oxidation','Methanol oxidation','Formate oxidation','Sulfur oxidation','Inorganic carbon fixation','Extracellular CAZymes','Extracellular peptidases','Nitrogen fixation']
right=['Flagellum','Type IVa pili','Tad pili','MSH pili','Type II secretion','Type Va secretion','Type VI secretion']
traits=left+right
assert len(d)==565 and d.index.is_unique and all(d[c].dtype==bool for c in traits)
rank=d.groupby('order').mean_MAG_abundance_pct.sum().sort_values(ascending=False)
taxa=list(rank.head(15).index)+['Other taxa']
d['taxon']=d.order.where(d.order.isin(taxa[:-1]),'Other taxa')
colors=dict(zip(taxa,['#287DAB','#F47B20','#81BB70','#9169B1','#BE948A','#808080','#C8CF70','#6BC5CE','#398971','#DA9A37','#6BB4D6','#D76106','#7770B0','#72A82D','#D82A88','#B3B3B3']))
rows=[]
for taxon in taxa:
    x=d.taxon.eq(taxon)
    for trait in traits:
        h=d[trait]; a,b,c,e=[int(v.sum()) for v in [x&h,x&~h,~x&h,~x&~h]]
        den=np.sqrt(float((a+b)*(c+e)*(a+c)*(b+e)))
        w=d.loc[x&h,'mean_MAG_abundance_pct'].sum()
        rows.append((taxon,trait,a,b,c,e,(a*e-b*c)/den if den else np.nan,w,w>=.1))
z=pd.DataFrame(rows,columns=['taxon','trait','n11','n10','n01','n00','phi_descriptive','mean_MAG_abundance_pct','displayed'])
z.to_csv(src/'taxon_trait_links.tsv',sep='\t',index=False)
summary=pd.DataFrame({'trait':traits,'MAGs':[int(d[c].sum()) for c in traits],'mean_MAG_abundance_pct':[d.loc[d[c],'mean_MAG_abundance_pct'].sum() for c in traits]})
summary['displayed_abundance_pct']=summary.trait.map(z[z.displayed].groupby('trait').mean_MAG_abundance_pct.sum()).fillna(0)
summary.to_csv(src/'trait_summary.tsv',sep='\t',index=False)
for t in traits:
    assert np.isclose(z.loc[z.trait.eq(t),'mean_MAG_abundance_pct'].sum(),summary.loc[summary.trait.eq(t),'mean_MAG_abundance_pct'].iloc[0])
links=z[z.displayed].copy();links['root_weight']=np.sqrt(links.mean_MAG_abundance_pct)
# Coordinates are in inches. A single width scale across all links, not a conserved flow.
W,H=12.5,9.2; ytop,ybottom=8.55,1.04
xleft,xmid,xright=.20,5.02,9.68; wl,wm,wr=2.57,2.46,2.61
space=ytop-ybottom
# Central boxes must accommodate independent left/right port stacks.
# Keep minimum height for labels. Choose the largest common width scale fitting all stacks.
def needed(labels,kind,k):
    out={}
    for name in labels:
        if kind=='taxon':
            q=links[links.taxon.eq(name)]
            m=max(q[q.trait.isin(left)].root_weight.sum(),q[q.trait.isin(right)].root_weight.sum())
            out[name]=max(.29,k*m+.075)
        else:
            m=links[links.trait.eq(name)].root_weight.sum()
            out[name]=max(.57,k*m+.13)
    return out
for k in np.linspace(.10,.008,500):
    if all(sum(needed(labels,kind,k).values())+(len(labels)-1)*gap<=space for labels,kind,gap in [(taxa,'taxon',.10),(left,'trait',.18),(right,'trait',.18)]):break
assert k>.008
# Put right/left boxes across available height with more breathing room.
def positions(labels,kind):
    sizes=needed(labels,kind,k); gap=(space-sum(sizes.values()))/(len(labels)-1)
    y=ytop; out={}
    for n in labels:
        h=sizes[n];out[n]=(y-h/2,h);y-=h+gap
    return out
L=positions(left,'trait');M=positions(taxa,'taxon');R=positions(right,'trait')

def ports(group, names, y, key):
    q=group.set_index(key).reindex(names).dropna(subset=['root_weight'])
    total=k*q.root_weight.sum();at=y+total/2;out={}
    for n,row in q.iterrows():
        w=k*row.root_weight;out[n]=(at-w/2,w);at-=w
    return out
lports={t:ports(links[links.trait.eq(t)],taxa,L[t][0],'taxon') for t in left}
rports={t:ports(links[links.trait.eq(t)],taxa,R[t][0],'taxon') for t in right}
ml={t:ports(links[links.taxon.eq(t)],left,M[t][0],'trait') for t in taxa}
mr={t:ports(links[links.taxon.eq(t)],right,M[t][0],'trait') for t in taxa}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(W,H),facecolor='white');ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,W),ylim=(0,H));ax.axis('off')
def ribbon(x0,y0,x1,y1,w,color):
    a=(x1-x0)*.52
    vs=[(x0,y0+w/2),(x0+a,y0+w/2),(x1-a,y1+w/2),(x1,y1+w/2),(x1,y1-w/2),(x1-a,y1-w/2),(x0+a,y0-w/2),(x0,y0-w/2),(x0,y0+w/2)]
    ax.add_patch(PathPatch(MPath(vs,[1,4,4,4,2,4,4,4,79]),facecolor=color,edgecolor='none',alpha=.47,zorder=1))
for _,r in links.sort_values('mean_MAG_abundance_pct').iterrows():
    t,f=r.taxon,r.trait
    if f in left:
        y,w=lports[f][t]; yy,_=ml[t][f];ribbon(xleft+wl,y,xmid,yy,w,colors[t])
    else:
        y,w=mr[t][f]; yy,_=rports[f][t];ribbon(xmid+wm,y,xright,yy,w,colors[t])
labels={'Methane oxidation':'Methane oxidation','Methanol oxidation':'Methanol oxidation','Formate oxidation':'Formate oxidation','Sulfur oxidation':'Sulfur oxidation','Inorganic carbon fixation':'Carbon fixation\npotential','Extracellular CAZymes':'Extracellular CAZymes\n(GH/PL candidates)','Extracellular peptidases':'Extracellular peptidases\n(candidates)','Nitrogen fixation':'Nitrogen fixation','MSH pili':'Mannose-sensitive\nhemagglutinin pili'}
def box(x,w,y,h,fill,edge,label,tc='black',fs=11):
    ax.add_patch(FancyBboxPatch((x,y-h/2),w,h,boxstyle='round,pad=0,rounding_size=.075',facecolor=fill,edgecolor=edge,linewidth=.6,zorder=2))
    ax.text(x+w/2,y,label,ha='center',va='center',color=tc,fontsize=fs,zorder=3,linespacing=1.15)
for t,(y,h) in L.items():box(xleft,wl,y,h,'#F4F4F4','#A7A7A7',labels.get(t,t))
for t,(y,h) in R.items():box(xright,wr,y,h,'#F4F4F4','#A7A7A7',labels.get(t,t))
for t,(y,h) in M.items():
    # Pale node fills preserve dark text and retain exact taxon hue in ribbons.
    rgb=np.array(to_rgb(colors[t])); fill=tuple(.72*rgb+.28)
    box(xmid,wm,y,h,fill,colors[t],t,fs=10.6)
for x,w,t in [(xleft,wl,'Metabolic capacities'),(xmid,wm,'Taxonomic orders'),(xright,wr,'Biofilm-associated machinery')]:
    ax.text(x+w/2,8.92,t,ha='center',va='center',fontsize=12.5,weight='semibold')
ax.text(.20,.76,'Ribbon width: square root of mean MAG-relative abundance of carriers (%)',ha='left',va='center',fontsize=10)
for j,v in enumerate([.1,1,10,30]):
    x=.22+j*1.32; y=.37
    ax.plot([x,x+.56],[y,y],color='#777777',lw=72*k*np.sqrt(v),solid_capstyle='butt')
    ax.text(x+.65,y,f'{v:g}',va='center',fontsize=9.5)
ax.text(6.0,.53,'Links ≥0.1% shown; traits overlap.\nIndependent associations, not metabolic flows.',fontsize=9.5,va='center',ha='left',color='#444444')
for ext in ['pdf','svg','png']:
    fig.savefig(root/f'Figure_3_revised.{ext}',dpi=400,facecolor='white')
plt.close(fig)
print('Links displayed:',len(links),'of',int((z.mean_MAG_abundance_pct>0).sum()),'nonzero links; width scale:',k)
print(summary.to_string(index=False))
