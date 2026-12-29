#!/usr/bin/env python3
"""Render the outgroup-rooted S6 phylogram without changing FastTree splits."""
from pathlib import Path
import re, csv, math
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from collections import defaultdict
from dataclasses import dataclass, field

HERE=Path(__file__).resolve().parent
@dataclass(eq=False)
class Node:
    name:str=''
    length:float=0
    support:float|None=None
    children:list=field(default_factory=list)

def parse_newick(s):
    tokens=re.findall(r'[^(),:;\s]+|[(),:;]',s)
    i=0
    def parse():
        nonlocal i
        n=Node()
        if tokens[i]=='(':
            i+=1
            n.children.append(parse())
            while tokens[i]==',':
                i+=1;n.children.append(parse())
            assert tokens[i]==')';i+=1
            if tokens[i] not in [':',',',')',';']:
                n.support=float(tokens[i]);i+=1
        else:
            n.name=tokens[i];i+=1
        if tokens[i]==':':
            i+=1;n.length=float(tokens[i]);i+=1
        return n
    root=parse()
    assert tokens[i]==';'
    return root

def leaves(n):
    if not n.children:return [n.name]
    return [v for c in n.children for v in leaves(c)]

def walk(n):
    yield n
    for c in n.children:yield from walk(c)

original=parse_newick((HERE/'GtoTree2_caves.tre').read_text().strip())
outgroup={'GCA_013697045.1','GCA_030859115.1','GCA_030860485.1','GCA_050740435.1','GCA_050740455.1','GCA_050740495.1','GCA_050740695.1','GCA_050740755.1','GCA_052387115.1'}
cave={'GCA_050740915.1','GCA_050740955.1','GCA_050740975.1','GCA_050740935.1','GCA_050740715.1','GCA_050740875.1'}
assert len(leaves(original))==26
g=defaultdict(list)
for parent in walk(original):
    for c in parent.children:
        g[parent].append((c,c.length,c.support))
        g[c].append((parent,c.length,c.support))
outnode=next(n for n in walk(original) if set(leaves(n))==outgroup)
assert outnode.support==1
prev,length,support=next((p,l,s) for p,l,s in g[outnode] if p not in outnode.children)

def orient(n,prev,bl,support):
    new=Node(n.name,bl,support)
    for p,l,s in g[n]:
        if p is not prev:new.children.append(orient(p,n,l,s))
    return new
root=Node(children=[orient(prev,outnode,length/2,support),orient(outnode,prev,length/2,None)])
# Order the two ingroup branches so the focal marine lineages appear directly above the cave clade.
root.children[0].children.sort(key=lambda n:set(leaves(n))==cave)
assert set(leaves(root.children[1]))==outgroup
assert len(root.children[0].children)==2
assert set(leaves(root.children[0].children[1]))==cave
allnames=set(leaves(original))
def splits(n):
    d={}
    for x in walk(n):
        subset=frozenset(leaves(x))
        if 1<len(subset)<len(allnames)-1:
            k=min([subset,frozenset(allnames-subset)],key=lambda p:(len(p),tuple(sorted(p))))
            if x.support is not None:d[k]=x.support
    return d
assert splits(root)==splits(original),(splits(root),splits(original))
def newick(n):
    s='('+','.join(newick(c) for c in n.children)+')' if n.children else n.name
    if n.children and n.support is not None:s+=f'{n.support:.3f}'
    if n.length:s+=f':{n.length:.9f}'
    return s
(HERE/'S6_outgroup_rooted.tre').write_text(newick(root)+';\n')

meta={}
with (HERE/'S6_tip_metadata.tsv').open() as f:
    for r in csv.DictReader(f,delimiter='\t'):meta[r['genome']]=r
assert set(meta)==set(leaves(root))

tips=leaves(root)
xy={}
def assign(n,x):
    x+=n.length
    y=tips.index(n.name) if not n.children else sum(assign(c,x)[1] for c in n.children)/len(n.children)
    xy[n]=(x,y)
    return x,y
assign(root,0)
maxx=max(p[0] for p in xy.values())
x_tip=maxx+0.040
x_tax=x_tip+0.365
x_origin=x_tax+0.335
x_end=x_origin+0.70

fig,ax=plt.subplots(figsize=(8.3,7.8))
fig.subplots_adjust(left=0.028,right=0.992,top=0.94,bottom=0.105)
blue='#075C75'; orange='#A35B24'; dark='#20252A'; gray='#485159'
ax.set_xlim(-0.02,x_end)
ax.set_ylim(len(tips)-0.06,-1.4)
def group(n):
    names=set(leaves(n))
    return blue if len(names)==1 and next(iter(names)).startswith('MAG') else orange if names<=cave else gray if names<=outgroup else dark
def draw(n):
    x,y=xy[n]
    if n.children:
        ys=[xy[c][1] for c in n.children]
        ax.plot([x,x],[min(ys),max(ys)],color=group(n),lw=0.85,solid_capstyle='butt')
        for c in n.children:
            cx,cy=xy[c]
            ax.plot([x,cx],[cy,cy],color=group(c),lw=0.85,solid_capstyle='butt')
            if c.children and c.support is not None:
                ax.plot(cx,cy,marker='o',ms=3.0,markeredgewidth=0.6,markeredgecolor=group(c),
                        markerfacecolor=group(c) if c.support>=.95 else 'white',zorder=5)
            draw(c)
    else:
        r=meta[n.name]
        col=blue if r['group']=='Palmahim' else orange if r['group']=='Bay et al. 2025 CAJXQU01' else gray if n.name in outgroup else dark
        bold=r['group']=='Palmahim' or r['group']=='Bay et al. 2025 CAJXQU01'
        ax.plot([x,x_tip-.016],[y,y],color='#b8bdc1',lw=.45,ls=(0,(2,3)),zorder=0)
        ax.text(x_tip,y,n.name,ha='left',va='center',fontsize=8.0,color=col,weight='bold' if bold else 'normal')
        ax.text(x_tax,y,r['lineage'],ha='left',va='center',fontsize=7.7,color=col)
        ax.text(x_origin,y,r['origin'],ha='left',va='center',fontsize=7.7,color=col)
draw(root)
for label,x in [('Genome',x_tip),('Lineage',x_tax),('Source',x_origin)]:
    ax.text(x,-1.02,label,ha='left',va='center',fontsize=8.2,weight='bold',color=dark)
ax.plot([x_tip,x_end-.02],[-.52,-.52],lw=.55,color='#c2c5c8')
# Mark the two major groups by the stem branches themselves (no topology alteration).
for n in [root.children[0].children[1],root.children[1]]:
    assert n.children
# Scale and compact graphical legend below the plot.
scale_y=len(tips)-.04
ax.plot([0,.1],[scale_y,scale_y],lw=1.0,color=dark,clip_on=False)
ax.text(0,scale_y+.30,'0.1 substitutions/site',ha='left',va='top',fontsize=7.3,color=gray,clip_on=False)
ax.axis('off')
handles=[Line2D([0],[0],marker='o',linestyle='None',color=dark,ms=3.8,label='SH-like support ≥ 0.95'),
         Line2D([0],[0],marker='o',linestyle='None',markerfacecolor='white',markeredgecolor=dark,ms=3.8,label='0.90–<0.95'),
         Line2D([0],[0],color=blue,linewidth=2,label='Palmahim MAGs'),
         Line2D([0],[0],color=orange,linewidth=2,label='Bay et al. CAJXQU01')]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(0.54,0.026),ncol=4,fontsize=7.5,frameon=False,handletextpad=.4,columnspacing=1)
for ext in ['pdf','svg','png']:
    fig.savefig(HERE/f'Supp_Figure_S6_CAJXQU01.{ext}',dpi=350 if ext=='png' else 300,facecolor='white')
plt.close(fig)
print('26 genomes; unrooted split supports preserved; outgroup-rooted tree and figure written.')
