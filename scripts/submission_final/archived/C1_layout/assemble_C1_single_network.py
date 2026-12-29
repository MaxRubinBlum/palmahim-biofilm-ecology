#!/usr/bin/env python3
from pathlib import Path
from lxml import etree as E
from copy import deepcopy
from collections import Counter
import re,zipfile,subprocess, tempfile
import numpy as np, pandas as pd
P=Path(__file__).resolve().parent
NS='http://www.w3.org/2000/svg'; parse=E.XMLParser(remove_comments=True)
q=lambda t:f'{{{NS}}}{t}'
num=r'[-+]?(?:\d*\.\d+|\d+)(?:[Ee][-+]?\d+)?'
nums=lambda s:np.array(list(map(float,re.findall(num,s))))
root=E.parse(str(P/'C1_Figure4_local_abundance.svg'),parse).getroot()
get=lambda i:root.xpath('//*[@id=$i]',i=i)[0]
with zipfile.ZipFile(P/'C1_non_MMO_recipients.zip') as z:
 n=pd.read_csv(z.open('02_nodes.tsv'),sep='\t').set_index('MAG'); e=pd.read_csv(z.open('01_edges.tsv'),sep='\t')
local=pd.read_csv(P/'C1_local_abundance_style_attributes.tsv',sep='\t').set_index('MAG'); n=n.join(local)
sty=E.parse(str(P/'C1_combined_network_styles.xml')).xpath('//visualStyle')[0]
assert len(n)==162 and len(e)==490 and not e.target.map(n.methanol_generation_inclusive).any()
def mapping(p):return {a.get('attributeValue'):a.get('value') for a in sty.xpath('.//visualProperty[@name=$p]//discreteMappingEntry',p=p)}
def points(p):return np.array([[float(a.get('attrValue')),float(a.get('equalValue'))] for a in sty.xpath('.//visualProperty[@name=$p]//continuousMappingPoint',p=p)]).T
xp,yp=points('NODE_SIZE');n['expected']=np.interp(n.log10_dominant_habitat_mean_abundance_pct,xp,yp)
n['shape']=n.display_role.map(mapping('NODE_SHAPE'));n['fill']=n.dominant_habitat.map({k:v.lower() for k,v in mapping('NODE_FILL_COLOR').items()})
s=E.parse(str(P/'cyto.svg'),parse).getroot(); g=s.xpath('./*[local-name()="g"]')[0];assert g[0].get('fill')=='#ffffff';g.remove(g[0]);g.set('id','network-content')
observed=[]
for t in g.xpath('.//*[local-name()="g" and @fill-opacity]'):
 if t.get('fill') not in set(n.fill):continue
 d=t[0].get('d');xy=nums(d).reshape(-1,2);prev=t.getparent().getprevious()[0];resp=prev.get('stroke')=='#202020' and prev.get('stroke-width') is not None
 shape='ELLIPSE' if ' C ' in d else {3:'TRIANGLE',4:'RECTANGLE' if abs(xy[0,1]-xy[1,1])<1e-4 else 'DIAMOND',6:'HEXAGON'}[len(np.unique(xy,axis=0))]
 width=np.ptp(xy[:,0])+(float(prev.get('stroke-width')) if resp else 0)
 cx,cy=(xy.min(0)+xy.max(0))/2
 a,b,c,dd,ex,fy=nums(t.getparent().get('transform'));assert abs(b)+abs(c)<1e-10 and a==dd
 observed.append(dict(fill=t.get('fill'),shape=shape,resp=resp,width=width,x=a*cx+ex,y=a*cy+fy,inner=a))
D=pd.DataFrame(observed); assert len(D)==162 and D.resp.sum()==56 and D.inner.nunique()==1
for k,dd in D.groupby(['shape','fill','resp']):
 sub=n[(n['shape']==k[0])&(n.fill==k[1])&(n.formate_respiratory_FDH==k[2])]; assert len(dd)==len(sub);np.testing.assert_allclose(sorted(dd.width),sorted(sub.expected),atol=0.0003)
lines=g.xpath('.//*[local-name()="g" and @stroke-opacity and (@stroke="#084594" or @stroke="#fd8d3c")]'); arrows=[t for t in g.xpath('.//*[local-name()="g" and (@fill="#084594" or @fill="#fd8d3c")]') if t[0].get('d').startswith('M -2 -0.5')]
assert Counter(t.get('stroke') for t in lines)==Counter(t.get('fill') for t in arrows)=={'#084594':138,'#fd8d3c':352}
for met,col in [('methanol','#084594'),('formate','#fd8d3c')]:
 sub=e[e.metabolite==met]; x,y=points('EDGE_WIDTH');np.testing.assert_allclose(sorted(float(t.get('stroke-width')) for t in lines if t.get('stroke')==col),sorted(np.interp(sub.mean_geometric_abundance_pct_all_samples,x,y)),atol=1e-6)
 x,y=points('EDGE_TRANSPARENCY');np.testing.assert_allclose(sorted(float(t.get('fill-opacity'))*255 for t in arrows if t.get('fill')==col),sorted(np.interp(sub.shared_samples,x,y)),atol=1.01)
# Labels exported by Cytoscape: validate against exact size/shape/color/FDH and location before enlarging.
labels=[]
for t in g.xpath('.//*[local-name()="text"]'):
 number=int(t.text);mag=n.index[n.figure_number_13.eq(number)][0]; nn=n.loc[mag]
 cand=D[(D['shape']==nn['shape'])&(D.fill==nn.fill)&(D.resp==nn.formate_respiratory_FDH)&(abs(D.width-nn.expected)<.0003)];assert len(cand)==1,(number,mag,len(cand)); rr=cand.iloc[0]
 a,b,c,d,x,y=nums(t.getparent().get('transform')); assert np.hypot(x-rr.x,y-rr.y)<10,(mag,x,y,rr.x,rr.y)
 labels.append((number,mag,rr.x,rr.y,rr.width,t.get('fill'))); t.getparent().getparent().remove(t.getparent())
assert sorted(a[0] for a in labels)==list(range(1,14))
# Crop original canvas to actual content bounds using Inkscape.
with tempfile.NamedTemporaryFile(suffix='.svg') as f:
 E.ElementTree(s).write(f.name,encoding='UTF-8'); bb=subprocess.check_output(['inkscape',f.name,'--query-id=network-content','--query-x','--query-y','--query-width','--query-height'],stderr=subprocess.DEVNULL,text=True)
x,y,w,h=map(float,bb.split()); outer=min(1110/w,890/h); tx=565-outer*(x+w/2);ty=60+(890-outer*h)/2-outer*y; scale=outer*D.inner.iloc[0]
# Preserve original data plots and shift as complete groups.
b=deepcopy(get('panel-c'));c=deepcopy(get('panel-d'));b.set('id','panel-b');c.set('id','panel-c');b[0].text='b';c[0].text='c';b.set('transform','translate(0 125)');c.set('transform','translate(0 125)')
for t in list(root):
 if E.QName(t).localname=='g':root.remove(t)
root.set('height','180mm');root.set('viewBox','0 0 1800 1800');root.xpath('./*[local-name()="desc"]')[0].text='Single C1 network with habitat fill, metabolic-role shapes and respiratory-FDH outlines; quantitative panels unchanged.'
def elem(parent,tag,**attrs):return E.SubElement(parent,q(tag),{k.replace('_','-'):str(v) for k,v in attrs.items()})
def text(parent,x,y,s,size=25,bold=False,anchor='start',color='#202020'):
 t=elem(parent,'text',x=x,y=y,font_family='Arial, Helvetica, sans-serif',font_size=size,font_weight='bold' if bold else 'normal',text_anchor=anchor,fill=color);t.text=s;return t
A=elem(root,'g',id='panel-a');text(A,20,42,'a',35,True);text(A,62,42,'Potential C1 metabolic complementarity',29,True)
net=elem(A,'g',id='network',transform=f'translate({tx:.10f} {ty:.10f}) scale({outer:.12f})');net.append(g)
lab=elem(A,'g',id='numbered-populations')
for no,mag,xx,yy,ww,col in sorted(labels):
 t=text(lab,tx+outer*xx,ty+outer*yy+7,str(no),23,True,'middle',col);t.set('id',mag);t.set('dominant-baseline','auto')
K=elem(A,'g',id='network-legend')
def shape(parent,x,y,d,kind,fill='#D5D5D5',stroke='none',sw=0):
 r=d/2; attr={'fill':fill,'stroke':stroke,'stroke_width':sw,'stroke_linejoin':'round'}
 if kind=='ELLIPSE':return elem(parent,'circle',cx=x,cy=y,r=r,**attr)
 if kind=='RECTANGLE':return elem(parent,'rect',x=x-r,y=y-r,width=d,height=d,**attr)
 pts={'DIAMOND':[(0,-1),(1,0),(0,1),(-1,0)],'HEXAGON':[(-.5,-1),(.5,-1),(1,0),(.5,1),(-.5,1),(-1,0)],'TRIANGLE':[(0,-1),(1,1),(-1,1)]}[kind]
 return elem(parent,'polygon',points=' '.join(f'{x+u*r},{y+v*r}' for u,v in pts),**attr)
left=1165; sx=1180; lx=1210
text(K,left,92,'Metabolic role',27,True)
for j,(name,kind) in enumerate(mapping('NODE_SHAPE').items()):
 yy=128+j*38;shape(K,sx,yy-7,25,kind); text(K,lx,yy,{'Canonical methane oxidizer':'Canonical methane oxidizer','Sulfur oxidation + C1 capacity':'Sulfur oxidation + C1 capacity','Other methanol oxidizer':'Other methanol oxidizer','Other formate oxidizer':'Other formate oxidizer','PFL formate producer':'PFL-associated formate producer'}[name],25)
text(K,left,339,'Dominant habitat',27,True)
for j,hab in enumerate(['Carbonate','Plastic','ARMS','Crab carapace','Anemone','Shark egg capsule']):
 yy=376+j*35;shape(K,sx,yy-7,25,'RECTANGLE',mapping('NODE_FILL_COLOR')[hab]);text(K,lx,yy,hab,25)
text(K,left,614,'Node outline',27,True);shape(K,sx,642,27,'ELLIPSE','#D5D5D5','#202020',3.6*scale);text(K,lx,651,'Supported respiratory FDH',25)
text(K,left,696,'Metabolite',27,True)
for j,(name,col) in enumerate([('Methanol','#084594'),('Formate','#FD8D3C')]):
 yy=723+j*36;elem(K,'line',x1=1166,y1=yy,x2=1190,y2=yy,stroke=col,stroke_width=2.5);elem(K,'polygon',points=f'1190,{yy-5} 1201,{yy} 1190,{yy+5}',fill=col);text(K,1210,yy+8,name,25)
text(K,left,820,'Mean abundance in dominant habitat (%)',25,True)
vals=[.03,.1,1,10,50];d=np.interp(np.log10(vals),xp,yp)
for xx,v,di in zip([1207,1320,1433,1546,1660],vals,d):
 shape(K,xx,875,di*scale,'ELLIPSE','#D5D5D5');text(K,xx,935,f'{v:g}',24,False,'middle')
root.append(b);root.append(c)
name='C1_Figure4_single_network';out=P/(name+'.svg');E.ElementTree(root).write(str(out),encoding='UTF-8',xml_declaration=True)
# Export separate editable vector panels and verification data.
dest=P/(name+'_editable');dest.mkdir(exist_ok=True)
for k,obj,box in [('panel_a',A,(0,0,1800,970)),('panel_b',b,(0,970,1800,335)),('panel_c',c,(0,1305,1800,495)),('network_legend',K,(1145,60,655,900))]:
 xx,yy,ww,hh=box;rr=E.Element(q('svg'),nsmap={None:NS},width=f'{ww/10:g}mm',height=f'{hh/10:g}mm',viewBox=' '.join(map(str,box)),version='1.1');rr.append(deepcopy(obj));E.ElementTree(rr).write(str(dest/(k+'.svg')),encoding='UTF-8',xml_declaration=True)
pd.DataFrame(labels,columns=['number','MAG','export_x','export_y','Cytoscape_size','label_color']).to_csv(dest/'label_verification.tsv',sep='\t',index=False)
pd.DataFrame({'habitat_mean_pct':vals,'cytoscape_size':d,'figure_units':d*scale}).to_csv(dest/'size_calibration.tsv',sep='\t',index=False)
print('PASS',len(D),len(lines),len(arrows),len(labels), 'scale',scale,'bounds',bb)
