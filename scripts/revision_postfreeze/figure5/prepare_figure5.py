#!/usr/bin/env python3
"""Update Fig. 5 functional tracks without redrawing the original tree.
Requires PyMuPDF, pandas, numpy. Reads S4 via the workbook's OOXML (no edits).
"""
from pathlib import Path
import argparse, re, hashlib, tarfile, zipfile, xml.etree.ElementTree as ET
import fitz, pandas as pd, numpy as np
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(); ap.add_argument('--original',type=Path,required=True); ap.add_argument('--traits',type=Path,required=True); ap.add_argument('--s4',type=Path,required=True); a=ap.parse_args()
o=P/'source_data';o.mkdir(exist_ok=True)
orig=fitz.open(a.original); p=orig[0]; assert len(orig)==1
labels=sorted(((w[0]+w[2])/2,w[4]) for w in p.get_text('words') if re.fullmatch(r'MAG\d{3}',w[4])); ids=[m for x,m in labels]; xx=np.array([x for x,m in labels]);assert len(ids)==len(set(ids))==65
# Heatmap cell centers, derived from the original family-bar rectangles.
bar=sorted((d['rect'].x0+d['rect'].x1)/2 for d in p.get_drawings() if d['fill'] is not None and abs(d['rect'].y0-667.222)<.02 and abs(d['rect'].height-10.047)<.02)
assert len(bar)==65 and np.max(abs(xx-np.array(bar)))<1
xx=np.array(bar);step=float(np.median(np.diff(xx)));assert np.max(abs(np.diff(xx)-step))<.01
with tarfile.open(a.traits) as z: t=pd.read_csv(z.extractfile('Metabolic_traits_final_checkpoint/results/MAG_metabolic_traits_final.tsv'),sep='\t').set_index('MAG')
assert len(t)==565 and t.index.is_unique and set(ids)<=set(t.index); t=t.loc[ids];assert t.order.eq('Methylococcales').all()
# Original marker calls extracted from actual vector circles, not pixel inference.
old_names=['pMMO','sMMO','MDH','Formaldehyde oxidation','FDH','Rubisco I','Rubisco II','N2 fixation','Urease','caa3','cbb3']
old_centers=[517.72,530.58,543.44,556.30,569.16,582.02,594.88,607.74,620.60,633.46,646.32]
old=pd.DataFrame(False,index=ids,columns=old_names)
for d in p.get_drawings():
 r=d['rect']; cy=(r.y0+r.y1)/2; cx=(r.x0+r.x1)/2
 if d['fill'] is None or len(d['items'])!=4 or not 10<r.width<12 or not 10<r.height<12:continue
 j=int(np.argmin(abs(np.array(old_centers)-cy)))
 if abs(cy-old_centers[j])>.05:continue
 i=int(np.argmin(abs(xx-cx)));assert abs(xx[i]-cx)<.1
 assert not old.iloc[i,j];old.iloc[i,j]=True
assert old.sum().tolist()==[58,15,59,64,62,4,7,1,23,59,10]
old.index.name='MAG';old.to_csv(o/'original_vector_marker_calls.tsv',sep='\t')
# S4 independent comparison for the legacy tracks. Do not assume identical operational definitions.
ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(a.s4) as z:
 ss=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
 rows=[]
 for r in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//m:row',ns):
  q={}
  for c in r.findall('m:c',ns):
   v=c.find('m:v',ns);it=c.find('m:is',ns);k=re.sub(r'\d','',c.get('r'))
   if v is not None:q[k]=ss[int(v.text)] if c.get('t')=='s' else v.text
   elif it is not None:q[k]=''.join(it.itertext())
  rows.append(q)
 h=next(r for r in rows if r.get('A')=='MAG'); raw={r['A']:r for r in rows if r.get('A') in ids}
 assert len(raw)==65
 legacy_map={'N2 fixation':'N2_fix','Urease':'Urease','caa3':'aa3','cbb3':'cbb3'}
 comparisons=[]
 for name,field in legacy_map.items():
  key=next(k for k,v in h.items() if v==field)
  for m in ids:
   v=raw[m][key];assert v in ('0','1');comparisons.append({'MAG':m,'original_track':name,'S4_field':field,'original_call':bool(old.loc[m,name]),'S4_call':v=='1','agreement':bool(old.loc[m,name])==(v=='1')})
pd.DataFrame(comparisons).to_csv(o/'legacy_S4_comparison.tsv',sep='\t',index=False)
# Use the final integrated fields, with a two-tier symbol for canonical MMO evidence.
fields=['PmoA_phylogeny','PmoABC_complete_cluster','MmoX_phylogeny','sMMO_six_archived','PxmA_phylogeny','MDH_complete_residue_supported','H4MPT_core_with_MtdB','Formate_oxidation_conservative','Formate_oxidation_respiratory_candidate','Rubisco_I_strict','Rubisco_II_strict','CBB_core_with_regeneration_candidate','CBB_core_strict','CBB_core_inclusive']
for c in fields:assert t[c].dtype==bool
for cl,alpha in [('PmoABC_complete_cluster','PmoA_phylogeny'),('sMMO_six_archived','MmoX_phylogeny')]:assert (t[cl]<=t[alpha]).all()
assert (t.Formate_oxidation_respiratory_candidate<=t.Formate_oxidation_conservative).all()
assert (t.CBB_core_with_regeneration_candidate<=t.CBB_core_inclusive).all()
tracks=pd.DataFrame(index=ids);tracks.index.name='MAG'
tracks['pMMO']=t.PmoA_phylogeny.astype(int)+t.PmoABC_complete_cluster.astype(int)
tracks['sMMO']=t.MmoX_phylogeny.astype(int)+t.sMMO_six_archived.astype(int)
for label,col in [('PxmA-like','PxmA_phylogeny'),('Validated MDH','MDH_complete_residue_supported'),('H4MPT core + MtdB','H4MPT_core_with_MtdB'),('Context-supported FDH','Formate_oxidation_conservative'),('Respiratory FDH candidate','Formate_oxidation_respiratory_candidate'),('RuBisCO form I','Rubisco_I_strict'),('RuBisCO form II','Rubisco_II_strict'),('CBB core + regeneration marker','CBB_core_with_regeneration_candidate')]:tracks[label]=t[col].astype(int)
for label in old_names[-4:]:tracks[label]=old[label].astype(int)
tracks.to_csv(o/'Figure5_tracks.tsv',sep='\t');t[fields].to_csv(o/'validated_genomic_flags.tsv',sep='\t')
pd.DataFrame({'MAG':ids,'column_center_pt':xx}).to_csv(o/'tree_leaf_order.tsv',sep='\t',index=False)
summary=pd.DataFrame({'track':tracks.columns,'detected':tracks.gt(0).sum().values,'cluster_supported':[(tracks[c]==2).sum() if c in ('pMMO','sMMO') else '' for c in tracks]});summary.to_csv(o/'track_summary.tsv',sep='\t',index=False)
# Preserve original vector tree, heatmaps, sample labels and family bar exactly. Replace only functional strip.
W=1142; top=506; y0=519; pitch=14.1; splitgap=12
ys=[y0+i*pitch+(splitgap if i>=10 else 0) for i in range(len(tracks.columns))]; bottom=ys[-1]+pitch/2; family_y=bottom+14; H=family_y+(p.rect.height-665)+48
out=fitz.open();pg=out.new_page(width=W,height=H)
pg.show_pdf_page(fitz.Rect(0,0,p.rect.width,top),orig,0,clip=fitz.Rect(0,0,p.rect.width,top))
pg.show_pdf_page(fitz.Rect(0,family_y,p.rect.width,family_y+p.rect.height-665),orig,0,clip=fitz.Rect(0,665,p.rect.width,p.rect.height))
# Fine grid aligned to the original heatmap; group separator between updated and legacy tracks.
xleft=xx[0]-step/2;xright=xx[-1]+step/2
for lo,hi in [(0,9),(10,13)]:
 ylo=ys[lo]-pitch/2;yhi=ys[hi]+pitch/2
 for x in np.r_[xx-step/2,xright]:pg.draw_line((float(x),ylo),(float(x),yhi),color=(.88,.88,.88),width=.35)
 for j in range(lo,hi+2):yy=ylo+(j-lo)*pitch;pg.draw_line((xleft,yy),(xright,yy),color=(.88,.88,.88),width=.35)
colors=[(0.72,.18,.12)]*3+[(.79,.38,.09)]*4+[(.10,.46,.28)]*3+[(.37,.31,.53),(.37,.31,.53),(.14,.55,.57),(.14,.37,.38)]
text=['pMMO (PmoA / pmoABC)','sMMO (MmoX / six-subunit cluster)','PxmA-like CuMMO','Methanol oxidation (validated MDH)','H4MPT core + MtdB candidate','Formate oxidation (supported FDH)','Respiratory FDH candidate','RuBisCO form I','RuBisCO form II','CBB core + regeneration marker','N2 fixation','Urease','caa3-type cytochrome c oxidase','cbb3-type cytochrome c oxidase']
for j,(c,yy,col,lbl) in enumerate(zip(tracks,ys,colors,text)):
 for x,v in zip(xx,tracks[c]):
  if not v:continue
  hollow=c in ('pMMO','sMMO') and v==1
  pg.draw_circle((float(x),yy),4.45,color=col,fill=(1,1,1) if hollow else col,width=1.1 if hollow else .35)
 pg.insert_text((xright+7,yy+4.3),lbl,fontsize=12,fontname='helv')
pg.insert_text((xright+7,ys[10]-10),'Original marker calls (unreconciled)',fontsize=9.4,fontname='hebo',color=(.40,.40,.40))
# Compact symbol key below family labels.
ky=family_y+p.rect.height-665+17
pg.draw_circle((xleft+4.5,ky),4.45,color=colors[0],fill=colors[0],width=.4);pg.insert_text((xleft+15,ky+3.8),'Complete canonical MMO cluster',fontsize=11)
pg.draw_circle((xleft+210,ky),4.45,color=colors[0],fill=(1,1,1),width=1.1);pg.insert_text((xleft+221,ky+3.8),'Canonical alpha, cluster not recovered',fontsize=11)
pg.insert_text((xleft,ky+19),'Other filled dots: genomic marker support; blank: not recovered under the applied criteria.',fontsize=10.5,color=(.25,.25,.25))
path=P/'Figure_5_revised.pdf';out.save(path,garbage=4,deflate=True);out.close()
with fitz.open(path) as q:
 assert len(q)==1; page=q[0];page.get_pixmap(matrix=fitz.Matrix(3,3),alpha=False).save(P/'Figure_5_revised.png')
 (P/'Figure_5_revised.svg').write_text(page.get_svg_image(text_as_path=True),encoding='utf-8')
 # Pixel parity of retained top and family blocks (same renderer, integer-coordinate top).
 pa=p.get_pixmap(clip=fitz.Rect(0,0,p.rect.width,top),alpha=False);pb=page.get_pixmap(clip=fitz.Rect(0,0,p.rect.width,top),alpha=False)
 assert pa.width==pb.width and pa.height==pb.height
 aa=np.frombuffer(pa.samples,dtype=np.uint8).astype(int);bb=np.frombuffer(pb.samples,dtype=np.uint8).astype(int)
 print('Original top pixel agreement:',np.mean(aa==bb),'mean absolute difference',np.mean(abs(aa-bb)))
 assert np.mean(abs(aa-bb))<.1
pd.DataFrame([{'source':f.name,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in [a.original,a.traits,a.s4]]).to_csv(o/'source_manifest.tsv',sep='\t',index=False)
print(summary.to_string(index=False))
