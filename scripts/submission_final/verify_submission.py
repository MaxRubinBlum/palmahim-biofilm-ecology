#!/usr/bin/env python3
"""Validate the submission-final Source Data and Supplementary Tables ZIPs.
Reads archived inputs, never modifies them; fails on missing/mismatched evidence.
"""
import argparse, csv, gzip, hashlib, json, math, re, statistics, tempfile, zipfile
from itertools import zip_longest
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl

def require(cond, message):
    if not cond:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def unpack(path, dest):
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None, f'Invalid ZIP: {path}')
        for n in z.namelist():
            p = Path(n)
            require(not p.is_absolute() and '..' not in p.parts, f'Unsafe ZIP path: {n}')
        z.extractall(dest)

def records(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def equivalent(a,b):
    if a in (None,'') and b in (None,''):
        return True
    if isinstance(a,bool):
        return str(a).lower()==str(b).lower()
    if isinstance(a,(int,float)):
        try: return math.isclose(a,float(b),rel_tol=1e-12,abs_tol=1e-14)
        except (ValueError,TypeError): return False
    return str(a)==str(b)

def validate(s,t,metadata=None):
    result={}
    m=records(s/'manifest.tsv')
    require(len(m)==319 and len(set(r['path'] for r in m))==319,'Expected 319 unique source manifest records')
    for row in m:
        p=s/row['path']
        require(p.is_file() and p.stat().st_size==int(row['bytes']) and sha(p)==row['sha256'], f'Source mismatch: {row["path"]}')
        if row['data_rows']:
            raw=gzip.decompress(p.read_bytes()) if p.suffix=='.gz' else p.read_bytes()
            require(len(raw.splitlines())-1==int(row['data_rows']),f'Row count mismatch: {p}')
    require(set(r['path'] for r in m)=={str(p.relative_to(s)) for p in s.rglob('*') if p.is_file()}-{'manifest.tsv','README.md'},'Source file coverage mismatch')
    result['source_verified_files']=len(m)
    checks=records((metadata/'workbook_checksums.tsv') if metadata else (t/'file_checksums.tsv'))
    require(len(checks)==9,'Expected all nine supplementary workbooks')
    for r in checks:
        p=t/r['file']; require(p.is_file() and sha(p)==r['sha256'] and p.stat().st_size==int(r['bytes']),f'Workbook mismatch: {p}')
    result['workbooks_verified']=len(checks)
    n=0; wm=records((metadata or t)/'workbook_manifest.tsv')
    for p in sorted(t.glob('*.xlsx')):
        wb=openpyxl.load_workbook(p,read_only=True,data_only=False)
        sheet_records=[r for r in wm if r['Workbook']==p.name]
        require(len(sheet_records)==len(wb.sheetnames) and {r['New worksheet'] for r in sheet_records}==set(wb.sheetnames),f'Workbook sheet inventory mismatch: {p.name}')
        for row in sheet_records:
            src=s/row['Source in Source Data archive']
            sheet=wb[row['New worksheet']]
            if not src.is_file():
                continue
            n+=1
            with src.open(encoding='utf-8-sig',newline='') as f:
                for i,(a,b) in enumerate(zip_longest(sheet.values,csv.reader(f,delimiter='\t'),fillvalue=()),1):
                    require(all(equivalent(v,z) for v,z in zip_longest(a,b,fillvalue=None)),f'Sheet mismatch {p.name}/{sheet.title} row {i}')
        wb.close()
    require(n==59,'Expected 59 direct sheet-to-source comparisons')
    result['worksheets_indexed']=len(wm)
    require(len(wm)==124,'Expected 124 worksheets in workbook manifest')
    result['worksheet_comparisons']=n
    def read(p,**kw): return pd.read_csv(s/p,sep='\t',**kw)
    def check(name,value,expected,tol=1e-6):
        if isinstance(expected,(int,float)): require(math.isclose(float(value),expected,rel_tol=tol,abs_tol=tol),f'{name}: {value} != {expected}')
        else: require(value==expected,f'{name}: {value} != {expected}')
        result[name]=float(value) if isinstance(expected,float) else int(value) if isinstance(expected,int) else value
    w=openpyxl.load_workbook(next(t.glob('*S3_ATLAS*')),read_only=True,data_only=True)
    it=w['genome_quality'].values; g=pd.DataFrame(it,columns=next(it));w.close()
    check('MAG_count',g.MAG.nunique(),565);check('bacterial_MAGs',(g.Domain=='Bacteria').sum(),559)
    check('joint_completeness_contamination_QC',((g['Completeness (%)']>90)&(g['Contamination (%)']<5)).sum(),348)
    check('quality_score_gt90',(g['Quality score']>90).sum(),229)
    require(np.allclose(g['Quality score'],g['Completeness (%)']-5*g['Contamination (%)']),'Unexpected CheckM2 score formula')
    meta=read('Supporting/Sample_structure/sample_inventory.tsv').set_index('sample')
    check('metagenomes',len(meta),19);check('biofilm_subsamples',(meta.role=='biofilm').sum(),18);check('biofilm_objects',meta.loc[meta.role=='biofilm','sampling_object_id'].nunique(),6)
    require(meta.loc['PM39','substrate_category']=='Plastic','Incorrect PM39 grouping')
    a=read('Figure_3/MAG_abundance_pct.tsv').set_index('MAG')
    require(a.shape==(565,19) and set(a.index)==set(g.MAG) and set(a.columns)==set(meta.index) and np.allclose(a.sum(),100),'Final abundance shape/normalization mismatch')
    sm=read('Figure_2/sample_recovery_exact.tsv');check('SingleM_exact_median_pct',sm.loc[sm.domain=='d__Bacteria','MAG_linked'].median(),52.2128,tol=1e-5)
    rp=read('Figure_2/rpS3_primary_results.tsv');check('rpS3_prokaryotic_median_pct',rp.MAG_linked_fractional_abundance_pct.median(),77.430976,tol=1e-5)
    rp=read('Supplementary_Figures_S9_S11/rps3_primary.tsv');check('rpS3_bacterial_median_pct',rp.Linked_pct.median(),77.966996,tol=1e-5)
    d=read('Figure_3/MAG_trait_matrix.tsv').set_index('MAG')
    for c,k in [('Methane oxidation',45),('Methanol oxidation',96),('Formate oxidation',138),('Sulfur oxidation',116),('Inorganic carbon fixation',116),('Extracellular CAZymes',116),('Extracellular peptidases',39)]:check('Fig3_carriers_'+c,int(d[c].sum()),k)
    links=read('Figure_3/taxon_trait_links.tsv');check('Fig3_possible_links',len(links),240);check('Fig3_displayed_links',links.displayed.sum(),122)
    ed=read('Figure_4/01_edges.tsv'); nodes=read('Figure_4/02_nodes.tsv');check('Fig4_edges',len(ed),490);check('Fig4_nodes',len(nodes),162)
    require(set(ed.source)|set(ed.target)==set(nodes.MAG),'Network node IDs do not match edges')
    check('Fig4_methanol_edges',(ed.metabolite=='methanol').sum(),138);check('Fig4_formate_edges',(ed.metabolite=='formate').sum(),352)
    f=read('Figure_5/validated_genomic_flags.tsv')
    check('Fig5_complete_pMMO',f.PmoABC_complete_cluster.sum(),44);check('Fig5_complete_sMMO',f.sMMO_six_archived.sum(),3);check('Fig5_complete_MMO_union',(f.PmoABC_complete_cluster|f.sMMO_six_archived).sum(),45)
    bio=meta.index[meta.role=='biofilm']
    sob=d.guild.eq('Sulfur-oxidizing autotroph')
    check('Thiotrichales_share_thiotroph_biofilms_pct',100*a.loc[sob & d.order.eq('Thiotrichales'),bio].sum().sum()/a.loc[sob,bio].sum().sum(),43.121833498974105)
    i=read('Supporting/Ecology_interaction_stage/input_MAG_table.tsv')
    mob=i[i.Ecological_guild.eq('Methanotroph')]
    check('original_methanotroph_MAGs',len(mob),56)
    check('original_methanotroph_T5SS_carriers',mob.T5SS.sum(),53)
    check('original_methanotroph_T5SS_pct',100*mob.T5SS.mean(),94.64285714285714)
    require(nodes.dropna(subset=['final_figure_number']).sort_values('final_figure_number').MAG.tolist()==['MAG100','MAG054','MAG098','MAG087','MAG477','MAG034','MAG104','MAG103','MAG028','MAG116','MAG049','MAG384','MAG133','MAG373','MAG377','MAG296','MAG012'],'Final Figure 4 labels mismatch')
    dp=read('Supporting/Dsr/DsrAB_paired_phylogenetic_evidence.tsv')
    dp=dp[dp.Both_complete70 & ~dp.Cross_model_ambiguous & dp.Unique_partner & dp.Direction_HMM.eq('Oxidative') & dp.Tree_family_A.eq('oxidative') & dp.Tree_family_B.eq('oxidative') & (dp.Occupancy_A>=.7)&(dp.Occupancy_B>=.7)]
    check('oxidative_DsrAB_validated_pairs',len(dp),84)
    ds=read('Supporting/Dsr/MAG_Dsr_validated.tsv');check('oxidative_Dsr_pair_MAGs',ds.Dsr_oxidative_pair_phylogeny.sum(),79);check('oxidative_Dsr_near_EFH_or_L',ds.Dsr_oxidative_pair_EFH_or_L_near.sum(),71)
    tr=read('Supporting/Transporters/MAG_transport_traits.tsv').set_index('MAG').loc[f.loc[f.PmoABC_complete_cluster|f.sMMO_six_archived,'MAG']]
    for c,k in [('POT',32),('specific_peptide_ABC',0),('selected_sugar_ABC',0)]:check('complete_MMO_'+c,tr[c].sum(),k)
    for n,one,ten in [('CAZymes',560,451),('MEROPS',565,542)]:
        v=read(f'Supporting/Polymer_interaction/{n}_distinct_CDS_per_MAG.tsv').eligible_distinct_CDS
        check(n+'_MAGs_ge1',(v>=1).sum(),one);check(n+'_MAGs_ge10',(v>=10).sum(),ten)
    bi=read('Supporting/B12/MAG_B12_integrated.tsv').set_index('MAG').reindex(a.index)
    prod=a.loc[bi.producer].sum();check('B12_producer_MAGs',bi.producer.sum(),97);check('B12_producer_mean_pct',prod.mean(),31.8736,tol=1e-5)
    check('B12_use_marker_mean_pct',a.loc[bi.any_unambiguous_dependent_marker].sum().mean(),96.2945,tol=1e-5)
    means=prod.groupby(meta.substrate_category).mean()
    plots=read('Supplementary_Figure_S7/Fig7_vitamin_habitat_totals.tsv').set_index('habitat')
    for hab,k in [('Carbonate',19.533967),('Plastic',49.858990),('Shark egg',69.487541)]:
        check('B12_'+hab,means[hab],k);require(math.isclose(means[hab],plots.loc[hab,'B12'],rel_tol=1e-10),'B12 figure mismatch')
    y=read('Supporting/Yields/DNA_yield_and_diversity.tsv');require(np.allclose(y.DNA_yield_ug,y.DNA_concentration_ng_uL*y.DNA_elution_volume_uL/1000),'DNA yield calculation mismatch')
    check('DNA_yield_min_ug',y.DNA_yield_ug.min(),.264);check('DNA_yield_max_ug',y.DNA_yield_ug.max(),63.84)
    yy=read('Supporting/Yields/RNA_yield.tsv');check('RNA_yield_min_ug',yy.RNA_yield_ug.min(),1.224);check('RNA_yield_max_ug',yy.RNA_yield_ug.max(),3.738)
    r=read('Supporting/RNA_competitive/baseline_audit.tsv');check('RNA_baseline_differing_CDS',r.CDS_with_different_counts.sum(),0)
    e=read('Supporting/RNA_stage6_gene_evidence/polymer_gene_expression.tsv.gz',low_memory=False)
    check('polymer_expression_records',len(e),37906)
    gh=e[e.source.eq('CAZy')&e.analysis_eligible.eq(True)&e.strict_extracellular.eq(True)&e.families.fillna('').str.contains(r'(?:^|[;,| ])GH16(?:$|[;,| ])',regex=True)]
    check('strict_extracellular_GH16_CDS',len(gh),56)
    for sample,expected in [('PT9',97.74481575),('PT10',92.07057100)]:
        q=gh[gh[sample]>=5];check(sample+'_MAG124_GH16_pct',q.loc[q.MAG=='MAG124',sample+'_TPM'].sum()/q[sample+'_TPM'].sum()*100,expected)
    for sub,tree,num in [('S2','gtdbtk.bac120.nwk',559),('S4','GtoTree.tre',87),('S5','GtoTree_QPN01.tre',53)]:
        raw=(s/f'Supplementary_Figure_{sub}'/tree).read_text(); tips=re.findall(r'(?<=[(,])([^():,]+)(?=:)',raw)
        check(sub+'_unique_tree_tips',len(set(tips)),num)
    raw=pd.read_csv(s/'Supplementary_Figure_S1/14.1.25_decoded_sbe16plus_with_oxygen.csv')
    al=pd.read_csv(s/'Supplementary_Figure_S1/Dive05_CTD_master_timeline_with_video.csv')
    pair=raw.merge(al,on='scan',validate='one_to_one',suffixes=('_raw','_aligned'));check('CTD_matched_scans',len(pair),512)
    for k in ('temperature_C','oxygen_umol_L_tau_corrected'):require(np.allclose(pair[k+'_raw'],pair[k+'_aligned'],rtol=0,atol=1e-11),'CTD mismatch: '+k)
    result['status']='PASS'
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-data',type=Path,required=True);p.add_argument('--tables',type=Path,required=True);p.add_argument('--report',type=Path);p.add_argument('--metadata',type=Path,default=Path(__file__).resolve().parents[2]/'provenance/submission_final',help='Directory with exact archive and workbook hashes and source crosswalk');a=p.parse_args()
    expected={name: digest for digest,name in (line.split(maxsplit=1) for line in (a.metadata/'archives.sha256').read_text().splitlines() if line.strip())}
    for path,name in [(a.source_data,'Palmahim_Source_Data.zip'),(a.tables,'Palmahim_Supplementary_Tables_final.zip')]:
        require(sha(path)==expected[name],f'Archive SHA256 mismatch: {path}')
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp);unpack(a.source_data,w/'source');unpack(a.tables,w/'tables')
        require(sha(w/'source/manifest.tsv')==sha(a.metadata/'source_manifest.tsv'),'Source manifest differs from repository snapshot')
        r=validate(w/'source',w/'tables',a.metadata)
    text=json.dumps(r,indent=2,sort_keys=True)+'\n';print(text,end='')
    if a.report:
        a.report.parent.mkdir(parents=True,exist_ok=True);a.report.write_text(text)
if __name__=='__main__':main()
