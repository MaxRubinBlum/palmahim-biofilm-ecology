#!/usr/bin/env python3
"""Recompute archived yield/diversity Spearman permutation checks from final source TSVs."""
import argparse
from itertools import permutations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True,help='Extracted Source Data directory')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args(); root=a.source/'Supporting/Yields'
    d=pd.read_csv(root/'DNA_yield_and_diversity.tsv',sep='\t')
    cols=['DNA_yield_ug','Competitive_mapping_input_read_records','SingleM_Shannon','rpS3_rarefied_Shannon']
    comparisons=[(cols[0],cols[2]),(cols[0],cols[3]),(cols[1],cols[2]),(cols[1],cols[3]),(cols[0],cols[1])]
    tests=[]
    for grp,df in [('All',d),('Reported_concentrations_only',d[d.Concentration_source=='Reported concentration']),('Carbonate_and_plastic',d[d.Substrate.isin(['Carbonate','Plastic'])]),('Carbonate',d[d.Substrate=='Carbonate']),('Plastic',d[d.Substrate=='Plastic'])]:
        n=len(df); rng=np.random.default_rng(42)
        if n<=8:
            idx=np.array(list(permutations(range(n))),dtype=np.int16); method='Exact permutation'
        else:
            idx=rng.random((99999,n)).argsort(axis=1); method='Monte Carlo permutation (seed 42)'
        for x,y in comparisons:
            xx=rankdata(df[x]); yy=rankdata(df[y])
            xx=(xx-xx.mean())/np.linalg.norm(xx-xx.mean()); yy=(yy-yy.mean())/np.linalg.norm(yy-yy.mean())
            rho=float(xx@yy); hits=int(np.sum(np.abs(yy[idx]@xx)>=abs(rho)-1e-12))
            pv=hits/len(idx) if n<=8 else (hits+1)/(len(idx)+1)
            tests.append([grp,n,x,y,rho,pv,method,len(idx)])
    t=pd.DataFrame(tests,columns=['Subset','n','X','Y','Spearman_rho','P_two_sided_nominal','Method','Permutations'])
    expected=pd.read_csv(root/'yield_correlations.tsv',sep='\t')
    pd.testing.assert_frame_equal(t,expected,check_exact=False,rtol=1e-7,atol=1e-8)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    t.to_csv(a.out,sep='\t',index=False,float_format='%.8g')
    print('PASS: all 25 archived yield/coverage/diversity comparisons reproduced')
if __name__=='__main__': main()
