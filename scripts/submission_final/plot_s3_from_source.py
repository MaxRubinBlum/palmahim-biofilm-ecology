#!/usr/bin/env python3
"""Combine the two final S3 panels without changing their numeric plot inputs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    p=pd.read_csv(a.source/'descriptive_pairwise_data.tsv',sep='\t')
    d=pd.read_csv(a.source/'null_plot_data.tsv',sep='\t')
    long=pd.concat([p.rename(columns={'sample1':'sample'})[['panel','sample','hellinger_bray']],
                    p.rename(columns={'sample2':'sample'})[['panel','sample','hellinger_bray']]])
    means=long.groupby(['panel','sample'],sort=True).hellinger_bray.mean().reset_index()
    keys=['taxonomic','original_guild','original_primary']
    values=[means.loc[means.panel==k,'hellinger_bray'].to_numpy() for k in keys]
    assert all(len(v)==18 for v in values) and len(d)==18
    panels=[('original_guild','Original four guilds'),
            ('original_primary','Original primary-production traits'),
            ('revised_primary_core','Revised primary production (core)'),
            ('revised_primary_inclusive','Revised primary production (inclusive)'),
            ('metabolic_core','Six metabolic traits (core)'),
            ('metabolic_inclusive','Six metabolic traits (inclusive)')]
    schemes=[('global','Unrestricted shuffle'),('domain_abundance','Domain × abundance'),
             ('within_order','Within order')]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,
                         'pdf.fonttype':42,'svg.fonttype':'none'})
    fig=plt.figure(figsize=(7.6,8.45),facecolor='white')
    ax=fig.add_axes([.25,.56,.55,.40])
    bx=fig.add_axes([.35,.09,.62,.36])
    ax.boxplot(values,positions=[1,2,3],widths=.55,showfliers=False,showmeans=False,
               medianprops={'linewidth':1.4})
    for i,v in enumerate(values,1):
        ax.scatter(i+np.linspace(-.11,.11,len(v)),v,s=15,alpha=.75,zorder=3)
        ax.scatter(i,np.mean(v),s=35,marker='D',zorder=4)
        ax.text(i+.34,np.mean(v),f'{np.mean(v):.3f}',fontsize=8,va='center')
    ax.set_xticks([1,2,3],['MAG\ncomposition','Ecological\nguilds','Primary\nproduction'])
    ax.set_xlim(.5,3.75);ax.set_ylim(0,.82)
    ax.set_ylabel('Mean Bray–Curtis dissimilarity')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2,linewidth=.6);ax.set_axisbelow(True)
    y=np.arange(len(panels))[::-1]
    for (scheme,label),offset in zip(schemes,[.12,-.10,-.32]):
        z=d[d['null']==scheme].set_index('panel').loc[[k for k,_ in panels]]
        m=z.null_mean.to_numpy();lo=z.null_q025.to_numpy();hi=z.null_q975.to_numpy()
        bx.errorbar(m,y+offset,xerr=np.array([m-lo,hi-m]),fmt='o',markersize=3.8,
                    capsize=2.2,elinewidth=1.3,label=label,zorder=2)
    obs=d[d['null']=='global'].set_index('panel').loc[[k for k,_ in panels],'observed']
    bx.scatter(obs,y+.34,marker='D',s=27,label='Observed',zorder=4)
    bx.set_yticks(y,[name for _,name in panels])
    bx.set_ylim(-.52,len(panels)-.42);bx.set_xlim(.035,.19)
    bx.set_xticks([.04,.06,.08,.10,.12,.14,.16,.18])
    bx.set_xlabel('Mean Bray–Curtis dissimilarity (Hellinger-transformed profiles)')
    bx.tick_params(axis='y',length=0,pad=9)
    bx.spines[['top','right','left']].set_visible(False)
    bx.grid(axis='x',alpha=.2,linewidth=.6);bx.set_axisbelow(True)
    handles,labels=bx.get_legend_handles_labels()
    idx=[labels.index(x) for x in ['Observed','Unrestricted shuffle','Domain × abundance','Within order']]
    bx.legend([handles[i] for i in idx],[labels[i] for i in idx],loc='lower left',
              bbox_to_anchor=(0,1.015),frameon=False,ncol=2,fontsize=8.5,
              columnspacing=1.5,handlelength=2.3,borderaxespad=0)
    fig.text(.025,.965,'a',fontweight='bold',fontsize=13)
    fig.text(.025,.45,'b',fontweight='bold',fontsize=13)
    a.out.mkdir(parents=True,exist_ok=True)
    for ext in ('pdf','svg','png'):
        fig.savefig(a.out/f'Supplementary_Figure_S3.{ext}',dpi=400,facecolor='white')
    plt.close(fig)

if __name__=='__main__':main()
