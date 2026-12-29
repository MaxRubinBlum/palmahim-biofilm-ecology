#!/usr/bin/env python3
"""Small synthetic regression tests; no RNA data or external executables."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import audit_read_competition as a

def pair(q, contig='MAG124_1', score=(-2,-3), mq=42, start=20):
    s1,s2=score
    return ([q,'99',contig,str(start),str(mq),'4M','=','80','64','ACGT','ABCD',f'AS:i:{s1}',f'YS:i:{s2}'],
            [q,'147',contig,'80',str(mq),'4M','=',str(start),'-64','AGTC','WXYZ',f'AS:i:{s2}',f'YS:i:{s1}'])

def line(r):return '\t'.join(r)+'\n'

class TestAudit(unittest.TestCase):
    def test_selection_strand_containment_and_cap(self):
        g=dict(gene='g',Chr='MAG124_1',Start=10,End=40,Strand='-')
        ls=[line(pair(f'q{i}')[0]) for i in range(10)]
        ls+= [line(pair('outside',start=39)[0])]
        selected,n=a.candidate_gene_reads(ls,[g],3)
        self.assertEqual(n['g'],10)
        self.assertEqual(selected['g'],set(sorted((f'q{i}' for i in range(10)),key=a.qname_hash)[:3]))
        self.assertEqual(a.candidate_gene_reads(ls,[{**g,'Strand':'+'}],3)[1]['g'],0)
    def test_reverse_read_reconstruction(self):
        self.assertEqual(a.original_seq(pair('x')[1]),('GACT','ZYXW'))
    def test_replay_and_alternative_evidence(self):
        original={q:pair(q) for q in ('tie','better','retained','other','nonconcordant')}
        baseline=dict(original)
        competitive={**original,'tie':pair('tie','ASM__one',mq=1),
                     'better':pair('better','ASM__two',score=(-1,-1),mq=30),
                     'other':pair('other','MAG999_1',mq=3)}
        cp=[r.copy() for r in original['nonconcordant']]
        cp[0][1]='97';cp[1][1]='145';competitive['nonconcordant']=tuple(cp)
        alternatives={'tie':[('ASM__one',20,23,-5),('MAG124_1',20,23,-5)],
                      'better':[('ASM__two',20,23,-2),('ASM__one',20,23,-5)],
                      'retained':[('MAG124_1',20,23,-5)],
                      'other':[('MAG999_1',20,23,-5)],
                      'nonconcordant':[]}
        g=dict(gene='g',sample='PT9')
        r,h,qc=a.summarize('PT9',[g],{'g':set(original)},{'g':5},original,baseline,competitive,alternatives,2)
        x=r[0];self.assertEqual(x['asm_tie'],1);self.assertEqual(x['asm_better'],1)
        self.assertEqual(x['other_mag'],1);self.assertEqual(x['default_original_MAG_q20'],1)
        self.assertEqual(x['default_nonconcordant'],1);self.assertEqual(x['no_equal_better_assembly_observed'],3)
        self.assertEqual(qc['k_cap_reached'],2)
        self.assertEqual(sum(x['support_pairs'] for x in h),3)
        with self.assertRaises(ValueError):
            a.summarize('PT9',[g],{'g':set(original)},{'g':5},original,{**baseline,'tie':pair('tie',start=22)},competitive,alternatives,2)
    def test_parse_secondary_and_primary(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'tmp.sam';orig={'q':pair('q')}
            second=[r.copy() for r in pair('q','ASM__other')]
            for r in second:r[1]=str(int(r[1])+256)
            p.write_text(''.join(line(r) for r in orig['q']))
            self.assertEqual(a.parse_default(p,orig),orig)
            p.write_text(''.join(line(r) for r in orig['q']+tuple(second)))
            self.assertEqual(len(a.alt_hits(p,orig)['q']),2)
    def test_sequence_overlap(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);(p/'reference').mkdir()
            (p/'reference'/'MAG_plus_assembly.fasta').write_text('>MAG124_1\n'+'A'*100+'\n>ASM__x\n'+'T'*100+'\n')
            h=[dict(gene='g',competitor='ASM__x',support_pairs=3,min_read1_start=10,max_read1_end=20)]
            g=[dict(gene='g',Chr='MAG124_1',Start=1,End=100,Strand='+')]
            def fake(cmd,log,stdout):
                Path(stdout).write_text('g\tASM__x\t99.5\t100\t1\t100\t100\t1\t100\t1e-20\t200\n')
            with patch.object(a.shutil,'which',return_value='/mock/blastn'),patch.object(a,'run',side_effect=fake):
                a.sequence_check(p,g,h,p,p,1)
            row=list(a.rows(p/'CDS_overlap.tsv'))[0]
            self.assertEqual(row['classification'],'near_identical_CDS')
            self.assertEqual(row['overlaps_read1_envelope'],'1')

if __name__=='__main__':unittest.main()
