"""Small synthetic tests; the full real-data audit requires submission ZIPs."""
import sys, tempfile, unittest, zipfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_submission import equivalent, unpack, validate, sha
from replay_figures import restore_shared_files

class VerifyTests(unittest.TestCase):
    def test_cells(self):
        for a, b in [(None, ''), (True, 'TRUE'), (0, '0.0'), (1.23, '1.2300000000001'), ('MAG124', 'MAG124')]:
            self.assertTrue(equivalent(a,b))
        for a, b in [(None,'0'), (False,'TRUE'), (1.23, '1.24'), ('MAG124','MAG125')]:
            self.assertFalse(equivalent(a,b))
    def test_extract(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            with zipfile.ZipFile(p/'ok.zip','w') as z:
                z.writestr('data/example.tsv','a\tb\n1\t2\n')
            unpack(p/'ok.zip', p/'ok')
            self.assertEqual((p/'ok/data/example.tsv').read_text(), 'a\tb\n1\t2\n')
            with zipfile.ZipFile(p/'bad.zip','w') as z:
                z.writestr('../escape.txt','test')
            with self.assertRaisesRegex(ValueError, 'Unsafe ZIP path'):
                unpack(p/'bad.zip', p/'bad')
    def test_incomplete_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            (p/'manifest.tsv').write_text('path\tbytes\tsha256\tdata_rows\n')
            with self.assertRaisesRegex(ValueError,r'Expected \d+ unique source manifest records'):
                validate(p,p)


    def test_shared_files(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            src=p/'canonical.tsv';src.write_text('x\n1\n')
            (p/'manifest.tsv').write_text('path\tsha256\ncanonical.tsv\t'+sha(src)+'\n')
            aliases=p/'shared_files.tsv'
            aliases.write_text('supplementary_path\tcanonical_path\na/alias.tsv\tcanonical.tsv\n')
            restore_shared_files(p)
            self.assertEqual((p/'a/alias.tsv').read_bytes(),src.read_bytes())
            (p/'a/alias.tsv').write_text('different')
            with self.assertRaisesRegex(ValueError,'Conflicting shared file'):
                restore_shared_files(p)
            aliases.write_text('supplementary_path\tcanonical_path\n../escape.tsv\tcanonical.tsv\n')
            with self.assertRaisesRegex(ValueError,'Unsafe shared file path'):
                restore_shared_files(p)

if __name__=='__main__': unittest.main()
