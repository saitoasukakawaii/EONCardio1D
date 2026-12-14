import hashlib
import io
from pathlib import Path
import tempfile
import unittest
import warnings
import zipfile
from inspect_upload import inspect

class TestIntake(unittest.TestCase):
    def test_nested(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'source.zip';inner=io.BytesIO()
            with zipfile.ZipFile(inner,'w') as z:z.writestr('reference/flow.csv','0,1\n1,2\n')
            with zipfile.ZipFile(p,'w') as z:z.writestr('supplement.zip',inner.getvalue());z.writestr('README.txt','test')
            r=inspect(p)
            self.assertFalse(r['publisher_verified']);self.assertEqual(r['sha256'],hashlib.sha256(p.read_bytes()).hexdigest())
            self.assertEqual(r['members'][0]['members'][0]['sha256'],hashlib.sha256(b'0,1\n1,2\n').hexdigest())
    def test_unsafe(self):
        with tempfile.TemporaryDirectory() as d:
            for name in ('../bad','/abs','C:/bad','dir\\bad'):
                p=Path(d)/'bad.zip'
                with zipfile.ZipFile(p,'w') as z:z.writestr(name,'bad')
                with self.assertRaises(ValueError):inspect(p)
    def test_duplicate(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bad.zip'
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                with zipfile.ZipFile(p,'w') as z:z.writestr('a','1');z.writestr('a','2')
            with self.assertRaises(ValueError):inspect(p)
if __name__=='__main__':unittest.main()
