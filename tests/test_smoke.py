import subprocess
import sys
import unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.bulk_normalization import normalize_target

class Smoke(unittest.TestCase):
 def test_runner_cli(self):
  result=subprocess.run([sys.executable,str(ROOT/'scripts/run_all.py'),'--help'],capture_output=True,text=True)
  self.assertEqual(result.returncode,0,result.stderr)
 def test_components_import(self):
  import src.bulk_loading
  import src.bulk_normalization
  self.assertTrue(callable(normalize_target))

if __name__=='__main__':unittest.main()
