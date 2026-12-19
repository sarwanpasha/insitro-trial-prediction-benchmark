import os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)  # feature tables are referenced relative to the repository root
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
