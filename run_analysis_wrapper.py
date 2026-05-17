import os, runpy, sys
# Ensure working directory is project folder
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
print('CWD:', here)
print('PY:', sys.executable)
runpy.run_path('analyze_md.py', run_name='__main__')
