"""Build the optional nucleotide site-likelihood experiment."""
from pathlib import Path
import subprocess
import sysconfig
import pybind11

here=Path(__file__).resolve().parent
out=here/'_build';out.mkdir(exist_ok=True)
subprocess.run(['g++','-std=c++17','-O3','-march=native','-shared','-fPIC','-fopenmp',
    '-I'+sysconfig.get_path('include'),'-I'+pybind11.get_include(),str(here/'marker_refine.cpp'),
    '-o',str(out/('_marker_refine'+sysconfig.get_config_var('EXT_SUFFIX')))],check=True)
