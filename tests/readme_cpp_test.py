#!/usr/bin/env python3
"""Compiles and runs README.md's C++ example. Usage: readme_cpp_test.py README CXX INCLUDE_DIRS LIBS... (INCLUDE_DIRS separated by ;)"""
import os
import re
import subprocess
import sys
import tempfile

readme, cxx, inc, libs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
code = re.findall(r"```cpp\n(.*?)```", open(readme).read(), re.S)
assert len(code) == 1, "README.md must have exactly one C++ block"
tmp = tempfile.mkdtemp()
src, exe = os.path.join(tmp, "ex.cpp"), os.path.join(tmp, "ex")
open(src, "w").write(code[0])
rpaths = [f"-Wl,-rpath,{os.path.dirname(os.path.abspath(l))}" for l in libs if os.path.isfile(l)]
incs = [f"-I{d}" for d in inc.split(";") if d]
subprocess.run([cxx, "-std=c++17"] + incs + [src, "-o", exe] + libs + rpaths, check=True)
out = subprocess.run([exe], capture_output=True, text=True, check=True).stdout
print(out)
vals = [float(x) for x in re.findall(r":\s+(\S+)", out)]
assert len(vals) == 2 and abs(vals[0] - 1 / 6) <= 0.1 / 6 and abs(vals[1] - 5 / 12) <= 0.1 * 5 / 12, out
