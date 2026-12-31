import os
import sys
import lit.formats

config.name = "pepin"
config.test_format = lit.formats.ShTest(execute_external=False)
config.suffixes = [".dnf"]
config.test_source_root = os.path.dirname(__file__)

pepin = lit_config.params.get("pepin")
if not pepin:
    lit_config.fatal("pass -Dpepin=PATH_TO_PEPIN")
outputcheck = lit_config.params.get("outputcheck") or os.path.join(
    os.path.dirname(config.test_source_root), "OutputCheck", "bin", "OutputCheck")
if not os.path.exists(outputcheck):
    lit_config.fatal("OutputCheck not found: git submodule update --init")
config.substitutions.append(("%pepin", os.path.abspath(pepin)))
config.substitutions.append(("%OutputCheck", f"{sys.executable} {outputcheck} --comment=c"))
config.environment["PATH"] = os.environ.get("PATH", "")
