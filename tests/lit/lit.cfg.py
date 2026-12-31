import os
import shutil
import lit.formats

config.name = "pepin"
config.test_format = lit.formats.ShTest(execute_external=False)
config.suffixes = [".dnf"]
config.test_source_root = os.path.dirname(__file__)

pepin = lit_config.params.get("pepin")
if not pepin:
    lit_config.fatal("pass -Dpepin=PATH_TO_PEPIN")
filecheck = lit_config.params.get("filecheck") or shutil.which("FileCheck") or shutil.which("filecheck")
if not filecheck:
    lit_config.fatal("FileCheck not found: pip install filecheck")
config.substitutions.append(("%pepin", os.path.abspath(pepin)))
config.substitutions.append(("%FileCheck", filecheck))
config.environment["PATH"] = os.environ.get("PATH", "")
