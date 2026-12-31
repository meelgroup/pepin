import os
import re
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
EXAMPLE = os.path.join(ROOT, "python", "examples", "example.py")


def test_readmes_show_the_example():
    example = open(EXAMPLE).read()
    for readme in ["README.md", os.path.join("python", "README.md")]:
        path = os.path.join(ROOT, readme)
        if not os.path.exists(path):  # not in every sdist or wheel test
            continue
        blocks = re.findall(r"```python\n(.*?)```", open(path).read(), re.S)
        assert example in blocks, f"{readme} does not show python/examples/example.py"


def test_example_runs():
    out = subprocess.run([sys.executable, EXAMPLE], capture_output=True, text=True, check=True).stdout
    vals = [float(x) for x in re.findall(r":\s+(\S+)", out)]
    assert len(vals) == 3
    assert abs(vals[0] - 1 / 6) <= 0.1 / 6
    assert abs(vals[1] - 5 / 12) <= 0.1 * 5 / 12
    assert abs(vals[2] - 327680) <= 0.1 * 327680
