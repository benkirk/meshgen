"""The environment is the one etc/conda-env.yaml pins, and shared code comes from this checkout."""
import re
import sys
from pathlib import Path

import numpy
import scipy

import meshgen

ROOT = Path(__file__).resolve().parents[2]


def pins():
    text = (ROOT / "etc/conda-env.yaml").read_text()
    return dict(re.findall(r"^\s*- ([\w-]+)=([\d.]+)", text, re.M))


def test_running_versions_are_the_pinned_ones():
    python = "%d.%d" % sys.version_info[:2]
    assert {"python": python, "numpy": numpy.__version__, "scipy": scipy.__version__} == pins()


def test_lock_files_agree_with_the_pins():
    locks = sorted((ROOT / "etc").glob("conda-env.*.lock.txt"))
    assert locks
    for lock in locks:
        locked = dict(re.findall(r"^([\w.-]+)=([^=]+)=", lock.read_text(), re.M))
        for name, version in pins().items():
            assert (locked[name] + ".").startswith(version + "."), "%s: %s" % (lock.name, name)


def test_shared_code_is_this_checkouts():
    assert Path(meshgen.__file__).resolve().parent == ROOT / "python/meshgen"
