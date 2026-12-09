import os
import shutil
import sys

import pytest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "workflow", "lib"))
sys.path.insert(0, os.path.join(REPO, "workflow", "scripts"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def pytest_configure(config):
    config.addinivalue_line("markers", "integration: runs the real workflow on synthetic data (slow, needs tools)")


@pytest.fixture
def repo_dir():
    return REPO


@pytest.fixture
def defaults(repo_dir):
    from clips4u.config import load_yaml

    return load_yaml(os.path.join(repo_dir, "config", "default_config.yaml"))


def have_tools(*tools):
    return all(shutil.which(t) for t in tools)
