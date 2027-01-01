# -*- coding: utf-8 -*-
"""Tests for spextra database."""

import subprocess
import sys
import urllib

import pytest
import yaml

from astar_utils.cache_dir import SIM_DATA_CI_ENV

from spextra import downloads
from spextra.database import DefaultData
from spextra.libraries import SpecLibrary
from spextra.configuration import config


@pytest.fixture(scope="class")
def mock_database(mock_dir):
    with (mock_dir / "index.yml").open(encoding="utf-8") as file:
        datacont = yaml.safe_load(file)
    return datacont


@pytest.fixture(scope="class")
def mock_defaultdata():
    return DefaultData.from_yamls()


@pytest.fixture(scope="module")
def url_result():
    url = config.database_url
    return urllib.parse.urlparse(url)


@pytest.mark.parametrize("attribute", ["scheme", "netloc", "path"])
def test_database_url(url_result, attribute):
    """test if a valid url"""
    assert getattr(url_result, attribute)


class TestDatabase:
    @pytest.mark.parametrize(
        "key", ["libraries", "extinction_curves", "filter_systems"]
    )
    def test_keys(self, key, mock_database):
        assert key in mock_database
        assert len(mock_database[key])


def test_import_without_network(tmp_path):
    # Needs a new process, because spextra is already imported here.
    code = (
        "import sys, socket, pathlib\n"
        "def fail(*args, **kwargs):\n"
        "    raise RuntimeError('tried to use network')\n"
        "socket.socket.connect = socket.getaddrinfo = fail\n"
        "sys.modules['scopesim_data'] = None\n"
        "pathlib.Path.home = lambda: pathlib.Path(sys.argv[1])\n"
        "import spextra\n"
        "assert spextra.DEFAULT_DATA.filters\n"
        "assert len(spextra.SpecLibrary('kc96'))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code, str(tmp_path)],
        capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr


class TestDefaultData:
    @pytest.mark.parametrize("attr", ["filters", "extcurves", "spectra"])
    def test_attrs(self, attr, mock_defaultdata):
        assert hasattr(mock_defaultdata, attr)


class TestSpecLibrary:
    def test_name(self, subtests, mock_database):
        for library_name in mock_database["libraries"]:
            with subtests.test(library=library_name):
                lib = SpecLibrary(library_name)
                assert lib.name == library_name

    def test_templates(self):
        name = "kc96"
        lib = SpecLibrary(name)
        assert "bulge" in lib.keys()

    @pytest.mark.parametrize("attribute", ["file_extension", "data_type"])
    def test_attr(self, subtests, mock_database, attribute):
        for library_name in mock_database["libraries"]:
            with subtests.test(library=library_name):
                lib = SpecLibrary(library_name)
                assert hasattr(lib, attribute)


class TestRegistryCacheDir:
    def test_default(self, monkeypatch):
        monkeypatch.delenv(SIM_DATA_CI_ENV, raising=False)
        assert downloads._get_registry_cache_dir() == config.cache_dir

    def test_scopesim_data_ci(self, monkeypatch, tmp_path):
        monkeypatch.setenv(SIM_DATA_CI_ENV, "1")
        monkeypatch.setattr(config, "_write_cache_dir", tmp_path)
        assert downloads._get_registry_cache_dir() == tmp_path
