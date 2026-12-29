# -*- coding: utf-8 -*-
"""Tests for spextra database."""

import urllib
import pytest
import yaml

from astar_utils.cache_dir import SIM_DATA_CI_ENV

from spextra import downloads
from spextra.database import DefaultData, spextra_database
from spextra.libraries import ExtCurvesLibrary, FilterSystem, SpecLibrary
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


class TestDefaultData:
    @pytest.mark.parametrize("attr", ["filters", "extcurves", "spectra"])
    def test_attrs(self, attr, mock_defaultdata):
        assert hasattr(mock_defaultdata, attr)


@pytest.mark.parametrize(
    "library_class", [SpecLibrary, FilterSystem, ExtCurvesLibrary]
)
def test_library_str(library_class, subtests):
    for name in spextra_database[library_class.db_dir]:
        with subtests.test(library=name):
            library = library_class(name)
            text = str(library)
            assert name in text
            assert ("wave_unit:" in text) == ("wave_unit" in library.read_kwargs)
            assert ("flux_unit:" in text) == (
                library_class is SpecLibrary and "flux_unit" in library.read_kwargs
            )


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
