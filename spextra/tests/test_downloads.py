# -*- coding: utf-8 -*-
"""Tests for downloading and caching of files.

Most of these run against a local server (see ``fake_remote``), so they use the
actual download machinery without network access. The only tests which contact
the real servers are the ones in ``TestLiveServers``.
"""

import sys
from types import SimpleNamespace

import pytest
import requests
from astropy.io.votable.exceptions import E19

from spextra import Passband, downloads, spextra_database
from spextra.configuration import config
from spextra.exceptions import SpextraError

DB_FILE = "filter_systems/etc/U.dat"
SVO_FILTER = "SLOAN/SDSS.g"


@pytest.fixture
def sim_data_dir(monkeypatch, tmp_path, fake_remote):
    """Pretend that ScopeSim_Data is installed."""
    root = tmp_path / "scopesim_data"
    monkeypatch.setitem(sys.modules, "scopesim_data",
                        SimpleNamespace(cache_dir=root))
    return root / config.package_name


class TestFetchDataFile:
    def test_downloads_to_cache(self, fake_remote, empty_cache):
        path = downloads.fetch_data_file(DB_FILE)
        assert path == empty_cache / DB_FILE
        assert path.read_bytes() == fake_remote.files[DB_FILE]
        assert fake_remote.requests == [DB_FILE]

    def test_second_call_is_served_from_cache(self, fake_remote):
        first = downloads.fetch_data_file(DB_FILE)
        second = downloads.fetch_data_file(DB_FILE)
        assert first == second
        assert fake_remote.requests == [DB_FILE]

    def test_replaces_outdated_file(self, fake_remote):
        downloads.fetch_data_file(DB_FILE)
        fake_remote.add_file(DB_FILE, b"new content")
        path = downloads.fetch_data_file(DB_FILE)
        assert path.read_bytes() == b"new content"
        assert fake_remote.requests == [DB_FILE, DB_FILE]

    def test_retries_download(self, fake_remote):
        fake_remote.failures = config.retry
        assert downloads.fetch_data_file(DB_FILE).exists()
        assert len(fake_remote.requests) == config.retry + 1

    def test_raises_when_download_fails(self, fake_remote, empty_cache):
        fake_remote.failures = config.retry + 1
        with pytest.raises(requests.HTTPError):
            downloads.fetch_data_file(DB_FILE)
        assert not (empty_cache / DB_FILE).exists()

    def test_raises_for_wrong_hash(self, fake_remote, empty_cache):
        fake_remote.files[DB_FILE] = b"corrupted"
        with pytest.raises(ValueError, match="hash"):
            downloads.fetch_data_file(DB_FILE)
        assert not (empty_cache / DB_FILE).exists()

    def test_raises_for_file_not_in_registry(self, fake_remote):
        with pytest.raises(ValueError, match="registry"):
            downloads.fetch_data_file("bogus.dat")
        assert not fake_remote.requests

    def test_prefers_scopesim_data(self, fake_remote, sim_data_dir):
        path = sim_data_dir / DB_FILE
        path.parent.mkdir(parents=True)
        path.touch()
        assert downloads.fetch_data_file(DB_FILE) == path
        assert not fake_remote.requests


class TestDatabaseFetch:
    def test_prefers_data_dir(self, fake_remote):
        path = spextra_database.fetch("libraries/kc96/s0.fits")
        assert path == spextra_database.data_dir / "libraries/kc96/s0.fits"
        assert not fake_remote.requests

    def test_downloads_missing_file(self, fake_remote, empty_cache, tmp_path,
                                    monkeypatch):
        monkeypatch.setattr(spextra_database, "data_dir", tmp_path)
        assert spextra_database.fetch(DB_FILE) == empty_cache / DB_FILE
        assert fake_remote.requests == [DB_FILE]


class TestDownloadSVOFilter:
    def test_downloads_to_cache(self, fake_remote, empty_cache):
        wave, trans = downloads.download_svo_filter(SVO_FILTER)
        assert wave.unit == "Angstrom"
        assert len(wave) == len(trans) > 0
        assert (empty_cache / "svo" / SVO_FILTER).exists()
        assert fake_remote.requests == [SVO_FILTER]

    def test_second_call_is_served_from_cache(self, fake_remote):
        downloads.download_svo_filter(SVO_FILTER)
        downloads.download_svo_filter(SVO_FILTER)
        assert fake_remote.requests == [SVO_FILTER]

    def test_uses_bundled_filter(self, fake_remote):
        wave, _ = downloads.download_svo_filter("SLOAN/SDSS.z")
        assert len(wave) > 0
        assert not fake_remote.requests

    def test_prefers_scopesim_data(self, fake_remote, sim_data_dir):
        path = sim_data_dir / "svo" / SVO_FILTER
        path.parent.mkdir(parents=True)
        path.write_bytes(fake_remote.svo_filters[SVO_FILTER])
        downloads.download_svo_filter(SVO_FILTER)
        assert not fake_remote.requests

    def test_raises_when_download_fails(self, fake_remote, empty_cache):
        fake_remote.failures = 1
        with pytest.raises(requests.HTTPError):
            downloads.download_svo_filter(SVO_FILTER)
        assert not (empty_cache / "svo" / SVO_FILTER).exists()

    def test_passband_raises_for_unknown_filter(self, fake_remote):
        with pytest.raises(SpextraError, match="not found"):
            Passband("Bogus/Bogus.X")
        assert fake_remote.requests == ["Bogus/Bogus.X"]

    def test_unknown_filter_is_not_cached(self, fake_remote, empty_cache):
        name = "Bogus/Bogus.X"
        with pytest.raises(ValueError):
            downloads.download_svo_filter(name)
        assert not (empty_cache / "svo" / name).exists()

        # Filter was added to the SVO in the meantime.
        fake_remote.svo_filters[name] = fake_remote.svo_filters[SVO_FILTER]
        wave, _ = downloads.download_svo_filter(name)
        assert len(wave) > 0
        assert fake_remote.requests == [name, name]

    def test_unreadable_reply_is_not_cached(self, fake_remote, empty_cache):
        fake_remote.svo_filters[SVO_FILTER] = b"<html>Maintenance</html>"
        with pytest.raises(E19):  # not a VOTable
            downloads.download_svo_filter(SVO_FILTER)
        assert not (empty_cache / "svo" / SVO_FILTER).exists()


@pytest.mark.webtest
class TestLiveServers:
    """Check that the actual servers provide what we expect.

    Always starts with an empty cache, to not silently use an existing copy.
    """

    def test_database(self, empty_cache):
        # This includes the check of the known hash.
        path = downloads.fetch_data_file(DB_FILE)
        assert path == empty_cache / DB_FILE
        assert path.exists()

    def test_svo(self, empty_cache):
        # Use a filter that is not stored in this repository.
        wave, trans = downloads.download_svo_filter("HST/WFC3_IR.F110W")
        assert (empty_cache / "svo" / "HST" / "WFC3_IR.F110W").exists()
        assert wave.unit == "Angstrom"
        assert 0 < trans.max() <= 1
