# -*- coding: utf-8 -*-
"""Pytest setup and global fixtures.

Tests fall into three categories:

- By default, tests must not use the network. This is enforced: any request to
  something other than the local machine raises an error. Tests that need files
  which are not part of this repository can use the ``fake_remote`` fixture.
- Tests marked ``remote_data(*files)`` need the *real* content of files from the
  database. If ScopeSim_Data is installed and contains all of those files, they
  are run as normal offline tests, otherwise they are treated as ``webtest``.
- Tests marked ``webtest`` may use the network.
"""

import hashlib
import io
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, unquote, urlparse

import numpy as np
import pytest
import requests
from astropy.io import fits

import astar_utils.cache_dir
from astar_utils.cache_dir import find_cached_file

from spextra import downloads, spextra_database
from spextra.configuration import config, __data_dir__

from . import PATH_HERE

REPO_DATABASE = PATH_HERE.parent.parent / "database"
SVO_FILTER_DIR = __data_dir__ / "svo"


def _is_available_offline(filename: str) -> bool:
    try:
        find_cached_file(Path(filename), config.package_name,
                         extra_dirs=[__data_dir__], include_home_cache=False)
    except FileNotFoundError:
        return False
    return True


# Needs to run before pytest evaluates the "-m" option.
@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(items):
    """Treat ``remote_data`` tests as ``webtest`` if any file is missing."""
    for item in items:
        marker = item.get_closest_marker("remote_data")
        if marker and not all(map(_is_available_offline, marker.args)):
            item.add_marker("webtest")


# This is a hook and not an autouse fixture to also include the setup of
# fixtures with a wider scope.
@pytest.hookimpl(wrapper=True)
def pytest_runtest_protocol(item):
    """Block all non-local requests in tests not marked as ``webtest``."""
    if item.get_closest_marker("webtest"):
        return (yield)

    original_send = requests.adapters.HTTPAdapter.send

    def guarded_send(self, request, *args, **kwargs):
        if urlparse(request.url).hostname != "127.0.0.1":
            raise RuntimeError(
                f"Test not marked as 'webtest' tried to access {request.url}")
        return original_send(self, request, *args, **kwargs)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(requests.adapters.HTTPAdapter, "send", guarded_send)
        return (yield)


@pytest.fixture(scope="package")
def mock_dir():
    return PATH_HERE / "mocks"


@pytest.fixture(autouse=True)
def repo_database(monkeypatch):
    """Use the index files and spectra which are part of this repository."""
    assert REPO_DATABASE.exists()
    monkeypatch.setattr(spextra_database, "data_dir", REPO_DATABASE)


@pytest.fixture
def empty_cache(monkeypatch, tmp_path):
    """Pretend this is a fresh install: no ScopeSim_Data, empty home cache."""
    home_cache = tmp_path / ".astar"
    cache_dir = home_cache / config.package_name

    # None makes any attempt to import this raise an ImportError.
    monkeypatch.setitem(sys.modules, "scopesim_data", None)
    monkeypatch.setattr(astar_utils.cache_dir, "HOME_CACHE", home_cache)
    monkeypatch.setattr(config, "_write_cache_dir", cache_dir)
    monkeypatch.setattr(downloads.retriever, "path", cache_dir)
    return cache_dir


def _make_fits(flux_name, flux_unit, flux_func) -> bytes:
    """Create FITS file in the format of the database, from 0.1 to 5 um."""
    waves = np.geomspace(1e3, 5e4, 500)
    hdul = fits.HDUList([
        fits.PrimaryHDU(),
        fits.BinTableHDU.from_columns([
            fits.Column(name="WAVELENGTH", format="D", unit="angstroms",
                        array=waves),
            fits.Column(name=flux_name, format="D", unit=flux_unit,
                        array=flux_func(waves)),
        ]),
    ])
    buffer = io.BytesIO()
    hdul.writeto(buffer)
    return buffer.getvalue()


def _make_filter(center, width) -> bytes:
    """Create ASCII box filter in the format of the database, in um."""
    waves = np.linspace(center - width, center + width, 101)
    trans = np.where(np.abs(waves - center) < width / 2, 0.9, 0.)
    lines = ["# wavelength transmission"]
    lines += [f"{wave:.6f} {tran:.6f}" for wave, tran in zip(waves, trans)]
    return "\n".join(lines).encode()


class FakeRemote:
    """Configurable content, behaviour and request log of the fake server.

    Stands in for both the spextra database and the SVO filter service. The
    data are synthetic, i.e. they have the right format, but tests must not
    expect any physically meaningful results from them.
    """

    EXTINCTION = 3.  # constant Av/E(B-V) of all curves

    def __init__(self, registry):
        self.registry = registry
        self.requests = []  # path (database) or filter ID (SVO) of each request
        self.failures = 0  # Number of 503s before responding normally

        self.files = {}
        self.add_file("filter_systems/etc/U.dat", _make_filter(.36, .06))
        self.add_file("filter_systems/elt/micado/Y.dat",
                      _make_filter(1.04, .15))
        self.add_file("filter_systems/elt/micado/I-long.dat",
                      _make_filter(.87, .14))
        self.add_file("filter_systems/elt/micado/H2_1-0S1.dat",
                      _make_filter(2.12, .02))
        curve = _make_fits("Av/E(B-V)", "extinction",
                           lambda waves: np.full_like(waves, self.EXTINCTION))
        self.add_file("extinction_curves/calzetti/starburst.fits", curve)
        self.add_file("extinction_curves/gordon/smc_bar.fits", curve)
        self.add_file("libraries/ref/vega.fits",
                      _make_fits("FLUX", "flam",
                                 lambda waves: 3.6e-9 * (waves / 5500)**-3))

        # The SVO doesn't use an error status code for unknown filters.
        self.svo_error = (SVO_FILTER_DIR / "None" / "None.None").read_bytes()
        self.svo_filters = {
            "SLOAN/SDSS.g": (SVO_FILTER_DIR / "SLOAN" / "SDSS.z").read_bytes(),
        }

    def add_file(self, filename: str, content: bytes):
        """Serve `content` as `filename` and register the matching hash."""
        assert filename in self.registry, "not a real database file"
        self.files[filename] = content
        self.registry[filename] = hashlib.sha256(content).hexdigest()

    def respond(self, url):
        """Return HTTP status code and response body."""
        url = urlparse(url)
        if url.path == "/svo":
            name = parse_qs(url.query)["ID"][0]
            body = self.svo_filters.get(name, self.svo_error)
        else:
            name = unquote(url.path).removeprefix("/database/")
            body = self.files.get(name)

        self.requests.append(name)
        if self.failures > 0:
            self.failures -= 1
            return 503, b""
        if body is None:
            return 404, b""
        return 200, body


@pytest.fixture
def fake_remote(monkeypatch, empty_cache):
    """Redirect all downloads to a local server, starting with empty caches."""
    monkeypatch.setattr(downloads.retriever, "registry",
                        downloads.retriever.registry.copy())
    state = FakeRemote(downloads.retriever.registry)

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            status, body = state.respond(self.path)
            self.send_response(status)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever,
                              kwargs={"poll_interval": 0.01}, daemon=True)
    thread.start()

    url = f"http://127.0.0.1:{server.server_port}"
    monkeypatch.setattr(downloads.retriever, "base_url", f"{url}/database/")
    monkeypatch.setattr(downloads, "SVO_URL", f"{url}/svo")
    # Never send requests for the local server through a proxy.
    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    # No waiting between retries, to keep the tests fast.
    monkeypatch.setattr("pooch.core.time.sleep", lambda seconds: None)

    yield state

    server.shutdown()
    server.server_close()
    thread.join()
