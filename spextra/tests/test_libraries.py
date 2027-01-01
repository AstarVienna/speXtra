# -*- coding: utf-8 -*-
"""Tests for the different library classes."""

import pytest
import astropy.units as u

from spextra import (
    ExtCurvesLibrary,
    FilterSystem,
    SpecLibrary,
    spextra_database,
)
from spextra.downloads import retriever
from spextra.exceptions import ConstructorError, UnitError
from spextra.libraries import Library

LIBRARY_CLASSES = {
    "libraries": SpecLibrary,
    "filter_systems": FilterSystem,
    "extinction_curves": ExtCurvesLibrary,
}


@pytest.fixture
def data_dir(monkeypatch, tmp_path):
    """Use empty directory instead of the one from the repository."""
    path = tmp_path / "data_dir"
    path.mkdir()
    monkeypatch.setattr(spextra_database, "data_dir", path)
    return path


class TestConstructor:
    @pytest.mark.parametrize("cls", LIBRARY_CLASSES.values())
    def test_raises_without_name(self, cls):
        with pytest.raises(ConstructorError, match="name"):
            cls()

    @pytest.mark.parametrize("cls", [SpecLibrary, ExtCurvesLibrary])
    def test_raises_for_unknown_library(self, cls):
        with pytest.raises(ValueError, match="bogus not in DB"):
            cls("bogus")

    def test_unknown_filter_system_is_empty(self):
        # These might still be found in the SVO.
        assert len(FilterSystem("bogus")) == 0

    @pytest.mark.parametrize("cls, kwarg, name", [
        (SpecLibrary, "library_name", "kc96"),
        (FilterSystem, "filter_system", "etc"),
        (ExtCurvesLibrary, "curve_library", "calzetti"),
    ])
    def test_deprecated_argument(self, cls, kwarg, name):
        with pytest.warns(FutureWarning, match=kwarg):
            library = cls(**{kwarg: name})
        assert library.name == name


class TestMapping:
    def test_mapping(self):
        library = FilterSystem("etc")
        assert "V" in library
        assert "bogus" not in library
        assert library["V"] == "V-band"
        assert len(library) == len(list(library)) == 14

    def test_files(self):
        assert ExtCurvesLibrary("calzetti").files == ["starburst.fits"]
        assert "V.dat" in FilterSystem("etc").files


@pytest.mark.parametrize("category", LIBRARY_CLASSES)
def test_no_empty_libraries(subtests, category):
    for name in spextra_database[category]:
        with subtests.test(library=name):
            assert len(LIBRARY_CLASSES[category](name)) > 0


@pytest.mark.parametrize("category", LIBRARY_CLASSES)
def test_all_files_in_registry(subtests, category):
    """Files which are not in the registry can't be downloaded."""
    for name in spextra_database[category]:
        with subtests.test(library=name):
            library = LIBRARY_CLASSES[category](name)
            files = {f"{library.path}/{file}" for file in library.files}
            assert not files - retriever.registry.keys()


class TestUnits:
    def test_ascii(self):
        library = SpecLibrary("irtf")
        assert library.data_type == "ascii"
        assert library.read_kwargs["wave_unit"] == u.um
        assert library.read_kwargs["flux_unit"] == u.Unit("W m-2 um-1")

    def test_fits(self):
        # Units are defined in the files.
        library = SpecLibrary("kc96")
        assert library.data_type == "fits"
        assert library.read_kwargs.keys() == {"wave_col", "flux_col"}

    def test_raises_for_invalid_unit(self):
        with pytest.raises(UnitError, match="bogus"):
            Library._validate_units({"wave_unit": "bogus", "flux_unit": "FLAM"})


class TestStringRepresentation:
    @pytest.mark.parametrize("category", LIBRARY_CLASSES)
    def test_str(self, subtests, category):
        for name in spextra_database[category]:
            with subtests.test(library=name):
                library = LIBRARY_CLASSES[category](name)
                assert name in str(library)
                assert library.title in str(library)
                assert all(key in str(library) for key in library)

    def test_units(self):
        assert "wave_unit: um" in str(FilterSystem("etc"))
        assert "wave_unit: defined in" in str(SpecLibrary("kc96"))
        assert "flux_unit: defined in" in str(SpecLibrary("kc96"))
        assert "wave_unit: defined in" in str(ExtCurvesLibrary("gordon"))

    @pytest.mark.parametrize("cls, name", [
        (SpecLibrary, "kc96"),
        (FilterSystem, "etc"),
        (ExtCurvesLibrary, "gordon"),
    ])
    def test_repr(self, cls, name):
        assert repr(cls(name)) == f"{cls.__name__}({name!r})"


@pytest.mark.parametrize("cls, name", [
    (SpecLibrary, "kc96"),  # FITS files
    (FilterSystem, "etc"),  # ASCII files
    (ExtCurvesLibrary, "gordon"),
])
def test_download_all(cls, name, data_dir, fake_remote, empty_cache):
    library = cls(name)
    files = [f"{library.path}/{file}" for file in library.files]
    for file in files:
        fake_remote.add_file(file, file.encode())

    library.download_all()
    assert fake_remote.requests == files
    for file in files:
        assert (empty_cache / file).read_text() == file


class TestClearCache:
    def test_removes_only_this_library(self, data_dir, capsys):
        for name in ("kc96", "pickles"):
            path = data_dir / "libraries" / name
            path.mkdir(parents=True)
            (path / "file.fits").touch()

        SpecLibrary("kc96").clear_cache()
        assert not (data_dir / "libraries" / "kc96").exists()
        assert (data_dir / "libraries" / "pickles" / "file.fits").exists()
        assert "kc96 removed" in capsys.readouterr().out

    def test_raises_if_nothing_to_remove(self, data_dir, capsys):
        with pytest.raises(FileNotFoundError):
            SpecLibrary("kc96").clear_cache()
        assert "kc96 doesn't exist" in capsys.readouterr().out


@pytest.mark.parametrize("cls, name, attribute, replacement", [
    (SpecLibrary, "kc96", "library_name", lambda lib: lib.name),
    (SpecLibrary, "kc96", "templates", lambda lib: list(lib.items())),
    (SpecLibrary, "kc96", "template_names", lambda lib: list(lib.keys())),
    (SpecLibrary, "kc96", "template_comments", lambda lib: list(lib.values())),
    (FilterSystem, "etc", "filter_system", lambda lib: lib.name),
    (FilterSystem, "etc", "filters", lambda lib: list(lib.items())),
    (FilterSystem, "etc", "filter_names", lambda lib: list(lib.keys())),
    (FilterSystem, "etc", "filter_comments", lambda lib: list(lib.values())),
    (ExtCurvesLibrary, "gordon", "curves", lambda lib: list(lib.items())),
    (ExtCurvesLibrary, "gordon", "curve_names", lambda lib: list(lib.keys())),
    (ExtCurvesLibrary, "gordon", "curve_comments",
     lambda lib: list(lib.values())),
])
def test_deprecated_properties(cls, name, attribute, replacement):
    library = cls(name)
    with pytest.warns(FutureWarning, match=attribute):
        value = getattr(library, attribute)
    assert value == replacement(library)
