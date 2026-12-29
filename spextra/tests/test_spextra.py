# -*- coding: utf-8 -*-
"""Tests for class Spextrum."""
from pathlib import Path

import pytest

import numpy as np
from numpy import testing as npt
import astropy.units as u
from astropy.constants import c
from synphot import SpectralElement, SourceSpectrum, units

from spextra import Spextrum, Passband, SpecLibrary, spextra_database
from spextra.containers import NAME_REGEX, SpectrumContainer
from spextra.exceptions import ConstructorError, SpextraError, NotInLibraryError

spextra_database.data_dir = Path(__file__).parent.parent.parent / "database"
assert spextra_database.data_dir.exists()


# TODO: function scope might be better to isolate tests, but check performance
# offline seems to be about a 50% increase in runtime for function scope
@pytest.fixture(scope="class", name="spec")
def simple_spectrum():
    return Spextrum("kc96/s0")


# TODO: function scope might be better to isolate tests, but check performance
# offline seems to be about a 50% increase in runtime for function scope
@pytest.fixture(scope="class", name="bb_spec")
def black_body_spectrum():
    # Note: used to be Spextrum.black_body_spectrum(filter_curve="g") in a very
    #       old version...
    return Spextrum.black_body_spectrum(filter_curve="SLOAN/SDSS.z")


@pytest.mark.parametrize("name", [
    "brown/IRAS08572+3915",
    "irtf/M1+III",
    "etc/marcs/p/t4000_z+0.00",
    "etc/marcs/s/t4000_g+0.0_m1.0_z+0.00",
])
def test_spectrum_name_with_plus(name):
    spectrum = SpectrumContainer(name)
    library, basename = name.rsplit("/", 1)
    assert spectrum.library.name == library
    assert spectrum.basename == basename
    assert spectrum.is_in_library


def test_spectrum_names_in_database():
    for library in spextra_database["libraries"]:
        for basename in SpecLibrary(library):
            name = f"{library}/{basename}"
            assert NAME_REGEX.fullmatch(name), name


def test_plus_in_library_name_is_invalid():
    with pytest.raises(ConstructorError):
        SpectrumContainer("brown+/IRAS08572+3915")


def test_make_passband_no_file():
    with pytest.raises(SpextraError) as e_info:
        _ = Passband.from_file(filename="blablabla")
        print(e_info)


class TestPassbandInstances:
    def test_alias(self):
        passband = Passband("U")
        assert isinstance(passband, SpectralElement)

    @pytest.mark.webtest
    def test_svo(self):
        """Test downloading from SVO."""
        # Use a file that is not stored in this repository.
        # passband = Passband("Paranal/HAWKI.Ks")
        passband = Passband("F110W")
        assert isinstance(passband, SpectralElement)

    def test_database(self):
        passband = Passband("elt/micado/Y")
        assert isinstance(passband, SpectralElement)

    def test_database_dash(self):
        passband = Passband("elt/micado/I-long")
        assert isinstance(passband, SpectralElement)

    def test_database_underscore(self):
        passband = Passband("elt/micado/H2_1-0S1")
        assert isinstance(passband, SpectralElement)

    def test_filename(self, mock_dir):
        passband = Passband.from_file(filename=mock_dir / "Y.dat")
        assert isinstance(passband, SpectralElement)


@pytest.mark.webtest
class TestSpextrumInstances:
    """
    This class tests whether each method return the correct instances
    it also tests whether the methods are functional
    but it doesn't test for correct outputs see cls:TestSpextrum for that
    """

    def test_load(self, spec):
        assert isinstance(spec, Spextrum)

    def test_sub_class(self):
        assert issubclass(Spextrum, SourceSpectrum)

    def test_redshift(self, spec):
        sp2 = spec.redshift(z=1)
        assert isinstance(sp2, Spextrum)

    def test_add_emi_lines(self, spec):
        sp2 = spec.add_emi_lines([5000, 6000], [10, 20], [1e-15, 2e-15])
        assert isinstance(sp2, Spextrum)

    def test_add_abs_lines(self, spec):
        sp2 = spec.add_abs_lines([5000, 6000], [15, 20], [10, 12])
        assert isinstance(sp2, Spextrum)

    @pytest.mark.parametrize("unit", [u.mag, u.STmag, u.ABmag])
    @pytest.mark.parametrize("waves", [np.arange(1e4, 2.7e4, 100) * u.AA, None])
    def test_flat_spectrum(self, unit, waves):
        sp = Spextrum.flat_spectrum(
            waves=waves,
            amplitude=10*unit,
        )
        assert isinstance(sp, Spextrum)

    def test_mul_with_scalar(self, spec):
        sp2 = spec * 2
        assert isinstance(sp2, Spextrum)

    def test_sum_spectra(self, spec):
        sp2 = Spextrum("pickles/a0v")
        sp = spec + sp2
        assert isinstance(sp, Spextrum)

    def test_scale_to_magnitude(self, spec):
        sp2 = spec.scale_to_magnitude(amplitude=15*u.ABmag, filter_curve="g")
        assert isinstance(sp2, Spextrum)

    def test_rebin_spectra(self, spec):
        new_waves = np.linspace(np.min(spec.waveset),
                                np.max(spec.waveset),
                                100)
        sp2 = spec.rebin_spectra(new_waves=new_waves)
        assert isinstance(sp2, Spextrum)

    def test_get_magnitude(self):
        sp = Spextrum("pickles/a0v")
        mag = sp.get_magnitude("elt/micado/Y", system_name="AB")
        assert isinstance(mag, u.Quantity)

    @pytest.mark.webtest
    def test_black_body_spectrum(self, bb_spec):
        assert isinstance(bb_spec, Spextrum)

    @pytest.mark.webtest
    def test_black_body_spectrum_units(self):
        bb = Spextrum.black_body_spectrum(
            temperature=9500*u.K,
            amplitude=0*u.ABmag,
            filter_curve="V",
            waves=np.arange(3e3, 8e3, 100) * u.AA,
        )
        assert isinstance(bb, Spextrum)
        bb = Spextrum.black_body_spectrum(
            temperature=9500*u.K,
            amplitude=0*u.ABmag,
            filter_curve="V",
            waves=None,
        )
        assert isinstance(bb, Spextrum)

    @pytest.mark.webtest
    def test_powerlaw_units(self):
        spec = Spextrum.powerlaw(
            x_0=9500*u.AA,
            amplitude=0*u.ABmag,
            filter_curve="V",
            waves=np.arange(3e3, 8e3, 100) * u.AA,
        )
        assert isinstance(spec, Spextrum)
        spec = Spextrum.powerlaw(
            x_0=9500*u.AA,
            amplitude=0*u.ABmag,
            filter_curve="V",
            waves=None,
        )
        assert isinstance(spec, Spextrum)

    @pytest.mark.webtest
    def test_photons_in_range(self, bb_spec):
        counts = bb_spec.photons_in_range(wmin=4000, wmax=5000)
        assert isinstance(counts, u.Quantity)

    @pytest.mark.webtest
    def test_smooth(self, bb_spec):
        # Note: The previous value throws am undersampling warning. Since this
        #       test is only about isinstance, just use a value that doesn't.
        #       This could maybe also be solved by passing a custom waves
        #       parameter to black_body_spectrum.
        # sp2 = sp.smooth(10*(u.m / u.s))
        sp2 = bb_spec.smooth(150*(u.km / u.s))
        assert isinstance(sp2, Spextrum)

    @pytest.mark.webtest
    def test_redden(self, bb_spec):
        sp2 = bb_spec.redden("calzetti/starburst", Ebv=0.1)
        assert isinstance(sp2, Spextrum)

    def test_deredden(self, bb_spec):
        sp2 = bb_spec.redden("gordon/smc_bar", Ebv=0.1)
        assert isinstance(sp2, Spextrum)

    def testing_nesting(self, spec):
        sp = (
            spec.redshift(z=1)
            .scale_to_magnitude(amplitude=15*u.ABmag, filter_curve="g")
            .redden("calzetti/starburst", Ebv=0.1)
        )
        assert isinstance(sp, Spextrum)


class TestSpextrum:

    def test_wrong_load(self):
        with pytest.raises(NotInLibraryError):
            Spextrum("kc96/wrong_name")

    @pytest.mark.parametrize("unit", [u.mag, u.STmag, u.ABmag])
    def test_ref_spectrum_is_right(self, unit):
        sp1 = Spextrum.flat_spectrum(amplitude=10*unit)
        sp2 = Spextrum.flat_spectrum(amplitude=11*unit)
        if unit == u.mag:
            flux1 = sp1(sp1.waveset[(sp1.waveset.value > 7000 - 200) &
                                    (sp1.waveset.value < 7000 + 200)]).value
            flux2 = sp2(sp2.waveset[(sp2.waveset.value > 7000 - 200) &
                                    (sp2.waveset.value < 7000 + 200)]).value

        else:
            waves = np.arange(1000, 1e4, 1) * u.AA
            flux1 = sp1(waves)
            flux2 = sp2(waves)

        npt.assert_allclose(np.mean(flux1 / flux2), 10**0.4)

    @pytest.mark.webtest
    @pytest.mark.parametrize("unit", [u.mag, u.ABmag, u.STmag])
    def test_correct_scaling(self, unit, spec):
        sp1 = spec.scale_to_magnitude(
            amplitude=14*unit, filter_curve="SLOAN/SDSS.rprime_filter")
        sp2 = spec.scale_to_magnitude(
            amplitude=15*unit, filter_curve="SLOAN/SDSS.rprime_filter")

        flux1 = sp1(sp1.waveset[(sp1.waveset.value > 6231 - 200) &
                                (sp1.waveset.value < 6231 + 200)]).value
        flux2 = sp2(sp2.waveset[(sp2.waveset.value > 6231 - 200) &
                                (sp2.waveset.value < 6231 + 200)]).value

        npt.assert_allclose(np.mean(flux1 / flux2), 10**0.4)

    @pytest.mark.webtest
    @pytest.mark.parametrize("filt", ["U", "B", "V", "R", "I", "J", "H", "Ks"])
    def test_vega2ab(self, filt):
        """
        test if the convertion between AB and Vega is correct
        conversions taken from:
        http://www.astronomy.ohio-state.edu/~martini/usefuldata.html

        absolute tolerance set to 0.15 mag to account for filter differences

        Parameters
        ----------
        filt: str
            name of the filter
        """
        ab2vega = {
            "U": 0.79,  # magAB - magVega taken from
            "B": -0.09,  #
            "V": 0.02,
            "R": 0.21,
            "I": 0.45,
            "J": 0.91,
            "H": 1.39,
            "Ks": 1.85,
        }

        sp = Spextrum.flat_spectrum(amplitude=0*u.ABmag)

        magAB = sp.get_magnitude(filt, system_name="AB")
        magVega = sp.get_magnitude(filt, system_name="vega")

        diff = magAB.value - magVega.value

        npt.assert_allclose(diff, ab2vega[filt], atol=0.15)

    @pytest.mark.webtest
    @pytest.mark.parametrize("spec_name", ["vega", "sun", "brown/NGC5992"])
    @pytest.mark.parametrize(
        "filters",
        [
            ["2MASS/2MASS.Ks", "elt/micado/Ks"],
            ["J", "elt/micado/J"],
            # ["Generic/Bessell.B", "B"],
        ],
    )
    def test_magnitudes(self, spec_name, filters):
        sp = Spextrum(spec_name)
        filter1 = filters[0]
        filter2 = filters[1]
        mag1 = sp.get_magnitude(filter_curve=filter1)
        mag2 = sp.get_magnitude(filter_curve=filter2)

        npt.assert_allclose(mag1.value, mag2.value, atol=0.3)

    def test_hz2angstrom(self):

        waves = np.array([1, 2, 3]) * u.Hz
        flux = np.array([1, 1, 2]) * units.FLAM

        sp = Spextrum.from_arrays(waves, flux)

        inwaves = c.value / waves.value
        outwaves = sp.waveset.to(u.m).value

        npt.assert_allclose(inwaves[::-1], outwaves)

    def test_spectrum_cut(self, spec):
        w1 = 3001*u.AA
        w2 = 4000*u.AA
        sp2 = spec.cut(w1, w2)
        npt.assert_allclose(
            sp2.wave_min.value,
            w1.value,
            atol=np.abs(sp2.waveset[0].value - sp2.waveset[1].value),
        )
