# -*- coding: utf-8 -*-
"""Tests for class Spextrum."""

import pytest

import numpy as np
from numpy import testing as npt
import astropy.units as u
from astropy.constants import c
from synphot import SpectralElement, SourceSpectrum, units

from spextra import Spextrum, Passband, ExtinctionCurve
from spextra.exceptions import (
    ArgumentError,
    NotInLibraryError,
    SpextraError,
)


@pytest.fixture(name="spec")
def simple_spectrum():
    return Spextrum("kc96/s0")


@pytest.fixture(name="bb_spec")
def black_body_spectrum():
    # Note: used to be Spextrum.black_body_spectrum(filter_curve="g") in a very
    #       old version...
    return Spextrum.black_body_spectrum(filter_curve="SLOAN/SDSS.z")


@pytest.fixture(name="flat_spec")
def flat_st_spectrum():
    """Spectrum with the same flux (in FLAM) at all wavelengths."""
    return Spextrum.flat_spectrum(amplitude=10*u.STmag)


def test_make_passband_no_file():
    with pytest.raises(SpextraError) as e_info:
        _ = Passband.from_file(filename="blablabla")
        print(e_info)


class TestPassbandInstances:
    def test_alias(self, fake_remote):
        passband = Passband("U")
        assert isinstance(passband, SpectralElement)
        assert fake_remote.requests == ["filter_systems/etc/U.dat"]

    def test_svo(self, fake_remote):
        """Test downloading from SVO."""
        passband = Passband("g")
        assert isinstance(passband, SpectralElement)
        assert fake_remote.requests == ["SLOAN/SDSS.g"]

    def test_svo_bundled(self):
        passband = Passband("Paranal/HAWKI.Ks")
        assert isinstance(passband, SpectralElement)

    def test_database(self, fake_remote):
        passband = Passband("etc/Y")
        assert isinstance(passband, SpectralElement)

    def test_name_with_dash(self):
        passband = Passband("Gemini/NIRI.Lprime-G0207w")
        assert isinstance(passband, SpectralElement)

    def test_name_with_underscore(self):
        passband = Passband("GTC/OSIRIS.F657_filter")
        assert isinstance(passband, SpectralElement)

    def test_filename(self, mock_dir):
        passband = Passband.from_file(filename=mock_dir / "Y.dat")
        assert isinstance(passband, SpectralElement)


class TestPassbandShapes:
    def test_gaussian(self):
        passband = Passband.gaussian(
            center=5500*u.AA, fwhm=100*u.AA, peak=0.8)
        assert isinstance(passband, Passband)
        waves = [1000, 5450, 5500, 5550, 10000] * u.AA
        npt.assert_allclose(passband(waves), [0, 0.4, 0.8, 0.4, 0], atol=1e-9)

    def test_gaussian_units(self):
        passband = Passband.gaussian(
            center=(5500*u.AA).to(u.THz, equivalencies=u.spectral()),
            fwhm=10*u.nm, peak=0.8)
        waves = [5450, 5500, 5550] * u.AA
        npt.assert_allclose(passband(waves), [0.4, 0.8, 0.4])

    def test_square(self):
        passband = Passband.square(
            wmin=5000*u.AA, wmax=6000*u.AA, transmission=0.8)
        assert isinstance(passband, Passband)
        waves = [1000, 4999, 5001, 5500, 5999, 6001, 10000] * u.AA
        npt.assert_allclose(passband(waves), [0, 0, 0.8, 0.8, 0.8, 0, 0])

    @pytest.mark.parametrize("unit", [u.um, u.THz])
    def test_square_units(self, unit):
        # Note: the minimum wavelength is the maximum frequency.
        limits = ([5000, 6000] * u.AA).to(unit, equivalencies=u.spectral())
        passband = Passband.square(limits.min(), limits.max(), 0.8)
        waves = [4999, 5001, 5999, 6001] * u.AA
        npt.assert_allclose(passband(waves), [0, 0.8, 0.8, 0])


@pytest.mark.parametrize("instance", [
    lambda path: Passband.gaussian(5500*u.AA, 100*u.AA, 1),
    lambda path: Passband.from_vectors([5000, 6000], [1, 1]),
    lambda path: Passband.from_file(path, wave_unit="um"),
    lambda path: ExtinctionCurve.from_vectors([5000, 6000], [3, 3]),
    lambda path: ExtinctionCurve.from_file(str(path), wave_unit="um"),
])
def test_repr_without_name(instance, mock_dir):
    instance = instance(mock_dir / "Y.dat")
    assert type(instance).__name__ in repr(instance)


class TestFilterArguments:
    """Test the different ways of specifying a filter for all methods."""

    METHODS = {
        "get_magnitude": {},
        "scale_to_magnitude": {"amplitude": 15*u.ABmag},
        "photons_in_range": {},
        "get_flux": {},
    }

    @pytest.fixture(params=METHODS)
    def method(self, request, flat_spec):
        """Return callable which only needs the `filter_curve` argument."""
        def _method(filter_curve):
            result = getattr(flat_spec, request.param)(
                filter_curve=filter_curve, **self.METHODS[request.param])
            if isinstance(result, Spextrum):
                return result(5500*u.AA).value
            return result.value
        return _method

    @pytest.fixture
    def filter_file(self, tmp_path):
        path = tmp_path / "box.dat"
        waves = np.arange(5000, 6001, 10)
        np.savetxt(path, np.c_[waves, np.full_like(waves, 0.8, dtype=float)])
        return path

    def test_instance(self, method):
        name = "SLOAN/SDSS.rprime_filter"
        passband = Passband(name)
        element = SpectralElement(passband.model)
        npt.assert_allclose(method(passband), method(name))
        npt.assert_allclose(method(element), method(name))

    def test_filename(self, method, filter_file):
        expected = method(Passband.from_file(filter_file))
        npt.assert_allclose(method(filter_file), expected)
        npt.assert_allclose(method(str(filter_file)), expected)

    def test_raises_without_filter(self, method):
        with pytest.raises(ArgumentError, match="specify"):
            method(None)

    @pytest.mark.parametrize("name", ["black_body_spectrum", "powerlaw"])
    def test_constructors(self, name):
        passband = Passband.square(5000*u.AA, 6000*u.AA, 1)
        spec = getattr(Spextrum, name)(
            amplitude=15*u.ABmag, filter_curve=passband)
        mag = spec.get_magnitude(passband)
        npt.assert_allclose(mag.value, 15)
        assert "Passband" in repr(spec)

        with pytest.raises(ArgumentError, match="specify"):
            getattr(Spextrum, name)()


class TestWavelengthRange:
    @pytest.mark.parametrize("limits", [
        (5000, 6000),
        (6000, 5000),
        (5000*u.AA, 6000*u.AA),
        (0.5*u.um, 0.6*u.um),
    ])
    def test_get_flux(self, flat_spec, limits):
        flux = flat_spec.get_flux(*limits)
        expected = flat_spec(5500*u.AA, flux_unit=units.FLAM)
        assert flux.unit == units.FLAM
        npt.assert_allclose(flux.value, expected.value, rtol=1e-3)

    @pytest.mark.parametrize("limits", [
        (5000, 6000),
        (6000, 5000),
        (5000*u.AA, 6000*u.AA),
        (0.5*u.um, 0.6*u.um),
    ])
    def test_photons_in_range(self, flat_spec, limits):
        counts = flat_spec.photons_in_range(*limits, area=2*u.cm**2)
        waves = np.linspace(5000, 6000, 1001) * u.AA
        expected = 2 * np.trapezoid(flat_spec(waves).value, waves.value)
        npt.assert_allclose(counts.value, expected, rtol=1e-3)

    @pytest.mark.parametrize("method", ["get_flux", "photons_in_range"])
    @pytest.mark.parametrize("limits", [
        {}, {"wmin": 5000}, {"wmax": 6000*u.AA},
    ])
    def test_raises_for_missing_limits(self, flat_spec, method, limits):
        with pytest.raises(ArgumentError, match="wmin/wmax"):
            getattr(flat_spec, method)(**limits)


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

    @pytest.mark.usefixtures("fake_remote")  # for vega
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
        sp2 = spec.scale_to_magnitude(
            amplitude=15*u.ABmag, filter_curve="SLOAN/SDSS.rprime_filter")
        assert isinstance(sp2, Spextrum)

    def test_rebin_spectra(self, spec):
        new_waves = np.linspace(np.min(spec.waveset),
                                np.max(spec.waveset),
                                100)
        sp2 = spec.rebin_spectra(new_waves=new_waves)
        assert isinstance(sp2, Spextrum)

    def test_get_magnitude(self):
        sp = Spextrum("pickles/a0v")
        mag = sp.get_magnitude("Paranal/HAWKI.J", system_name="AB")
        assert isinstance(mag, u.Quantity)

    def test_black_body_spectrum(self, bb_spec):
        assert isinstance(bb_spec, Spextrum)

    def test_black_body_spectrum_units(self):
        bb = Spextrum.black_body_spectrum(
            temperature=9500*u.K,
            amplitude=0*u.ABmag,
            filter_curve="Generic/Bessell.V",
            waves=np.arange(3e3, 8e3, 100) * u.AA,
        )
        assert isinstance(bb, Spextrum)
        bb = Spextrum.black_body_spectrum(
            temperature=9500*u.K,
            amplitude=0*u.ABmag,
            filter_curve="Generic/Bessell.V",
            waves=None,
        )
        assert isinstance(bb, Spextrum)

    def test_powerlaw_units(self):
        spec = Spextrum.powerlaw(
            x_0=9500*u.AA,
            amplitude=0*u.ABmag,
            filter_curve="Generic/Bessell.V",
            waves=np.arange(3e3, 8e3, 100) * u.AA,
        )
        assert isinstance(spec, Spextrum)
        spec = Spextrum.powerlaw(
            x_0=9500*u.AA,
            amplitude=0*u.ABmag,
            filter_curve="Generic/Bessell.V",
            waves=None,
        )
        assert isinstance(spec, Spextrum)

    def test_photons_in_range(self, bb_spec):
        counts = bb_spec.photons_in_range(wmin=4000, wmax=5000)
        assert isinstance(counts, u.Quantity)

    def test_smooth(self, bb_spec):
        # Note: The previous value throws am undersampling warning. Since this
        #       test is only about isinstance, just use a value that doesn't.
        #       This could maybe also be solved by passing a custom waves
        #       parameter to black_body_spectrum.
        # sp2 = sp.smooth(10*(u.m / u.s))
        sp2 = bb_spec.smooth(150*(u.km / u.s))
        assert isinstance(sp2, Spextrum)

    def test_redden(self, bb_spec, fake_remote):
        sp2 = bb_spec.redden("calzetti/starburst", Ebv=0.1)
        assert isinstance(sp2, Spextrum)

    def test_deredden(self, bb_spec, fake_remote):
        sp2 = bb_spec.deredden("gordon/smc_bar", Ebv=0.1)
        assert isinstance(sp2, Spextrum)

    def test_nesting(self, spec, fake_remote):
        sp = (
            spec.redshift(z=1)
            .scale_to_magnitude(amplitude=15*u.ABmag,
                                filter_curve="SLOAN/SDSS.rprime_filter")
            .redden("calzetti/starburst", Ebv=0.1)
        )
        assert isinstance(sp, Spextrum)


class TestSpextrum:

    def test_wrong_load(self):
        with pytest.raises(NotInLibraryError):
            Spextrum("kc96/wrong_name")

    @pytest.mark.usefixtures("fake_remote")  # for vega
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

    @pytest.mark.usefixtures("fake_remote")  # for vega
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

    @pytest.mark.parametrize("sign, method",
                             [(-1, "redden"), (1, "deredden")])
    def test_reddening_changes_flux(self, bb_spec, fake_remote, sign, method):
        sp2 = getattr(bb_spec, method)("calzetti/starburst", Ebv=0.1)
        waves = np.arange(3000, 8000, 100) * u.AA
        expected = 10**(sign * 0.4 * fake_remote.EXTINCTION * 0.1)
        npt.assert_allclose(sp2(waves) / bb_spec(waves), expected)

    @pytest.mark.remote_data(
        *(f"filter_systems/etc/{filt}.dat" for filt in "UBVRIJH"),
        "libraries/ref/vega.fits",
    )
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

    @pytest.mark.remote_data(
        "filter_systems/etc/J.dat",
        "libraries/ref/vega.fits",
        "libraries/ref/sun.fits",
        "libraries/brown/NGC5992.dat",
    )
    @pytest.mark.parametrize("spec_name", ["vega", "ref/sun", "brown/NGC5992"])
    @pytest.mark.parametrize(
        "filters",
        [
            ["2MASS/2MASS.Ks", "Paranal/HAWKI.Ks"],
            ["J", "2MASS/2MASS.J"],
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
