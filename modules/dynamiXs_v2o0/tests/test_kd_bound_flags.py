# ABOUTME: What the Kd loaders keep of a point whose fit decayed, failed or stopped on a bound.
# ABOUTME: Every fitted intensity is kept for I/I0; only a detected, unpinned position is a CSP.

"""
An intensity series and a shift series need different things from the same point.

A residue whose peak has DECAYED reports a near-zero intensity, and that zero IS the
measurement - blanking it from an I/I0 series invents a plateau that is not there. It
has no position, though, so it cannot contribute a chemical-shift perturbation.

The fits of such a peak are the ones labelled Failed (fitted free, it settles on a noise
maximum with an R-squared near zero) or stopped on an intensity bound (its box is sized
from its neighbours' seeds). Their intensity is still a fitted signal close to zero, and
a poor point can be excluded by hand in the viewer; their position is not a shift.

A fit that reported no sigma measured nothing: its values are placeholders.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

_DIR = Path(__file__).resolve().parent.parent / 'dynamiXs_Kd'
sys.path.insert(0, str(_DIR))

from kd_input import load_titration_tidy       # noqa: E402


def _row(point, assignment, **kw):
    base = {'spectrum_name': str(point), 'assignment': assignment,
            'ppm_x': 8.2, 'ppm_y': 121.5, 'height': 1.0e9, 'volume': 2.0e9,
            'quality': 'Excellent', 'r_squared': 0.99, 'detection_sigma': 40.0,
            'position_pinned': False, 'intensity_pinned': False}
    base.update(kw)
    return base


def _csv(tmp_path, rows):
    path = tmp_path / 'series_analysis_tidy.csv'
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def test_a_decayed_peak_keeps_its_intensity_and_loses_its_position(tmp_path):
    """Zero IS the measurement for I/I0; blanking it would invent a plateau. But
    there is no position to measure a shift from, so CSP must not see it."""
    path = _csv(tmp_path, [_row(0.0, 'A1'),
                           _row(1.0, 'A1', height=3.0e6, volume=5.0e6,
                                detection_sigma=0.8)])
    _, residues = load_titration_tidy(path)
    a1 = residues['A1']
    assert a1['height'][1] == pytest.approx(3.0e6), 'the decay is the measurement'
    assert pd.isna(a1['ppm_x'][1]) and pd.isna(a1['ppm_y'][1]), (
        'a peak that is gone has no position')


@pytest.mark.parametrize('sigma', [0.3, 2.2, 3.7, 4.6])
def test_a_failed_fit_keeps_its_intensity_and_loses_its_position(tmp_path, sigma):
    """A decayed peak fitted free settles on a noise maximum, at 3 sigma or a little
    more, with an R-squared near zero, and is labelled Failed. Its height still says the
    peak is gone."""
    path = _csv(tmp_path, [_row(0.0, 'A1'),
                           _row(1.0, 'A1', height=5.0e7, volume=9.0e7, quality='Failed',
                                r_squared=0.08, detection_sigma=sigma)])
    _, residues = load_titration_tidy(path)
    a1 = residues['A1']
    assert a1['height'][1] == pytest.approx(5.0e7)
    assert a1['volume'][1] == pytest.approx(9.0e7)
    assert pd.isna(a1['ppm_x'][1]) and pd.isna(a1['ppm_y'][1])
    assert a1['n_failed_points'] == 0, 'no point was lost to the failed fit'


def test_a_failed_fit_that_reported_no_sigma_is_blanked_everywhere(tmp_path):
    """It measured nothing: its height is a placeholder."""
    path = _csv(tmp_path, [_row(0.0, 'A1'),
                           _row(1.0, 'A1', height=5.0e8, volume=0.0, quality='Failed',
                                r_squared=0.0, detection_sigma=float('nan'),
                                position_pinned=float('nan'),
                                intensity_pinned=float('nan'))])
    _, residues = load_titration_tidy(path)
    a1 = residues['A1']
    for key in ('height', 'volume', 'ppm_x', 'ppm_y'):
        assert pd.isna(a1[key][1]), f'{key} survived a fit that measured nothing'
    assert a1['n_failed_points'] == 1


@pytest.mark.parametrize('quality,sigma', [('Poor', 0.4), ('Failed', 2.6), ('Good', 6.0)])
def test_an_intensity_pinned_point_keeps_its_intensity_and_loses_its_position(
        tmp_path, quality, sigma):
    """The fit stopped on an end of its intensity box. The value is still the fitted
    signal at that position; the position of such a fit is not a measured shift."""
    path = _csv(tmp_path, [_row(0.0, 'A1'),
                           _row(1.0, 'A1', height=4.0e6, volume=8.0e6, quality=quality,
                                detection_sigma=sigma, intensity_pinned=True)])
    _, residues = load_titration_tidy(path)
    a1 = residues['A1']
    assert a1['height'][1] == pytest.approx(4.0e6)
    assert a1['volume'][1] == pytest.approx(8.0e6)
    assert pd.isna(a1['ppm_x'][1]) and pd.isna(a1['ppm_y'][1])


def test_the_tracking_table_keeps_an_intensity_pinned_point_too(tmp_path):
    from kd_input import load_titration_tracking
    path = tmp_path / 'comprehensive_peak_tracking.csv'
    pd.DataFrame([{
        'Assignment': 'A1',
        '0_Position_X': 8.2, '0_Position_Y': 121.5, '0_Height': 1.0e9, '0_Volume': 2.0e9,
        '0_Quality': 'Excellent', '0_Detected': True,
        '0_Position_Pinned': False, '0_Intensity_Pinned': False,
        '1_Position_X': 8.2, '1_Position_Y': 121.5, '1_Height': 4.0e6, '1_Volume': 8.0e6,
        '1_Quality': 'Poor', '1_Detected': False,
        '1_Position_Pinned': False, '1_Intensity_Pinned': True}]).to_csv(path, index=False)
    _, residues = load_titration_tracking(path)
    a1 = residues['A1']
    assert a1['height'][1] == pytest.approx(4.0e6)
    assert a1['volume'][1] == pytest.approx(8.0e6)
    assert pd.isna(a1['ppm_x'][1]) and pd.isna(a1['ppm_y'][1])


def test_a_position_pinned_point_keeps_its_intensity_and_loses_its_position(tmp_path):
    """The position is the margin, not a shift; the intensity does not depend on it."""
    path = _csv(tmp_path, [_row(0.0, 'A1'),
                           _row(1.0, 'A1', height=7.0e8, volume=1.4e9,
                                position_pinned=True)])
    _, residues = load_titration_tidy(path)
    a1 = residues['A1']
    assert a1['height'][1] == pytest.approx(7.0e8)
    assert a1['volume'][1] == pytest.approx(1.4e9)
    assert pd.isna(a1['ppm_x'][1]) and pd.isna(a1['ppm_y'][1])


def test_a_legacy_csv_without_the_flags_still_loads(tmp_path):
    """A series run before the flags existed has no such columns at all. Refusing it
    would be worse than the risk; the flags are absent, not negative."""
    rows = []
    for point in (0.0, 1.0):
        row = _row(point, 'A1')
        for key in ('detection_sigma', 'position_pinned', 'intensity_pinned'):
            row.pop(key)
        rows.append(row)
    _, residues = load_titration_tidy(_csv(tmp_path, rows))
    assert all(not pd.isna(v) for v in residues['A1']['height'])
