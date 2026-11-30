# ABOUTME: Calculator for T2 relaxation times from T1 and T1rho measurements
# ABOUTME: Implements per-residue theta correction for off-resonance T1rho experiments

import numpy as np
import pandas as pd

from lunaNMR.utils.residue_order import residue_sort_key


# 1H/15N reference-frequency ratio, 1 / Xi(15N) with Xi = 0.101329118 (liquid NH3 scale):
# the 15N frequency a ppm offset is converted with = 1H frequency / this factor.
# Not gamma_H / gamma_N of the bare nuclei (9.862), which the spectral-density physics uses.
N15_GAMMA_RATIO = 9.869


def calculate_per_residue_theta(
    residue_ppm: float,
    carrier_ppm: float,
    omega1_hz: float,
    theta_nominal_deg: float,
    spec_freq_mhz: float
) -> float:
    """
    Calculate the effective spin-lock tilt angle for a residue from its chemical shift.

    For an off-resonance spin-lock placed at offset ``omega1 / tan(theta_nominal)``
    from the carrier (0 Hz when ``theta_nominal = 90°``), each residue experiences an
    effective offset ``delta_omega = spinlock_offset - residue_offset`` and tilt angle
    ``theta = arctan2(omega1, |delta_omega|)``.

    Args:
        residue_ppm: Chemical shift of the residue (15N ppm)
        carrier_ppm: Carrier frequency position (15N ppm)
        omega1_hz: Spin-lock field strength in Hz
        theta_nominal_deg: Nominal tilt angle at the carrier in degrees, in (0, 180)
        spec_freq_mhz: 1H spectrometer frequency in MHz (e.g., 600, 700, 800)

    Returns:
        Effective tilt angle in degrees for this residue
    """
    if not (0.0 < theta_nominal_deg < 180.0):
        raise ValueError(
            f"theta_nominal_deg must be in (0, 180), got {theta_nominal_deg}"
        )

    n15_freq_mhz = spec_freq_mhz / N15_GAMMA_RATIO
    theta_nominal_rad = np.radians(theta_nominal_deg)

    # Spin-lock carrier offset from the reference carrier: omega1 * cot(theta_nominal).
    # Using cos/sin handles theta = 90 deg smoothly (cos(pi/2) -> 0) with no special case.
    spinlock_offset_hz = (
        omega1_hz * np.cos(theta_nominal_rad) / np.sin(theta_nominal_rad)
    )

    residue_offset_hz = (residue_ppm - carrier_ppm) * n15_freq_mhz
    delta_omega_hz = spinlock_offset_hz - residue_offset_hz

    # arctan2 handles delta_omega_hz == 0 directly (-> pi/2 = 90 deg) with no discontinuity
    theta_effective_rad = np.arctan2(omega1_hz, np.abs(delta_omega_hz))
    return float(np.degrees(theta_effective_rad))


def calculate_R2_and_error_from_R1_R1rho(
    R1: float,
    R1rho: float,
    theta_deg: float,
    R1_err: float = 0.0,
    R1rho_err: float = 0.0,
) -> tuple[float, float]:
    """
    Invert the rotating-frame relaxation relation for R2_eff and its propagated error.

    From ``R1rho = R1 * cos^2(theta) + R2_eff * sin^2(theta)``, this returns:
        ``R2_eff = (R1rho - R1 * cos^2(theta)) / sin^2(theta)``
    together with the first-order uncertainty assuming independent ``R1`` and ``R1rho``
    errors:
        ``sigma(R2_eff) = sqrt((sigma(R1rho) / sin^2(theta))^2
                               + (sigma(R1) * cos^2(theta) / sin^2(theta))^2)``

    Note:
        Strictly, the inverted rate is ``R2_eff(omega_eff) = R2^0 + Rex(omega_eff)``.
        It equals the exchange-free transverse rate ``R2^0`` only when chemical exchange
        is absent or quenched by the spin-lock field.

    Args:
        R1: Longitudinal relaxation rate (s^-1)
        R1rho: Rotating-frame relaxation rate (s^-1)
        theta_deg: Effective tilt angle in degrees
        R1_err: Standard error of R1 (s^-1)
        R1rho_err: Standard error of R1rho (s^-1)

    Returns:
        Tuple ``(R2_eff, R2_eff_err)`` in s^-1
    """
    theta_rad = np.radians(theta_deg)
    sin2_theta = np.sin(theta_rad) ** 2
    cos2_theta = np.cos(theta_rad) ** 2

    # Avoid division by zero for theta near 0 or 180 deg
    if sin2_theta < 1e-6:
        raise ValueError(f"Theta {theta_deg}° is too close to 0°, cannot calculate R2")

    R2 = (R1rho - R1 * cos2_theta) / sin2_theta
    dR2_dR1rho = 1.0 / sin2_theta
    dR2_dR1 = -cos2_theta / sin2_theta
    R2_err = float(np.sqrt((dR2_dR1rho * R1rho_err) ** 2 + (dR2_dR1 * R1_err) ** 2))
    return float(R2), R2_err


def calculate_R2_from_R1_R1rho(
    R1: float,
    R1rho: float,
    theta_deg: float
) -> float:
    """
    Invert ``R1rho = R1 * cos^2(theta) + R2_eff * sin^2(theta)`` for ``R2_eff``.

    Strictly returns ``R2_eff(omega_eff) = R2^0 + Rex(omega_eff)`` (equal to ``R2^0``
    when chemical exchange is absent or suppressed by the spin-lock). See
    :func:`calculate_R2_and_error_from_R1_R1rho` when uncertainties are also needed.
    """
    R2, _ = calculate_R2_and_error_from_R1_R1rho(R1, R1rho, theta_deg)
    return R2


def calculate_T2_from_T1rho(
    r1_data: pd.DataFrame,
    r1rho_data: pd.DataFrame,
    theta_deg: float,
    omega1_hz: float,
    carrier_ppm: float,
    spec_freq_mhz: float,
    peak_list: pd.DataFrame,
    chemical_shift_column: str = 'N_ppm'
) -> pd.DataFrame:
    """
    Calculate T2 from T1 and T1rho measurements with per-residue theta correction.

    Args:
        r1_data: DataFrame with columns ['residue', 'R1', 'R1_err']
        r1rho_data: DataFrame with columns ['residue', 'R1rho', 'R1rho_err']
        theta_deg: Nominal tilt angle in degrees
        omega1_hz: Spin-lock field strength in Hz
        carrier_ppm: 15N carrier position in ppm
        spec_freq_mhz: 1H spectrometer frequency in MHz
        peak_list: DataFrame with residue chemical shifts
        chemical_shift_column: Column name for 15N chemical shift in peak_list

    Returns:
        DataFrame with columns ['residue', 'R1', 'R1rho', 'theta', 'R2', 'T2', 'T2_err']
    """
    common_residues = set(r1_data['residue']) & set(r1rho_data['residue'])

    if len(common_residues) == 0:
        raise ValueError("No common residues found between R1 and R1rho datasets")

    results = []
    unmatched = []

    for residue in sorted(common_residues, key=residue_sort_key):
        r1_row = r1_data[r1_data['residue'] == residue].iloc[0]
        r1rho_row = r1rho_data[r1rho_data['residue'] == residue].iloc[0]

        R1 = r1_row['R1']
        R1_err = r1_row.get('R1_err', 0.0)
        R1rho = r1rho_row['R1rho']
        R1rho_err = r1rho_row.get('R1rho_err', 0.0)

        peak_row = peak_list[peak_list['residue'] == residue]
        if len(peak_row) == 0:
            residue_num = residue.split('.')[0] if '.' in residue else residue
            peak_row = peak_list[peak_list['residue'].str.startswith(residue_num + '.')]

        is_unmatched = len(peak_row) == 0
        if is_unmatched:
            # No shift for this residue, so the offset from the carrier is unknown.
            # Falling back to the carrier makes the offset zero, which collapses theta
            # to the nominal angle and quietly turns the per-residue correction into no
            # correction at all. Still done -- dropping the residue loses more -- but
            # counted, so the caller can see how much of the table is uncorrected.
            residue_ppm = carrier_ppm
        else:
            residue_ppm = peak_row[chemical_shift_column].iloc[0]

        theta_effective = calculate_per_residue_theta(
            residue_ppm=residue_ppm,
            carrier_ppm=carrier_ppm,
            omega1_hz=omega1_hz,
            theta_nominal_deg=theta_deg,
            spec_freq_mhz=spec_freq_mhz
        )

        try:
            R2, R2_err = calculate_R2_and_error_from_R1_R1rho(
                R1, R1rho, theta_effective, R1_err=R1_err, R1rho_err=R1rho_err
            )
        except ValueError:
            # Skip this residue if calculation fails
            continue

        if R2 > 0:
            T2 = 1000.0 / R2  # Convert to ms
        else:
            # Negative R2 is unphysical, skip
            continue

        # T2 error: dT2/dR2 = -1000/R2^2
        T2_err = 1000.0 * R2_err / (R2 ** 2)

        if is_unmatched:
            unmatched.append(str(residue))
        results.append({
            'residue': residue,
            'R1': R1,
            'R1_err': R1_err,
            'R1rho': R1rho,
            'R1rho_err': R1rho_err,
            'theta': theta_effective,
            'R2': R2,
            'R2_err': R2_err,
            'T2': T2,
            'T2_err': T2_err
        })

    if unmatched and len(unmatched) == len(results):
        raise ValueError(
            f"No residue in the R1/R1rho data was found in the peak list, so every "
            f"tilt angle fell back to the nominal {theta_deg} deg. The result would be "
            f"the uncorrected R2 wearing a per-residue label. Check that the peak "
            f"list's assignments match the relaxation matrices'."
        )
    table = pd.DataFrame(results)
    # attrs, not columns: this is about the table, not about any one residue.
    table.attrs['n_shift_unmatched'] = len(unmatched)
    table.attrs['shift_unmatched'] = unmatched
    return table


def r2_table_from_fits(t1_fits, t1rho_fits, peak_list, *, omega1_hz, carrier_ppm,
                       theta_deg, spec_freq_mhz, time_units='ms'):
    """Build a per-residue R2 table from fitted T1 and T1rho decays.

    The fitters return {residue: {'value': T, 'error': T_err}}; the tilt-angle
    correction wants rates and a chemical shift per residue. This is the join between
    them, so callers do not re-derive the algebra.

    Returns a DataFrame with residue, R1, R1_err, R1rho, R1rho_err, theta, R2, R2_err,
    T2 and T2_err — the shape the spectral-density step consumes.
    """
    scale = {'ms': 1000.0, 's': 1.0, 'us': 1e6}[time_units]

    def _rates(fits, value_key, err_key):
        rows = []
        for residue, rec in fits.items():
            t = float(rec['value'])
            if not np.isfinite(t) or t <= 0:
                continue
            err = float(rec.get('error', 0.0) or 0.0)
            rows.append({'residue': str(residue), value_key: scale / t,
                         err_key: scale * err / (t ** 2)})
        return pd.DataFrame(rows)

    r1 = _rates(t1_fits, 'R1', 'R1_err')
    r1rho = _rates(t1rho_fits, 'R1rho', 'R1rho_err')
    if r1.empty or r1rho.empty:
        raise ValueError('T1 and T1rho fits must both contain usable residues')

    peaks = peak_list.copy()
    peaks['residue'] = peaks['residue'].astype(str)
    return calculate_T2_from_T1rho(
        r1_data=r1, r1rho_data=r1rho, theta_deg=theta_deg, omega1_hz=omega1_hz,
        carrier_ppm=carrier_ppm, spec_freq_mhz=spec_freq_mhz, peak_list=peaks,
        chemical_shift_column='N_ppm')


def write_t2_fit_results(table, path):
    """Write a T2-from-T1rho table as a fit-results file - the format the DynamiXs
    T1/T2 page's results viewer reads for any T2.

    T2-from-T1rho is a derived quantity, not a direct fit: no offset C is available, so
    C and C_err are written as NaN, the amplitude as 1.
    """
    with open(path, 'w') as f:
        f.write("Residue\tA\tT2\tC\tA_err\tT2_err\tC_err\tSuccess\n")
        for _, row in table.iterrows():
            f.write(f"{row['residue']}\t1.0\t{row['T2']:.3f}\tNaN\t"
                    f"0.0\t{row['T2_err']:.3f}\tNaN\tYes\n")
