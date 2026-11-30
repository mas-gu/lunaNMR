#!/usr/bin/env python3
# ABOUTME: Base class of the live integrator: loads a 2D spectrum (NMRPipe or Bruker pdata) and
# ABOUTME: its peak list, builds the ppm axes, detects the nucleus and estimates the noise level.
"""
Spectrum loading for the NMR integrators

The live integrator (core_integrator.EnhancedVoigtIntegrator) inherits its loading,
ppm axes, nucleus detection and noise estimate from this class, and its default
attributes.
"""

# DEFAULTS OF THE INTEGRATOR'S ATTRIBUTES

# Threshold control parameters
DEFAULT_THRESHOLD_MULTIPLIER = 3.0                # Default threshold multiplier

import numpy as np
import pandas as pd

import os

from lunaNMR.utils.output_manager import log_info, log_warning, log_error

import nmrglue as ng

BRUKER_PDATA_NAMES = (
    '2rr', '2ri', '2ir', '2ii', '1r', '1i',
    '3rrr', '3rri', '3rir', '3rii', '3irr', '3iri', '3iir', '3iii'
)


def detect_nmr_format(file_path):
    """Detect NMR file format from a path.

    Returns one of:
        'bruker_pdata': Bruker processed data (2rr, 2ri, 2ir, 2ii, 1r, 1i, ...)
        'sparky':       SPARKY processed spectrum (.ucsf)
        'varian':       Varian/Agilent data (fid + procpar inside *.fid/ or a directory)
        'pipe':         NMRPipe format (.ft, .ft2, .pipe, default)
    """
    path = str(file_path)
    basename = os.path.basename(path)

    if basename in BRUKER_PDATA_NAMES:
        return 'bruker_pdata'

    ext = os.path.splitext(basename)[1].lower()
    if ext == '.ucsf':
        return 'sparky'

    if os.path.isdir(path) and os.path.isfile(os.path.join(path, 'fid')) and os.path.isfile(os.path.join(path, 'procpar')):
        return 'varian'
    if basename == 'fid' and os.path.isfile(os.path.join(os.path.dirname(path), 'procpar')):
        return 'varian'

    return 'pipe'


def _build_ppm_unit_converters(nmr_dict, nmr_data, nmr_format):
    """Build (uc_f1, uc_f2) nmrglue unit converters for a loaded 2D spectrum."""
    if nmr_format == 'bruker':
        udic = ng.bruker.guess_udic(nmr_dict, nmr_data, strip_fake=True)
        uc_f1 = ng.fileiobase.uc_from_udic(udic, dim=0)
        uc_f2 = ng.fileiobase.uc_from_udic(udic, dim=1)
    elif nmr_format == 'sparky':
        uc_f1 = ng.sparky.make_uc(nmr_dict, nmr_data, dim=0)
        uc_f2 = ng.sparky.make_uc(nmr_dict, nmr_data, dim=1)
    elif nmr_format == 'varian':
        udic = ng.varian.guess_udic(nmr_dict, nmr_data)
        uc_f1 = ng.fileiobase.uc_from_udic(udic, dim=0)
        uc_f2 = ng.fileiobase.uc_from_udic(udic, dim=1)
    else:
        uc_f1 = ng.pipe.make_uc(nmr_dict, nmr_data, dim=0)
        uc_f2 = ng.pipe.make_uc(nmr_dict, nmr_data, dim=1)
    return uc_f1, uc_f2


def _parse_nucleus_label(label):
    """Map an NMR axis nucleus label to '15N', '13C', 'other', or None (generic/absent)."""
    if not label:
        return None
    s = str(label).strip().upper()
    if not s:
        return None
    if s in ('15N', 'N15', 'N') or s.startswith('15N'):
        return '15N'
    if s in ('13C', 'C13', 'C', 'CO', 'CA', 'CB', 'CG', 'CD', 'CE', 'CH', 'CH3') or s.startswith('13C'):
        return '13C'
    if s in ('1H', 'H1', 'H', 'HN', 'HA', 'HB', '2H', 'D', '19F', 'F19', '31P', 'P31'):
        return 'other'
    return None


def detect_nucleus_type(nmr_dict=None, nmr_data=None, nmr_format='pipe',
                        ux=None, uy=None, x_center=None, y_center=None):
    """Detect the indirect-dimension nucleus ('15N', '13C', or None) from a 2D spectrum.

    Resolution order:
    1. Explicit indirect-axis (F1) nucleus label from the file header (NMRPipe
       ``FDF1LABEL``, Bruker ``acqu2s['NUC1']``, SPARKY ``w1.nucleus``, Varian ``dn``).
    2. Larmor frequency ratio ``obs_f1 / obs_f2`` (``~0.1013`` for 15N/1H,
       ``~0.2514`` for 13C/1H), from the header or unit converters.
    3. Fallback to spectral-window ppm centers only when header metadata is absent
       or uninformative.
    """
    obs_f1 = None
    obs_f2 = None

    if nmr_dict is not None and nmr_data is not None:
        try:
            if nmr_format == 'bruker':
                udic = ng.bruker.guess_udic(nmr_dict, nmr_data, strip_fake=True)
            elif nmr_format == 'sparky':
                udic = ng.sparky.guess_udic(nmr_dict, nmr_data)
            elif nmr_format == 'varian':
                udic = ng.varian.guess_udic(nmr_dict, nmr_data)
            else:
                udic = ng.pipe.guess_udic(nmr_dict, nmr_data)

            dim0 = udic.get(0, {})
            dim1 = udic.get(1, {})
            parsed = _parse_nucleus_label(dim0.get('label'))
            if parsed in ('15N', '13C'):
                return parsed
            if parsed == 'other':
                return None

            obs_f1 = dim0.get('obs')
            obs_f2 = dim1.get('obs')
        except Exception:
            pass

    if obs_f1 is None and uy is not None:
        obs_f1 = getattr(uy, '_obs', None)
    if obs_f2 is None and ux is not None:
        obs_f2 = getattr(ux, '_obs', None)

    try:
        if obs_f1 is not None and obs_f2 is not None:
            f1_val = float(obs_f1)
            f2_val = float(obs_f2)
            if np.isfinite(f1_val) and np.isfinite(f2_val) and f1_val > 1.0 and f2_val > 1.0:
                ratio = f1_val / f2_val
                if 0.095 <= ratio <= 0.110:
                    return '15N'
                if 0.240 <= ratio <= 0.265:
                    return '13C'
                # Real spectrometer frequency (>200 MHz 1H) with non-15N/13C ratio
                # (e.g. 1H-1H NOESY ~1.0, 31P ~0.405, 19F ~0.941): do not mislabel
                if f2_val > 200.0:
                    return None
    except (TypeError, ValueError):
        pass

    if x_center is None and ux is not None:
        try:
            x_center = sum(ux.ppm_limits()) / 2.0
        except Exception:
            x_center = None
    if y_center is None and uy is not None:
        try:
            y_center = sum(uy.ppm_limits()) / 2.0
        except Exception:
            y_center = None

    if x_center is not None and y_center is not None:
        from lunaNMR.core.ps2d_config import nucleus_of_spectral_window
        return nucleus_of_spectral_window(x_center, y_center)

    return None


def read_nmr_2d(file_path):
    """Read a 2D NMR spectrum (NMRPipe, Bruker pdata, SPARKY .ucsf, or Varian .fid).

    Returns (dic, data, uc_f1, uc_f2, fmt) where `data` is a real numpy array and
    `fmt` is one of ('bruker', 'sparky', 'varian', 'pipe').
    """
    path = str(file_path)
    file_format = detect_nmr_format(path)

    if file_format == 'bruker_pdata':
        pdata_dir = os.path.dirname(path)
        dic, data = ng.bruker.read_pdata(dir=pdata_dir)
        fmt = 'bruker'
    elif file_format == 'sparky':
        dic, data = ng.sparky.read(path)
        fmt = 'sparky'
    elif file_format == 'varian':
        varian_dir = path if os.path.isdir(path) else os.path.dirname(path)
        dic, data = ng.varian.read(dir=varian_dir)
        fmt = 'varian'
    else:
        dic, data = ng.pipe.read(path)
        fmt = 'pipe'

    data = np.asarray(data)
    if np.iscomplexobj(data):
        data = np.real(data)

    uc_f1, uc_f2 = _build_ppm_unit_converters(dic, data, fmt)
    return dic, data, uc_f1, uc_f2, fmt

class InPlaceAdvancedNMRIntegrator:
    def __init__(self):
        """Initialize the Enhanced Advanced NMR Integrator"""
        self.peak_list = None
        self.nmr_data = None
        self.nmr_dict = None
        self.noise_level = None
        self.threshold = None

        # PPM axes
        self.ppm_x_axis = None
        self.ppm_y_axis = None

        # Results storage
        self.fitted_peaks = []

        # Enhanced parameters
        self.threshold_multiplier = DEFAULT_THRESHOLD_MULTIPLIER

        # Quality tracking
        self.detection_statistics = {
            'total_peaks': 0,
            'detected_peaks': 0,
            'reference_retained': 0,
            'detection_rate': 0.0
        }

    def _detect_nmr_format(self, file_path):
        """Detect NMR file format from file path."""
        return detect_nmr_format(file_path)

    def load_data(self, peak_list_file, nmr_file):
        """Load peak list and NMR data"""
        try:
            self.peak_list = pd.read_csv(peak_list_file, skipinitialspace=True)
            self.peak_list.columns = self.peak_list.columns.str.strip()
            log_info(f"Loaded peak list: {len(self.peak_list)} peaks from {peak_list_file}")
        except Exception as e:
            log_error(f"Error loading peak list: {e}")
            return False

        try:
            self.nmr_dict, self.nmr_data, uc_f1, uc_f2, self._nmr_format = read_nmr_2d(nmr_file)
            log_info(f"Loaded {self._nmr_format} NMR data: {self.nmr_data.shape} from {nmr_file}")

            self.ppm_y_axis = uc_f1.ppm_scale()
            self.ppm_x_axis = uc_f2.ppm_scale()
            self._using_fallback_ppm_axes = False

            self._estimate_noise_level()

            return True
        except Exception as e:
            log_error(f"Error loading NMR data: {e}")
            return False

    def _calculate_ppm_axes(self):
        """Calculate proper PPM axes using nmrglue's built-in conversion"""
        try:
            nmr_format = getattr(self, '_nmr_format', 'pipe')
            uc_f1, uc_f2 = _build_ppm_unit_converters(self.nmr_dict, self.nmr_data, nmr_format)

            f2_ppm_scale = uc_f2.ppm_scale()
            f1_ppm_scale = uc_f1.ppm_scale()

            # Create PPM axes (nmrglue handles all the complex parameter conversion)
            self.ppm_x_axis = f2_ppm_scale
            self.ppm_y_axis = f1_ppm_scale
            self._using_fallback_ppm_axes = False

            log_info(f"F2 (1H) range: {f2_ppm_scale[0]:.2f} to {f2_ppm_scale[-1]:.2f} ppm")
            log_info(f"F1 (15N/13C) range: {f1_ppm_scale[0]:.1f} to {f1_ppm_scale[-1]:.1f} ppm")

        except Exception as e:
            log_warning(f"Could not calculate PPM axes properly: {e}")
            # Fallback to simple linear axes
            self.ppm_x_axis = np.linspace(12, 0, self.nmr_data.shape[1])
            self.ppm_y_axis = np.linspace(140, 100, self.nmr_data.shape[0])
            self._using_fallback_ppm_axes = True

    def _detect_nucleus_type(self):
        """
        Automatically detect indirect-dimension nucleus type ('15N', '13C', or None).

        Prefers explicit file-header nucleus labels and Larmor frequency ratios
        (``obs_f1 / obs_f2``), falling back to spectral ppm window centers only
        when header metadata is absent or uninformative.
        """
        if self.ppm_x_axis is None or self.ppm_y_axis is None:
            return None

        # Skip auto-detection if using fallback axes (unreliable)
        if hasattr(self, '_using_fallback_ppm_axes') and self._using_fallback_ppm_axes:
            log_warning("Skipping nucleus auto-detection (using fallback PPM axes)")
            return None

        try:
            x_min, x_max = float(min(self.ppm_x_axis)), float(max(self.ppm_x_axis))
            y_min, y_max = float(min(self.ppm_y_axis)), float(max(self.ppm_y_axis))

            x_center = (x_min + x_max) / 2.0
            y_center = (y_min + y_max) / 2.0

            return detect_nucleus_type(
                nmr_dict=self.nmr_dict,
                nmr_data=self.nmr_data,
                nmr_format=getattr(self, '_nmr_format', 'pipe'),
                x_center=x_center,
                y_center=y_center,
            )

        except Exception as e:
            log_warning(f"Error during nucleus auto-detection: {e}")
            return None

    def _estimate_noise_level(self):
        """Set the spectrum's noise level and the threshold that follows from it"""
        self.noise_level = self._estimate_noise_level_advanced()

        self.threshold = self.noise_level * self.threshold_multiplier
        log_info(f"Estimated noise level: {self.noise_level:.2f}")
        log_info(f"Detection threshold: {self.threshold:.2f} (multiplier: {self.threshold_multiplier})")
