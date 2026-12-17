"""Copernicus IBI waves + ECMWF meteorology + surf + cached TPXO9 tides -> JSON.

Install: conda install -c conda-forge python-eccodes
         python -m pip install ecmwf-opendata copernicusmarine

Run from Command Prompt using the configured compatible environment:
         download_copernicus_forecast.cmd
Or, when using a compatible Python environment:
         python copernicus_surf_forecast_with_partitions.py
Reprocess an existing JSON WITHOUT downloading:
         python copernicus_surf_forecast_with_partitions.py --from-json ecmwf_surf_forecast.json
Refresh ONLY waves at saved forecast times, retaining cached meteorology:
         python copernicus_surf_forecast_with_partitions.py --from-json ecmwf_surf_forecast.json --refresh-waves
Extract and EMBED TPXO9 harmonic constituents ONCE (on atlas-access machine):
         python copernicus_surf_forecast_with_partitions.py --extract-tpxo "D:\\TPXO9"
This modifies this .py file once. Then routine forecasts need no TPXO9 atlas.
Requires pyTMD 2.x for tide prediction; adds optional weather and temperature fields.
The previous ECMWF routes retain six optional offshore period-band heights
(10-30 seconds); the integrated Copernicus route writes null for these bands.
--from-json without --refresh-waves preserves available wave and band values.
Downloads primary swell, secondary swell and wind-sea Hs,
mean period and native FROM direction; missing component values remain null.
Use --wave-component-source mars for an authenticated MARS archive retrieval
of these nine component fields (requires ecmwf-api-client and MARS permission).
The public Open Data feed is a subset of the full ECMWF parameter catalogue.
This new script defaults to Copernicus Marine IBI for ALL wave fields and
partitions, with ECMWF Open Data for wind/weather/temperature. Install the
Copernicus Marine Toolbox ('python -m pip install copernicusmarine') and save
your login using its supported credentials configuration. An optional
--copernicus-credentials-file path can select a credentials file; its contents
are never read or printed by this script. No period bands are inferred from
integrated Copernicus wave parameters. Use --wave-component-source open/mars
to retain the previous all-ECMWF wave routes instead.

Scientific note: the breaking estimate is a plane-beach linear-wave proxy
(shoaling, Snell refraction, H_break = gamma * depth), NOT a verified
implementation of Merrifield et al. (2004). It requires local validation.
"""

import argparse
import json
import math
import os
import pprint
import shutil
from datetime import datetime, timedelta, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

# -------------------- USER SETTINGS --------------------
LAT, LON = 43.4611, -3.9253
COAST_FACING_FROM_DEG = 340.0  # Seaward-facing normal: NW

#LAT, LON = 36.2383, -6.0627
#COAST_FACING_FROM_DEG = 256.0  # Seaward-facing normal: WSW

BREAKER_GAMMA = 0.78           # H_break / water depth (simplifying assumption)
END_HOUR = 180                 # 3-hourly to 144h, then 6-hourly
CYCLE = None                   # None = latest; or "2026111000" (UTC)
OUTPUT = Path("ecmwf_surf_forecast.json")

# PROVISIONAL surf-wind polar criterion (winds use FROM bearings).
# Bearing 315 degrees is straight ONSHORE; 135 degrees is straight OFFSHORE.
# Each tuple is (glassy ceiling, texture ceiling, choppy ceiling, blown-out onset)
# in knots, for angular separation from the seaward-facing beach normal.
# Limits interpolate continuously at 0, 90 and 135 degrees; full offshore
# tolerance is reached at 135 degrees and held through 180 degrees.
WIND_POLAR_ANCHORS_KT = {
    0:   (3.0, 5.0, 12.0, 25.0),  # straight onshore
    90:  (5.0, 7.0, 16.0, 28.0),  # sideshore
    135: (7.0, 20.0, 30.0, 40.0), # full offshore tolerance begins here
    180: (7.0, 20.0, 30.0, 40.0), # glassy < 7 kt, breeze 7..<20 kt
}
# Relative deviations >= 105 degrees may qualify as 'Offshore breeze'.
# For a north-facing beach this is FROM bearings 105..255 degrees.
OFFSHORE_BREEZE_ANGLE_DEG = 105.0

# Weather categories are display heuristics (not thunderstorm forecasts).
CLOUD_CLEAR_MAX_PCT = 25.0
CLOUD_PARTLY_MAX_PCT = 70.0
RAIN_LIGHT_MIN_MM_H = 0.1
RAIN_MODERATE_MIN_MM_H = 1.0
RAIN_HEAVY_MIN_MM_H = 6.0

# Breaking-height classes [m]. These upper thresholds are editable assumptions.
HEIGHT_BANDS = [(.25, "Flat"), (.50, "Knee height"),
                (1.00, "Waist height"), (1.50, "Shoulder height"),
                (2.50, "Overhead"), (float("inf"), "Double overhead")]
# Only needed for the ONE-TIME extraction. Filenames match the existing
# SoloWave TPXO9 OTIS atlas configuration. Change them if yours differ.
TPXO_GRID_FILENAME = "grid_tpxo9v2"
TPXO_HEIGHT_FILENAME = "h_tpxo9.v2"
TIDE_INTERVAL_MIN = 10  # Fine tide curve and high/low predictions

# BEGIN EMBEDDED_TPXO_HARMONICS
TPXO_HARMONICS = {'model': 'TPXO9 OTIS',
 'latitude': 43.4611,
 'longitude': -3.9253,
 'interpolation': 'spline (EPSG:4326, extrapolate=True, cutoff=50km)',
 'pyTMD_version_at_extraction': '2.0.8',
 'amplitude_units': 'm',
 'phase_units': 'degrees',
 'constituents': ['m2',
                  's2',
                  'n2',
                  'k2',
                  'k1',
                  'o1',
                  'p1',
                  'q1',
                  'mm',
                  'mf',
                  'm4',
                  'mn4',
                  'ms4',
                  '2n2',
                  's1',
                  '2q1',
                  'j1',
                  'l2',
                  'm3',
                  'mu2',
                  'nu2',
                  'oo1'],
 'amplitudes_m': [1.305793285369873,
                  0.4528854191303253,
                  0.2740458846092224,
                  0.12677998840808868,
                  0.06778145581483841,
                  0.06678853929042816,
                  0.02043554186820984,
                  0.021046273410320282,
                  0.003467818256467581,
                  0.005723934154957533,
                  0.02603006549179554,
                  0.007497567217797041,
                  0.0056457119062542915,
                  0.033716700971126556,
                  0.007661796174943447,
                  0.003887670114636421,
                  0.002651478163897991,
                  0.032182518392801285,
                  0.013193790800869465,
                  0.04382201284170151,
                  0.05307510495185852,
                  0.001012333552353084],
 'phases_deg': [92.17962515165596,
                124.42419007228828,
                72.52402777708426,
                122.45948615753412,
                71.99793928645319,
                322.6530822787876,
                62.94247448485029,
                271.79254649224583,
                194.58851407700385,
                177.6951440131572,
                320.5948457535393,
                268.1195986056931,
                21.503580186599525,
                37.43412899162968,
                359.3812470265905,
                217.46768070206562,
                87.41644246978582,
                104.07809472357414,
                327.19143220865385,
                54.1839931385487,
                75.26351420033882,
                186.7933147999167]}
# END EMBEDDED_TPXO_HARMONICS

G = 9.81
RHO = 1025.0
KNOTS_PER_MS = 1.94384449
# One indexed retrieval per parameter. 2t/skt are in Kelvin and are converted
# to degrees Celsius; skt is an ocean SKIN temperature (not a true SST forecast).
# lsm is downloaded at lead 0 only, to avoid identifying land skin as sea water.
SPECTRAL_BANDS = {
    "h1012": {"period_min_s": 10.0, "period_max_s": 12.0, "param_id": 140114},
    "h1214": {"period_min_s": 12.0, "period_max_s": 14.0, "param_id": 140115},
    "h1417": {"period_min_s": 14.0, "period_max_s": 17.0, "param_id": 140116},
    "h1721": {"period_min_s": 17.0, "period_max_s": 21.0, "param_id": 140117},
    "h2125": {"period_min_s": 21.0, "period_max_s": 25.0, "param_id": 140118},
    "h2530": {"period_min_s": 25.0, "period_max_s": 30.0, "param_id": 140119},
}
SPECTRAL_PARAMETERS = set(SPECTRAL_BANDS)
WAVE_COMPONENTS = {
    "primary_swell": {
        "hs_m": {"short_name": "swh1", "param_id": 140121},
        "mean_period_s": {"short_name": "mwp1", "param_id": 140123},
        "direction_from_deg": {"short_name": "mwd1", "param_id": 140122},
    },
    "secondary_swell": {
        "hs_m": {"short_name": "swh2", "param_id": 140124},
        "mean_period_s": {"short_name": "mwp2", "param_id": 140126},
        "direction_from_deg": {"short_name": "mwd2", "param_id": 140125},
    },
    "wind_sea": {
        "hs_m": {"short_name": "shww", "param_id": 140234},
        "mean_period_s": {"short_name": "mpww", "param_id": 140236},
        "direction_from_deg": {"short_name": "mdww", "param_id": 140235},
    },
}
WAVE_COMPONENT_PARAMETERS = {
    spec["short_name"]: {"component": component, "field": field, **spec}
    for component, fields in WAVE_COMPONENTS.items()
    for field, spec in fields.items()
}
COPERNICUS_PRODUCT_ID = "IBI_ANALYSISFORECAST_WAV_005_005"
COPERNICUS_DATASET_ID = "cmems_mod_ibi_wav_anfc_0.027deg_PT1H-i"
COPERNICUS_VARIABLES = {
    "swh": "VHM0", "pp1d": "VTPK", "mwd": "VMDR",
    "swh1": "VHM0_SW1", "mwp1": "VTM01_SW1", "mwd1": "VMDR_SW1",
    "swh2": "VHM0_SW2", "mwp2": "VTM01_SW2", "mwd2": "VMDR_SW2",
    "shww": "VHM0_WW", "mpww": "VTM01_WW", "mdww": "VMDR_WW",
}
PARAMETERS = [("wave", "swh"), ("wave", "pp1d"),
              ("wave", "mwd"), ("oper", "10u"), ("oper", "10v"),
              ("oper", "tcc"), ("oper", "tprate"),
              ("oper", "2t"), ("oper", "skt"), ("oper", "lsm")]
PARAMETERS += [("wave", param) for param in SPECTRAL_BANDS]
PARAMETERS += [("wave", param) for param in WAVE_COMPONENT_PARAMETERS]
WEATHER_PARAMETERS = {"tcc", "tprate"}
TEMPERATURE_PARAMETERS = {"2t", "skt", "lsm"}
OPTIONAL_PARAMETERS = (WEATHER_PARAMETERS | TEMPERATURE_PARAMETERS |
                       SPECTRAL_PARAMETERS | set(WAVE_COMPONENT_PARAMETERS))


def number(value):
    """Return a finite float, otherwise None (including missing GRIB values)."""
    try:
        x = float(value)
        return x if math.isfinite(x) and abs(x) < 1e19 else None
    except (ValueError, TypeError):
        return None


def wave_component_value(value, field):
    """Normalize one measured component value; never infer missing partitions."""
    value = number(value)
    if value is None:
        return None
    if field == "hs_m":
        return value if value >= 0 else None
    if field == "mean_period_s":
        return value if value > 0 else None
    return value % 360


def wave_component_metadata(grid_points=None, retrieval_source=None):
    grid_points = grid_points if isinstance(grid_points, dict) else {}
    return {
        "source": "ECMWF IFS wave, stream=wave, type=fc",
        "retrieval_source": retrieval_source,
        "field": "wave_components",
        "parameters": {component: {field: dict(spec) for field, spec in fields.items()}
                       for component, fields in WAVE_COMPONENTS.items()},
        "grid_points": {name: grid_points.get(name) for name in WAVE_COMPONENT_PARAMETERS},
        "height_units": "m",
        "period_units": "s",
        "period_definition": "ECMWF mean period for each component; not peak period",
        "direction_convention": "FROM, degrees clockwise from true north; native ECMWF (no rotation)",
        "scope": "Offshore primary swell, secondary swell and wind sea",
        "limitations": ("Model components, not tracked individual wave systems or a full directional spectrum. "
                        "Components are not inferred from total Hs or period bands."),
        "missing_values": "null means unavailable; zero Hs is valid; period must be positive",
    }


def add_wave_components(result):
    """Preserve available component values when reprocessing saved forecasts."""
    for row in result.get("forecast", []):
        existing = row.get("wave_components")
        existing = existing if isinstance(existing, dict) else {}
        components = {}
        for component, fields in WAVE_COMPONENTS.items():
            values = existing.get(component)
            values = values if isinstance(values, dict) else {}
            components[component] = {
                field: wave_component_value(values.get(field), field) for field in fields
            }
        row["wave_components"] = components
    previous = result.get("wave_component_metadata")
    previous = previous if isinstance(previous, dict) else {}
    if previous.get("retrieval_source") != "copernicus":
        result["wave_component_metadata"] = wave_component_metadata(
            previous.get("grid_points"), previous.get("retrieval_source"))
    return result


def spectral_metadata(grid_points=None):
    """Describe the six integrated offshore period bands (not a full spectrum)."""
    grid_points = grid_points if isinstance(grid_points, dict) else {}
    return {
        "source": "ECMWF IFS wave, stream=wave, type=fc",
        "representation": "Significant wave height integrated within each period band",
        "height_field": "spectral_band_hs_m", "height_units": "m",
        "energy_field": "spectral_band_energy_kj_m2", "energy_units": "kJ/m2",
        "energy_formula": f"rho*g*Hs_band^2/16/1000; rho={RHO:g} kg/m3, g={G:g} m/s2",
        "bands": {name: dict(bounds) for name, bounds in SPECTRAL_BANDS.items()},
        "grid_points": {name: grid_points.get(name) for name in SPECTRAL_BANDS},
        "scope": "Offshore; all directions combined; includes wind waves and swell",
        "limitations": ("Six integrated bands from 10 to 30 s, not a full directional spectrum. "
                        "No band-specific directions or bands below 10 s. Band widths differ; "
                        "energy values are per band, not spectral density per Hz. "
                        "These bands do not cover all of the total wave energy."),
        "missing_values": "null means unavailable; 0 is a valid zero-height/energy value",
        "reference": "https://www.ecmwf.int/en/forecasts/datasets/open-data",
    }


def add_spectral_components(result):
    """Preserve measured band heights and derive band energy without fabricating data."""
    for row in result.get("forecast", []):
        existing = row.get("spectral_band_hs_m")
        existing = existing if isinstance(existing, dict) else {}
        heights = {}
        for name in SPECTRAL_BANDS:
            height = number(existing.get(name))
            heights[name] = height if height is not None and height >= 0 else None
        row["spectral_band_hs_m"] = heights
        row["spectral_band_energy_kj_m2"] = {
            name: round(RHO * G * height * height / 16 / 1000, 8)
            if height is not None else None
            for name, height in heights.items()
        }
    previous = result.get("spectral_metadata")
    previous = previous if isinstance(previous, dict) else {}
    if previous.get("retrieval_source") != "copernicus":
        result["spectral_metadata"] = spectral_metadata(previous.get("grid_points"))
    return result


def angle_diff(a, b):
    """Signed angle in degrees, in [-180, 180)."""
    return ((a - b + 180.0) % 360.0) - 180.0


def dispersion(period, depth):
    """Linear dispersion: omega^2 = g k tanh(k h). Returns c and cg."""
    omega = 2 * math.pi / period
    k_low = omega * omega / G
    k_high = max(k_low * 2, omega / math.sqrt(G * depth) * 2)
    while G * k_high * math.tanh(k_high * depth) < omega * omega:
        k_high *= 2
    for _ in range(36):
        k = (k_low + k_high) / 2
        if G * k * math.tanh(k * depth) < omega * omega:
            k_low = k
        else:
            k_high = k
    k = (k_low + k_high) / 2
    c = omega / k
    two_kh = 2 * k * depth
    n = 0.5 * (1 + (two_kh / math.sinh(two_kh) if two_kh < 50 else 0))
    return c, n * c


def breaking_height(hs, tp, wave_from):
    """Simple plane-beach shoaling/refraction to H=gamma*depth, in metres.

    Uses the supplied representative period without a peak-period conversion.
    Assumes a single representative wave, parallel isobaths and no
    sheltering/diffraction/reef friction. Not a site-calibrated surf forecast.
    """
    hs, tp, wave_from = number(hs), number(tp), number(wave_from)
    if hs is None or tp is None or wave_from is None or hs < 0 or tp <= 0:
        return None
    if hs == 0:
        return 0.0

    incidence = abs(angle_diff(wave_from, COAST_FACING_FROM_DEG))
    if incidence >= 90:      # Incoming from outside the open seaward half-plane
        return 0.0         # Exposure-only assumption; headland diffraction ignored

    omega = 2 * math.pi / tp
    c0 = G / omega
    cg0 = c0 / 2
    s0 = math.sin(math.radians(incidence))
    cos0 = math.cos(math.radians(incidence))

    def wave_at_depth(depth):
        c, cg = dispersion(tp, depth)
        sin_angle = min(1.0, s0 * c / c0)   # Snell's law
        cos_angle = math.sqrt(max(1e-12, 1 - sin_angle * sin_angle))
        return hs * math.sqrt((cg0 * cos0) / (cg * cos_angle))

    low = 1e-4
    high = max(100.0, 50 * hs, 2 * G * tp * tp / (2 * math.pi))
    if wave_at_depth(high) >= BREAKER_GAMMA * high:
        return None
    for _ in range(48):
        mid = (low + high) / 2
        if wave_at_depth(mid) > BREAKER_GAMMA * mid:
            low = mid
        else:
            high = mid
    return BREAKER_GAMMA * (low + high) / 2


def height_class(hsb):
    if hsb is None:
        return "Unknown"
    return next(label for maximum, label in HEIGHT_BANDS if hsb < maximum)


def _polar_wind_limits(deviation_deg):
    """Interpolate glassy, texture, choppy and blown-out thresholds [knots].

    deviation=0: wind from the beach-facing normal -> directly ONSHORE.
    deviation=180: wind from landward normal -> directly OFFSHORE.
    Full offshore thresholds apply from deviation=135 through 180 degrees.
    """
    d = max(0.0, min(180.0, float(deviation_deg)))
    angles = sorted(WIND_POLAR_ANCHORS_KT)
    for lower, upper in zip(angles, angles[1:]):
        if d <= upper:
            a, b = WIND_POLAR_ANCHORS_KT[lower], WIND_POLAR_ANCHORS_KT[upper]
            weight = (d - lower) / (upper - lower)
            return tuple(x + (y-x)*weight for x,y in zip(a,b))
    return tuple(WIND_POLAR_ANCHORS_KT[angles[-1]])


def wind_conditions(speed_ms, wind_from):
    """Continuous beach-relative wind thresholds, with descriptive surf quality."""
    speed_ms, wind_from = number(speed_ms), number(wind_from)
    blank = {"wind_sector": None, "wind_deviation_deg": None,
             "wind_limit_kt": None, "wind_glassy_limit_kt": None,
             "wind_blown_limit_kt": None, "wind_speed_kt": None,
             "wind_quality": "Unknown", "wind_acceptable": None}
    if speed_ms is None or speed_ms < 0:
        return blank
    speed_kt = speed_ms*KNOTS_PER_MS
    blank["wind_speed_kt"] = round(speed_kt, 2)
    if wind_from is None:
        if speed_kt < WIND_POLAR_ANCHORS_KT[0][0]:
            return {**blank, "wind_sector": "Calm", "wind_quality": "Glassy",
                    "wind_acceptable": True}
        return blank

    deviation = abs(angle_diff(wind_from, COAST_FACING_FROM_DEG))
    glassy, texture, choppy, blown = _polar_wind_limits(deviation)
    if deviation < 45:
        sector = "Onshore"
    elif deviation < 90:
        sector = "Side-onshore"
    elif deviation == 90:
        sector = "Sideshore"
    elif deviation < 135:
        sector = "Side-offshore"
    else:
        sector = "Offshore"

    # Glassy takes priority over Offshore breeze wherever their ranges overlap.
    if speed_kt < glassy:
        quality = "Glassy"
    elif speed_kt < texture:
        quality = "Offshore breeze" if deviation >= OFFSHORE_BREEZE_ANGLE_DEG else "With texture"
    elif speed_kt < choppy:
        quality = "With texture" if deviation >= OFFSHORE_BREEZE_ANGLE_DEG else "Choppy"
    elif speed_kt < blown:
        quality = "Quite messy"
    else:
        quality = "Blown out"

    return {"wind_sector": sector,
            "wind_deviation_deg": round(deviation, 2),
            "wind_limit_kt": round(choppy, 2),
            "wind_glassy_limit_kt": round(glassy, 2),
            "wind_blown_limit_kt": round(blown, 2),
            "wind_speed_kt": round(speed_kt, 2),
            "wind_quality": quality,
            "wind_acceptable": speed_kt < choppy}


def weather_conditions(cloud_cover_pct, rain_rate_mm_h):
    """Simple icon categories; heavy-rain icon is NOT lightning prediction."""
    cloud = number(cloud_cover_pct)
    rain = number(rain_rate_mm_h)
    if rain is not None and rain >= RAIN_HEAVY_MIN_MM_H:
        return {"weather_icon": "⛈️", "weather_label": "Intense rain", "weather_code": "heavy_rain"}
    if rain is not None and rain >= RAIN_MODERATE_MIN_MM_H:
        return {"weather_icon": "🌧️", "weather_label": "Rain", "weather_code": "rain"}
    if rain is not None and rain >= RAIN_LIGHT_MIN_MM_H:
        return {"weather_icon": "🌦️", "weather_label": "Light rain", "weather_code": "light_rain"}
    if cloud is None:
        return {"weather_icon": None, "weather_label": "Weather unavailable", "weather_code": None}
    if cloud <= CLOUD_CLEAR_MAX_PCT:
        return {"weather_icon": "☀️", "weather_label": "Clear", "weather_code": "clear"}
    if cloud <= CLOUD_PARTLY_MAX_PCT:
        return {"weather_icon": "🌤️", "weather_label": "Partly cloudy", "weather_code": "partly_cloudy"}
    return {"weather_icon": "☁️", "weather_label": "Overcast", "weather_code": "overcast"}


def add_surf_metrics(row):
    """Calculate metrics from an existing row, preserving its forecast time."""
    row = dict(row)
    # Legacy files used a misleading "wave_direction_to_deg" key for GRIB mwd.
    # The ECMWF archived mean-wave field is already FROM, so simply rename it.
    # Old files whose values were actually rotated are corrected in main().
    if row.get("wave_direction_from_deg") is None and row.get("wave_direction_to_deg") is not None:
        row["wave_direction_from_deg"] = row["wave_direction_to_deg"]
    row.pop("wave_direction_to_deg", None)

    hs, tp, wave_dir = (number(row.get(k)) for k in
                        ("hs_m", "tp_s", "wave_direction_from_deg"))
    # Beach Hs represents the primary swell only. Total waves remain the
    # source for offshore Hs, total-wave period, energy and power.
    primary = (row.get("wave_components") or {}).get("primary_swell") or {}
    primary_hs = number(primary.get("hs_m"))
    primary_period = number(primary.get("mean_period_s"))
    primary_direction = number(primary.get("direction_from_deg"))
    # A calm partition can legitimately have no period or direction.
    hsb = (0.0 if primary_hs == 0 else
           breaking_height(primary_hs, primary_period, primary_direction))
    row["breaking_hs_m"] = round(hsb, 2) if hsb is not None else None
    row["surf_height_class"] = height_class(hsb)
    row["wave_exposed"] = (abs(angle_diff(primary_direction, COAST_FACING_FROM_DEG)) < 90
                           if primary_direction is not None else None)
    row["wave_energy_kj_m2"] = round(RHO * G * hs * hs / 16 / 1000, 2) if hs is not None and hs >= 0 else None
    # Te is not available: this deliberately uses an approximate Te = 0.9 Tp.
    row["wave_power_kw_m"] = (round(RHO * G**2 * hs**2 * (0.9 * tp) / (64 * math.pi) / 1000, 2)
                              if hs is not None and hs >= 0 and tp is not None and tp > 0 else None)

    wind = wind_conditions(row.get("wind_speed_ms"), row.get("wind_direction_from_deg"))
    row.update(wind)
    row.update(weather_conditions(row.get("cloud_cover_pct"), row.get("rain_rate_mm_h")))
    # Remove the retired period flag when reprocessing older forecast JSON.
    # Period remains an input to wave physics, with no minimum quality criterion.
    row.pop("period_consistent", None)
    row["surf_quality"] = wind["wind_quality"]
    if hsb is None or wind["wind_acceptable"] is None:
        row["surf_suitable"] = None
    else:
        row["surf_suitable"] = bool(hsb >= 0.25 and wind["wind_acceptable"])
    row["surf_label"] = f'{row["surf_height_class"]} · {row["surf_quality"]}'
    return row




def _utc_datetime(text):
    """Parse a forecast timestamp and interpret naive values as UTC."""
    d = datetime.fromisoformat(str(text).replace("Z", "+00:00"))
    return d.replace(tzinfo=timezone.utc) if d.tzinfo is None else d.astimezone(timezone.utc)


def _utc_string(d):
    return d.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def interpolate_three_hourly(result):
    """Fill native six-hour gaps; retain all supplied values at native times.

    Interpolate raw parameters, then let main recalculate surf/weather metrics
    and tides. Missing partitions stay missing; a partition growing from calm
    uses the available endpoint period/direction without a period conversion.
    """
    def scalar(a, b):
        a, b = number(a), number(b)
        return round((a + b) / 2, 4) if a is not None and b is not None else None

    def direction(a, b):
        a, b = number(a), number(b)
        if a is None or b is None:
            return None
        delta = (b - a + 180) % 360 - 180
        # Opposing directions have no unique shortest-path midpoint.
        return None if abs(delta) == 180 else round((a + delta / 2) % 360, 4) % 360

    def component(a, b):
        a, b = a or {}, b or {}
        ah, bh = number(a.get("hs_m")), number(b.get("hs_m"))
        if ah == 0 and bh == 0:
            return {"hs_m": 0.0, "mean_period_s": None, "direction_from_deg": None}
        period = scalar(a.get("mean_period_s"), b.get("mean_period_s"))
        bearing = direction(a.get("direction_from_deg"), b.get("direction_from_deg"))
        if ah == 0 and bh is not None and bh > 0:
            period, bearing = number(b.get("mean_period_s")), number(b.get("direction_from_deg"))
        elif bh == 0 and ah is not None and ah > 0:
            period, bearing = number(a.get("mean_period_s")), number(a.get("direction_from_deg"))
        return {"hs_m": scalar(ah, bh), "mean_period_s": period, "direction_from_deg": bearing}

    def wind_vector(row):
        speed, bearing = number(row.get("wind_speed_ms")), number(row.get("wind_direction_from_deg"))
        if speed is None:
            return None
        if speed < .05:
            return 0.0, 0.0
        if bearing is None:
            return None
        angle = math.radians(bearing)
        return -speed * math.sin(angle), -speed * math.cos(angle)

    rows = result["forecast"]
    times = [_utc_datetime(row["time_utc"]) for row in rows]
    expanded = []
    raw_scalars = ("hs_m", "tp_s", "cloud_cover_pct", "rain_rate_mm_h",
                   "air_temperature_c", "sea_surface_skin_temperature_c", "water_temperature_c")
    for index, row in enumerate(rows):
        expanded.append(row)
        if index + 1 == len(rows):
            break
        other = rows[index + 1]
        gap = (times[index + 1] - times[index]).total_seconds() / 3600
        if gap == 3:
            continue
        if gap != 6:
            raise ValueError(f"Expected a native 3h/6h forecast interval, got {gap:g}h")
        timestamp = times[index] + timedelta(hours=3)
        sample = {key: scalar(row.get(key), other.get(key)) for key in raw_scalars}
        sample.update({
            "time_utc": _utc_string(timestamp),
            "lead_hours": (timestamp - _utc_datetime(result["cycle_utc"])).total_seconds() / 3600,
            "wave_direction_from_deg": direction(row.get("wave_direction_from_deg"), other.get("wave_direction_from_deg")),
            "spectral_band_hs_m": {key: scalar((row.get("spectral_band_hs_m") or {}).get(key),
                                               (other.get("spectral_band_hs_m") or {}).get(key)) for key in SPECTRAL_BANDS},
            "wave_components": {key: component((row.get("wave_components") or {}).get(key),
                                                 (other.get("wave_components") or {}).get(key)) for key in WAVE_COMPONENTS},
            "interpolated": True,
            "interpolated_from_utc": [row["time_utc"], other["time_utc"]],
            # Avoid inventing an accumulation from a coarse instantaneous rate.
            "rain_mm_interval": None,
        })
        av, bv = wind_vector(row), wind_vector(other)
        if av is None or bv is None:
            sample["wind_speed_ms"] = sample["wind_direction_from_deg"] = None
        else:
            u, v = (av[0] + bv[0]) / 2, (av[1] + bv[1]) / 2
            speed = math.hypot(u, v)
            sample["wind_speed_ms"] = round(speed, 4)
            sample["wind_direction_from_deg"] = round((180 + math.degrees(math.atan2(u, v))) % 360, 4) % 360 if speed >= .05 else None
        expanded.append(sample)
    result["forecast"] = expanded
    result["temporal_metadata"] = {
        "output_interval_hours": 3,
        "native_records": sum(not row.get("interpolated", False) for row in expanded),
        "interpolated_records": sum(bool(row.get("interpolated", False)) for row in expanded),
        "method": "Six-hour intervals filled at their midpoint: linear scalars, shortest-arc wave directions, vector wind; no extrapolation",
        "derived_values": "Beach Hs and condition categories recalculated from interpolated inputs; tides predicted separately",
        "partition_caution": "Interpolation follows the named partitions; it does not track individual swell systems across partition changes",
    }
    return result


def _validate_harmonics(harmonics):
    if not isinstance(harmonics, dict):
        raise ValueError("TPXO_HARMONICS is not configured. Run --extract-tpxo first.")
    names = harmonics.get("constituents")
    amps = harmonics.get("amplitudes_m")
    phases = harmonics.get("phases_deg")
    if not all(isinstance(a, list) for a in (names, amps, phases)):
        raise ValueError("Embedded TPXO constants have an invalid structure")
    if not (len(names) >= 6 and len(names) == len(amps) == len(phases)):
        raise ValueError("Embedded TPXO constants are incomplete")
    if any(not isinstance(name, str) or not name.strip() for name in names):
        raise ValueError("Invalid TPXO constituent name")
    if any(number(x) is None for x in amps + phases):
        raise ValueError("TPXO amplitudes/phases must all be finite")
    if abs(float(harmonics["latitude"]) - LAT) > 1e-5 or abs(float(harmonics["longitude"]) - LON) > 1e-5:
        raise ValueError("Embedded TPXO constants belong to another location. Re-run --extract-tpxo.")


def preflight_tides():
    """Check cached location and binary dependencies before any downloads."""
    _validate_harmonics(TPXO_HARMONICS)
    try:
        import scipy.interpolate
        import scipy.special
        import pyTMD.predict
        if not (hasattr(pyTMD.predict, "time_series") and hasattr(pyTMD.predict, "infer_minor")):
            raise RuntimeError("The pyTMD 2.x prediction API is required.")
    except Exception as exc:
        from importlib.metadata import PackageNotFoundError, version
        def installed(name):
            try:
                return version(name)
            except PackageNotFoundError:
                return "not installed"
        launcher = Path(__file__).resolve().with_name("download_copernicus_forecast.cmd")
        raise RuntimeError(
            "Tide packages could not be loaded with this Python environment "
            f"(NumPy {installed('numpy')}, SciPy {installed('scipy')}, pyTMD {installed('pyTMD')}). "
            f"No forecast has been downloaded. Run the configured launcher instead:\n{launcher}\n"
            f"Original import error: {exc}"
        ) from exc


def extract_and_embed_tpxo(tpxo_dir):
    """One-time: use the real TPXO9 atlas and embed harmonics in THIS script.

    Calls the same pyTMD 2.x extraction routine and options as SoloWave Step 3.
    The resulting source is portable: future runs only need pyTMD and NumPy.
    """
    import numpy as np
    import pyTMD
    import pyTMD.io

    tpxo_dir = Path(tpxo_dir).expanduser()
    grid = tpxo_dir / TPXO_GRID_FILENAME
    height = tpxo_dir / TPXO_HEIGHT_FILENAME
    for file in (grid, height):
        if not file.is_file():
            raise FileNotFoundError(f"TPXO9 atlas file not found: {file}")
    if not hasattr(pyTMD.io, "extract_constants"):
        raise RuntimeError("This extractor requires the pyTMD 2.x API used by SoloWave (e.g. pyTMD==2.0.8).")

    print(f"Extracting TPXO9 harmonics for {LAT:.4f} N, {LON:.4f} E from {tpxo_dir}", flush=True)
    amplitude, phase, _, names = pyTMD.io.extract_constants(
        np.array([LON]), np.array([LAT]), str(grid), str(height),
        EPSG="4326", TYPE="z", METHOD="spline", GRID="OTIS",
        extrapolate=True, cutoff=50,
    )
    amp = np.ma.asarray(amplitude).reshape(-1)
    pha = np.ma.asarray(phase).reshape(-1)
    names = [n.decode("utf-8") if isinstance(n, bytes) else str(n) for n in names]
    if len(names) != amp.size or len(names) != pha.size:
        raise ValueError("TPXO9 returned inconsistent constituent dimensions")
    if np.any(np.ma.getmaskarray(amp)) or np.any(np.ma.getmaskarray(pha)):
        raise ValueError("TPXO9 extraction contains masked harmonics: check coastal/wet point")
    amp = np.asarray(amp, dtype=float)
    pha = np.asarray(pha, dtype=float)
    if np.any(~np.isfinite(amp)) or np.any(~np.isfinite(pha)):
        raise ValueError("TPXO9 extraction contains non-finite harmonics")

    harmonics = {
        "model": "TPXO9 OTIS",
        "latitude": float(LAT), "longitude": float(LON),
        "interpolation": "spline (EPSG:4326, extrapolate=True, cutoff=50km)",
        "pyTMD_version_at_extraction": str(getattr(pyTMD, "__version__", "unknown")),
        "amplitude_units": "m", "phase_units": "degrees",
        "constituents": names,
        "amplitudes_m": [float(x) for x in amp],
        "phases_deg": [float(x) for x in pha],
    }
    _validate_harmonics(harmonics)

    script_path = Path(__file__).resolve()
    start_marker = "# BEGIN EMBEDDED_TPXO_HARMONICS"
    end_marker = "# END EMBEDDED_TPXO_HARMONICS"
    source = script_path.read_text(encoding="utf-8")
    # Match only full marker LINES, not the marker strings used by this function.
    lines = source.splitlines(keepends=True)
    starts = [i for i, line in enumerate(lines) if line.strip() == start_marker]
    ends = [i for i, line in enumerate(lines) if line.strip() == end_marker]
    if len(starts) != 1 or len(ends) != 1 or starts[0] >= ends[0]:
        raise RuntimeError("Cannot embed TPXO9 data: source markers missing or repeated")
    a = sum(map(len, lines[:starts[0]]))
    b = sum(map(len, lines[:ends[0]+1]))
    replacement = (start_marker + "\nTPXO_HARMONICS = " +
                   pprint.pformat(harmonics, sort_dicts=False, width=96) +
                   "\n" + end_marker + "\n")
    new_source = source[:a] + replacement + source[b:]
    backup_path = script_path.with_suffix(".before_tpxo.py")
    shutil.copy2(script_path, backup_path)
    tmp_path = script_path.with_suffix(".tmp")
    try:
        tmp_path.write_text(new_source, encoding="utf-8")
        compile(new_source, str(script_path), "exec")
        os.replace(tmp_path, script_path)
    finally:
        tmp_path.unlink(missing_ok=True)
    print(f"Embedded {len(names)} constituents into {script_path}")
    print(f"Original script backed up at {backup_path}")
    print("Now run the script normally: the full TPXO9 atlas will NOT be opened again.")


def _tide_extrema(times, values):
    """High/low tide using three-point parabolic timing refinement."""
    import numpy as np
    events = []
    for i in range(1, len(values) - 1):
        a, b, c = float(values[i-1]), float(values[i]), float(values[i+1])
        if b > a and b >= c:
            kind = "high"
        elif b < a and b <= c:
            kind = "low"
        else:
            continue
        denominator = a - 2*b + c
        f = 0.5 * (a-c) / denominator if abs(denominator) > 1e-12 else 0.0
        f = min(1.0, max(-1.0, f))
        level = b - 0.25*(a-c)*f
        dt = times[i+1] - times[i]
        when = times[i] + f*dt
        events.append({"time_utc": _utc_string(when), "type": kind, "level_m": round(level, 3)})
    return events


def add_tpxo_tides(result):
    """Predict astronomical tides using embedded TPXO9 harmonic constants only."""
    import numpy as np
    import pyTMD.predict
    if not hasattr(pyTMD.predict, "time_series") or not hasattr(pyTMD.predict, "infer_minor"):
        raise RuntimeError("This script uses the pyTMD 2.x prediction API (e.g. pyTMD==2.0.8), matching SoloWave Step 3.")
    _validate_harmonics(TPXO_HARMONICS)
    rows = result.get("forecast", [])
    if not rows:
        raise ValueError("Expected a non-empty forecast list for tide prediction")
    point = result.get("requested_point", {})
    if "latitude" in point and "longitude" in point:
        if abs(float(point["latitude"]) - LAT) > 1e-5 or abs(float(point["longitude"]) - LON) > 1e-5:
            raise ValueError("Forecast point differs from the embedded TPXO tide location")
    target_times = [_utc_datetime(row["time_utc"]) for row in rows]
    start = min(target_times) - timedelta(hours=12)
    end = max(target_times) + timedelta(hours=12)
    dt = timedelta(minutes=TIDE_INTERVAL_MIN)
    count = int((end-start)/dt) + 1
    times = [start + i*dt for i in range(count)]
    epoch = datetime(1992, 1, 1, tzinfo=timezone.utc)
    tmd_days = np.array([(t-epoch).total_seconds()/86400.0 for t in times])
    h = TPXO_HARMONICS
    a = np.asarray(h["amplitudes_m"], dtype=float)
    phase = np.asarray(h["phases_deg"], dtype=float)
    hc = np.ma.array(
        (a * np.exp(-1j * np.deg2rad(phase))).reshape(1, -1),
        mask=False
    )
    constituents = h["constituents"]
    deltat = np.zeros_like(tmd_days)
    major = pyTMD.predict.time_series(tmd_days, hc, constituents, deltat=deltat)
    minor = pyTMD.predict.infer_minor(tmd_days, hc, constituents, deltat=deltat)
    levels = np.ma.asarray(major) + np.ma.asarray(minor)
    if np.ma.getmaskarray(levels).any():
        raise ValueError("pyTMD tide prediction has masked values")
    levels = np.asarray(levels, dtype=float).reshape(-1)
    if len(levels) != len(times) or not np.all(np.isfinite(levels)):
        raise ValueError("Unexpected/non-finite tidal reconstruction from pyTMD")
    # Linearly interpolate only for ECMWF forecast timestamps; widget uses the
    # separate 10-minute series for the full tidal curve and high/low markers.
    seconds = np.array([(t-start).total_seconds() for t in times])
    for row, timestamp in zip(rows, target_times):
        row["tide_m"] = round(float(np.interp((timestamp-start).total_seconds(), seconds, levels)), 3)
    result["tide"] = {
        "model": "TPXO9",
        "datum": "TPXO9 model-relative level (not nautical chart datum)",
        "location": {"latitude": LAT, "longitude": LON},
        "constituents": len(constituents),
        "sampling_minutes": TIDE_INTERVAL_MIN,
        "series": [{"time_utc": _utc_string(t), "level_m": round(float(z),3)}
                   for t,z in zip(times, levels)],
        "extrema": _tide_extrema(times, levels),
    }
    return result


def read_point(path, expected_name):
    """Read messages of one requested variable; don't load entire global arrays."""
    import eccodes as ec
    data, grid_point = {}, None
    ec.codes_grib_multi_support_on()
    with open(path, "rb") as stream:
        while True:
            gid = ec.codes_grib_new_from_file(stream)
            if gid is None:
                break
            try:
                if ec.codes_get(gid, "shortName") != expected_name:
                    # Match the published parameter ID if a decoder uses an alias.
                    spec = (SPECTRAL_BANDS.get(expected_name) or
                            WAVE_COMPONENT_PARAMETERS.get(expected_name))
                    if spec is None or int(ec.codes_get(gid, "paramId")) != spec["param_id"]:
                        continue
                hour = int(ec.codes_get(gid, "endStep"))
                nearest = ec.codes_grib_find_nearest(gid, LAT, LON)[0]
                if hour in data:
                    raise ValueError(f"Duplicate {expected_name} at +{hour}h")
                value = number(nearest.value)
                if expected_name in WAVE_COMPONENT_PARAMETERS and value is not None:
                    # A GRIB bitmap may use a finite declared missing marker.
                    try:
                        missing_value = number(ec.codes_get(gid, "missingValue"))
                    except Exception:
                        missing_value = None
                    if missing_value is not None and value == missing_value:
                        value = None
                if value is not None and expected_name in SPECTRAL_PARAMETERS:
                    # These are heights in metres, not log10-encoded 2D spectra.
                    units = str(ec.codes_get(gid, "units"))
                    if units not in {"m", "metre", "metres", "meter", "meters"}:
                        raise ValueError(f"Expected metres for {expected_name}, got {units!r}")
                    if value < 0:
                        raise ValueError(f"Negative period-band height for {expected_name}: {value} m")
                elif value is not None and expected_name in WAVE_COMPONENT_PARAMETERS:
                    field = WAVE_COMPONENT_PARAMETERS[expected_name]["field"]
                    units = str(ec.codes_get(gid, "units")).strip().lower()
                    expected_units = {
                        "hs_m": {"m", "metre", "metres", "meter", "meters"},
                        "mean_period_s": {"s", "second", "seconds"},
                        "direction_from_deg": {"degree true", "degrees true", "degree", "degrees", "deg"},
                    }
                    if units not in expected_units[field]:
                        raise ValueError(f"Unexpected units for {expected_name}: {units!r}")
                    value = wave_component_value(value, field)
                elif value is not None and expected_name == "tcc":
                    # ECMWF ecCodes normally decodes tcc as a 0..1 fraction.
                    units = str(ec.codes_get(gid, "units"))
                    if "%" in units:
                        value = value / 100.0
                    elif not (0.0 <= value <= 1.01):
                        raise ValueError(f"Unexpected tcc fraction {value} ({units})")
                    value = max(0.0, min(100.0, value * 100.0))
                elif value is not None and expected_name == "tprate":
                    # 1 kg m-2 s-1 of water is 3600 mm/h.
                    units = str(ec.codes_get(gid, "units"))
                    if not ("kg" in units and "s" in units):
                        raise ValueError(f"Unexpected tprate units: {units!r}")
                    value = max(0.0, value * 3600.0)
                elif value is not None and expected_name in {"2t", "skt"}:
                    units = str(ec.codes_get(gid, "units"))
                    if units not in {"K", "kelvin", "Kelvin"}:
                        raise ValueError(f"Expected Kelvin for {expected_name}, got {units!r}")
                    if not (180 <= value <= 340):
                        raise ValueError(f"Implausible temperature for {expected_name}: {value} K")
                    value -= 273.15
                elif value is not None and expected_name == "lsm":
                    if not (-0.01 <= value <= 1.01):
                        raise ValueError(f"Unexpected land-sea-mask value {value}")
                data[hour] = value
                grid_point = {"latitude": round(float(nearest.lat), 4),
                              "longitude": round(((float(nearest.lon) + 180) % 360) - 180, 4)}
            finally:
                ec.codes_release(gid)
    if not data:
        raise RuntimeError(f"No {expected_name} messages found in {path}")
    return data, grid_point


def _select_copernicus_wave_point(dataset, valid_times):
    """Select exact UTC samples and one nearest wet cell, without time interpolation."""
    import numpy as np
    import xarray as xr
    dataset = xr.decode_cf(dataset, mask_and_scale=True)
    for coordinate in ("time", "latitude", "longitude"):
        if coordinate not in dataset.coords or dataset[coordinate].ndim != 1:
            raise RuntimeError(f"Copernicus dataset requires a one-dimensional {coordinate} coordinate")
    if "VHM0" not in dataset:
        raise RuntimeError("Copernicus dataset has no VHM0 wet-cell reference")
    requested = np.asarray(valid_times, dtype="datetime64[ns]")
    available = np.asarray(dataset.time.values, dtype="datetime64[ns]")
    if len(np.unique(available)) != len(available):
        raise RuntimeError("Copernicus dataset contains duplicate valid times")
    indices, missing = [], []
    for instant in requested:
        matches = np.flatnonzero(available == instant)
        if not len(matches):
            missing.append(str(instant.astype("datetime64[s]")) + "Z")
        else:
            indices.append(int(matches[0]))
    if missing:
        bounds = (f"{available.min().astype('datetime64[s]')}Z to "
                  f"{available.max().astype('datetime64[s]')}Z") if len(available) else "empty"
        raise RuntimeError(
            f"Copernicus forecast is missing {len(missing)} exact requested UTC time(s), "
            f"including {', '.join(missing[:3])}. Available range: {bounds}. "
            "Choose a supported CYCLE/END_HOUR; no nearest-time matching or interpolation is used."
        )
    selected_times = dataset.isel(time=indices)
    if str(dataset["VHM0"].attrs.get("units", "")).strip().lower() not in {"m", "metre", "metres", "meter", "meters"}:
        raise RuntimeError("Copernicus VHM0 must use metres")
    # Only the small, time-selected VHM0 subset is read to identify the wet cell.
    # The other eleven fields remain lazy until one spatial point is selected.
    heights = np.asarray(selected_times["VHM0"].transpose("time", "latitude", "longitude").values)
    wet = np.all(np.isfinite(heights) & (heights >= 0) & (np.abs(heights) < 1e19), axis=0)
    if not np.any(wet):
        raise RuntimeError("No fixed wet Copernicus cell has valid VHM0 at every requested forecast time in the local subset")
    latitudes, longitudes = np.meshgrid(dataset.latitude.values, dataset.longitude.values, indexing="ij")
    latitude_radians = np.deg2rad(latitudes)
    delta_latitude = np.deg2rad(latitudes - LAT)
    delta_longitude = np.deg2rad(longitudes - LON)
    haversine = (np.sin(delta_latitude / 2) ** 2 + math.cos(math.radians(LAT)) *
                 np.cos(latitude_radians) * np.sin(delta_longitude / 2) ** 2)
    distance = 6371.0088 * 2 * np.arcsin(np.sqrt(np.clip(haversine, 0, 1)))
    latitude_index, longitude_index = np.unravel_index(np.argmin(np.where(wet, distance, np.inf)), wet.shape)
    point = {
        "latitude": float(latitudes[latitude_index, longitude_index]),
        "longitude": float(longitudes[latitude_index, longitude_index]),
        "distance_km": float(distance[latitude_index, longitude_index]),
        "selection": "Nearest fixed wet cell with valid VHM0 at all requested UTC times; shared by every wave variable",
    }
    return selected_times.isel(latitude=int(latitude_index), longitude=int(longitude_index)), point


def _copernicus_wave_fields(cycle, hours, credentials_file=None):
    """Read integrated IBI waves at exact ECMWF valid times and one wet grid cell."""
    if not (26 <= LAT <= 56 and -19 <= LON <= 5):
        raise ValueError("Requested location is outside the IBI coverage (26..56 N, -19..5 E)")
    try:
        import copernicusmarine
        import numpy as np
    except ImportError as exc:
        raise RuntimeError(
            "Copernicus waves require the Copernicus Marine Toolbox. Install it with "
            "'python -m pip install copernicusmarine' and configure your Copernicus Marine login."
        ) from exc
    cycle_utc = cycle.astimezone(timezone.utc).replace(tzinfo=None) if cycle.tzinfo is not None else cycle
    valid_times = [np.datetime64((cycle_utc + timedelta(hours=hour)).isoformat(), "ns")
                   for hour in hours]
    bounds = {
        "minimum_latitude": max(26.0, LAT - .3), "maximum_latitude": min(56.0, LAT + .3),
        "minimum_longitude": max(-19.0, LON - .3), "maximum_longitude": min(5.0, LON + .3),
    }
    request = {
        "dataset_id": COPERNICUS_DATASET_ID, "variables": list(COPERNICUS_VARIABLES.values()),
        **bounds, "start_datetime": str(valid_times[0].astype("datetime64[s]")) + "Z",
        "end_datetime": str(valid_times[-1].astype("datetime64[s]")) + "Z",
        "coordinates_selection_method": "outside",
    }
    if credentials_file is not None:
        request["credentials_file"] = str(credentials_file)
    print(f"Opening Copernicus IBI waves ({COPERNICUS_DATASET_ID}) for {len(hours)} exact UTC samples ...", flush=True)
    dataset = None
    try:
        dataset = copernicusmarine.open_dataset(**request)
        missing_variables = [name for name in COPERNICUS_VARIABLES.values() if name not in dataset]
        if missing_variables:
            raise RuntimeError(f"Copernicus dataset is missing required wave variables: {', '.join(missing_variables)}")
        point_data, point = _select_copernicus_wave_point(dataset, valid_times)
        # Decode packing/masks through xarray; validate physical units before reading values.
        for old_name, variable in COPERNICUS_VARIABLES.items():
            units = str(point_data[variable].attrs.get("units", "")).strip().lower()
            field = (WAVE_COMPONENT_PARAMETERS[old_name]["field"] if old_name in WAVE_COMPONENT_PARAMETERS
                     else {"swh": "hs_m", "pp1d": "mean_period_s", "mwd": "direction_from_deg"}[old_name])
            allowed_units = {
                "hs_m": {"m", "metre", "metres", "meter", "meters"},
                "mean_period_s": {"s", "second", "seconds"},
                "direction_from_deg": {"degree", "degrees", "degree true", "degrees true", "degree_from_north", "degrees_from_north"},
            }
            if units not in allowed_units[field]:
                raise RuntimeError(f"Unexpected Copernicus units for {variable}: {units!r}")
        point_data.load()
        fields, points = {}, {}
        for old_name, variable in COPERNICUS_VARIABLES.items():
            field = (WAVE_COMPONENT_PARAMETERS[old_name]["field"] if old_name in WAVE_COMPONENT_PARAMETERS
                     else {"swh": "hs_m", "pp1d": "mean_period_s", "mwd": "direction_from_deg"}[old_name])
            values = np.asarray(point_data[variable].values).reshape(-1)
            if len(values) != len(hours):
                raise RuntimeError(f"Unexpected Copernicus dimensions for {variable}; expected one value per requested time")
            fields[old_name] = {hour: wave_component_value(value, field) for hour, value in zip(hours, values)}
            points[old_name] = dict(point)
        for param in ("swh", "pp1d", "mwd"):
            missing = [hour for hour in hours if fields[param].get(hour) is None]
            if missing:
                raise RuntimeError(f"Missing Copernicus total wave field {COPERNICUS_VARIABLES[param]} at requested leads {missing[:5]}")
        reference_by_time = {}
        if "forecast_reference_time" in point_data:
            references = np.asarray(point_data["forecast_reference_time"].values, dtype="datetime64[ns]").reshape(-1)
            if len(references) == 1:
                references = np.repeat(references, len(hours))
            if len(references) != len(hours):
                raise RuntimeError("Copernicus forecast_reference_time has unexpected dimensions")
            reference_by_time = {
                str(valid.astype("datetime64[s]")) + "Z": (None if np.isnat(reference) else str(reference.astype("datetime64[s]")) + "Z")
                for valid, reference in zip(valid_times, references)
            }
        metadata = {
            "source": "Copernicus Marine IBI wave analysis and forecast", "retrieval_source": "copernicus",
            "product_id": COPERNICUS_PRODUCT_ID, "dataset_id": COPERNICUS_DATASET_ID,
            "variables": dict(COPERNICUS_VARIABLES), "grid_point": point, "spatial_subset": bounds,
            "time_alignment": "Exact UTC valid-time selection; no nearest-time matching or temporal interpolation",
            "forecast_reference_time_available": bool(reference_by_time),
            "forecast_reference_time_by_valid_time": reference_by_time or None,
            "forecast_reference_times_utc": sorted({value for value in reference_by_time.values() if value is not None}),
            "forecast_reference_time_note": "IBI model reference time is separate from ECMWF meteorology cycle_utc",
            "direction_convention": "FROM, degrees clockwise from true north; native CF-decoded values (no rotation)",
            "reference": "https://data.marine.copernicus.eu/product/IBI_ANALYSISFORECAST_WAV_005_005/description",
        }
        print(f"  IBI wet grid point: {point['latitude']:.6f}, {point['longitude']:.6f}; "
              f"{point['distance_km']:.2f} km from requested location", flush=True)
        print("  WARNING: Integrated IBI wave data has no 10–30 s period bands; all six band heights are null.", flush=True)
        return fields, points, metadata
    except Exception as exc:
        if isinstance(exc, (RuntimeError, ValueError)) and str(exc).startswith(("Copernicus", "Missing Copernicus", "No fixed wet", "Unexpected Copernicus")):
            raise
        raise RuntimeError(
            "Copernicus IBI retrieval failed. Check the Copernicus Marine Toolbox installation, "
            "your saved login/credentials configuration and requested dataset/time coverage. "
            "No alternative source or invented wave values were substituted."
        ) from exc
    finally:
        if dataset is not None:
            dataset.close()


def _copernicus_component_metadata(metadata, points):
    return {
        **metadata,
        "field": "wave_components", "height_units": "m", "period_units": "s",
        "period_definition": "Component VTM01 mean periods, not peak periods; total tp_s uses VTPK peak period",
        "parameters": {
            component: {field: {"variable_name": COPERNICUS_VARIABLES[spec["short_name"]]} for field, spec in fields.items()}
            for component, fields in WAVE_COMPONENTS.items()
        },
        "grid_points": {variable: points[old_name] for old_name, variable in COPERNICUS_VARIABLES.items()},
        "missing_values": "null means unavailable; zero Hs is valid; mean periods must be positive",
    }


def _copernicus_spectral_metadata():
    return {
        "source": "Copernicus Marine IBI integrated wave dataset", "retrieval_source": "copernicus",
        "dataset_id": COPERNICUS_DATASET_ID, "available": False,
        "height_field": "spectral_band_hs_m", "height_units": "m",
        "energy_field": "spectral_band_energy_kj_m2", "energy_units": "kJ/m2",
        "bands": {name: {key: value for key, value in bounds.items() if key != "param_id"}
                  for name, bounds in SPECTRAL_BANDS.items()},
        "grid_points": {name: None for name in SPECTRAL_BANDS},
        "limitations": "This integrated wave dataset does not provide the six period-band heights. Values remain null; no bands are inferred from total waves or partitions.",
    }


def _refresh_copernicus_waves(result, credentials_file=None):
    """Replace saved wave data at its existing UTC times; retain meteorology/tides."""
    rows = result.get("forecast", [])
    if not rows:
        raise ValueError("Refreshing Copernicus waves requires a nonempty saved forecast")
    times = [_utc_datetime(row["time_utc"]) for row in rows]
    if len(set(times)) != len(times):
        raise ValueError("Refreshing Copernicus waves requires unique forecast valid times")
    anchor = min(times)
    offsets = [(instant - anchor).total_seconds() / 3600 for instant in times]
    hours = sorted(offsets)
    fields, points, metadata = _copernicus_wave_fields(anchor.replace(tzinfo=None), hours, credentials_file)
    for row, hour in zip(rows, offsets):
        row["hs_m"] = round(fields["swh"][hour], 3)
        row["tp_s"] = round(fields["pp1d"][hour], 3)
        row["wave_direction_from_deg"] = round(fields["mwd"][hour], 2)
        row["wave_components"] = {
            component: {
                field: (round(value, 4) if (value := fields[spec["short_name"]].get(hour)) is not None else None)
                for field, spec in component_fields.items()
            }
            for component, component_fields in WAVE_COMPONENTS.items()
        }
        row["spectral_band_hs_m"] = {name: None for name in SPECTRAL_BANDS}
        row["spectral_band_energy_kj_m2"] = {name: None for name in SPECTRAL_BANDS}
    result.setdefault("meteorology_metadata", {"source": result.get("source", "ECMWF IFS"),
                                               "cycle_utc": result.get("cycle_utc")})
    result["source"] = "Copernicus Marine IBI waves + ECMWF IFS meteorology (saved valid times)"
    result["wave_grid_point"] = points["swh"]
    result["wave_source_metadata"] = metadata
    result["wave_component_metadata"] = _copernicus_component_metadata(metadata, points)
    result["spectral_metadata"] = _copernicus_spectral_metadata()
    result["wave_direction_conversion"] = "Copernicus Marine IBI native FROM (no rotation)"
    return result


def _mars_service():
    """Import/authenticate only for the explicitly selected archive route."""
    try:
        from ecmwfapi import ECMWFService
    except ImportError as exc:
        raise RuntimeError(
            "MARS component retrieval requires ecmwf-api-client. Install it with "
            "'python -m pip install ecmwf-api-client', then configure your ECMWF "
            "API credentials and confirm that your account has MARS archive access."
        ) from exc
    try:
        return ECMWFService("mars")
    except Exception as exc:
        raise RuntimeError(
            "Could not initialize authenticated MARS access. Configure your ECMWF "
            "API credentials and confirm MARS archive permission; an ECMWF account "
            "alone does not guarantee access. See https://www.ecmwf.int/en/computing/software/ecmwf-web-api"
        ) from exc


def _mars_wave_components(service, cycle, hours, folder):
    """Retrieve the nine real components together at the public forecast cycle."""
    north = min(90.0, math.ceil((LAT + .3) * 10) / 10)
    west = math.floor((LON - .3) * 10) / 10
    south = max(-90.0, math.floor((LAT - .3) * 10) / 10)
    east = math.ceil((LON + .3) * 10) / 10
    request = {
        "class": "od", "stream": "wave", "type": "fc", "levtype": "sfc", "expver": "1",
        "date": cycle.strftime("%Y%m%d"), "time": cycle.strftime("%H"),
        "step": "/".join(str(hour) for hour in hours),
        "param": "/".join(str(spec["param_id"]) for spec in WAVE_COMPONENT_PARAMETERS.values()),
        "grid": "0.1/0.1",
        "area": f"{north:.1f}/{west:.1f}/{south:.1f}/{east:.1f}",
    }
    target = Path(folder) / "wave_components_mars.grib"
    print(f"Downloading 9 wave-component fields from authenticated MARS "
          f"({cycle:%Y-%m-%d %HZ}, area {request['area']}) ...", flush=True)
    try:
        service.execute(request, str(target))
        fields, points = {}, {}
        for param in WAVE_COMPONENT_PARAMETERS:
            fields[param], points[param] = read_point(target, param)
            missing = [hour for hour in hours if fields[param].get(hour) is None]
            if missing:
                print(f"  WARNING: MARS {param}: {len(missing)} missing time step(s); will write null", flush=True)
        if not any(value is not None for values in fields.values() for value in values.values()):
            raise RuntimeError("The archive returned no valid component values at this point and cycle")
        return fields, points
    except Exception as exc:
        raise RuntimeError(
            f"MARS wave-component retrieval failed for {cycle:%Y-%m-%d %HZ}. "
            "Check your ECMWF API credentials, MARS archive permission and availability "
            "of the requested wave parameters/forecast steps at this cycle. "
            "No component values were fabricated or substituted. "
            "See https://confluence.ecmwf.int/spaces/WEBAPI/pages/47293600/Access+MARS"
        ) from exc


def get_forecast(component_source="copernicus", credentials_file=None):
    if component_source not in {"copernicus", "open", "mars"}:
        raise ValueError("component_source must be 'copernicus', 'open' or 'mars'")
    mars_service = _mars_service() if component_source == "mars" else None
    from ecmwf.opendata import Client
    client = Client(source="ecmwf", model="ifs", resol="0p1")
    hours = list(range(0, min(END_HOUR, 144) + 1, 3))
    if END_HOUR > 144:
        hours += list(range(150, END_HOUR + 1, 6))
    if END_HOUR not in hours or END_HOUR < 0 or END_HOUR > 240:
        raise ValueError("END_HOUR must be 0..144 in steps of 3 or 150..240 in steps of 6")
    cycle = (datetime.strptime(CYCLE, "%Y%m%d%H") if CYCLE else
             client.latest(stream="oper" if component_source == "copernicus" else "wave", type="fc", step=END_HOUR))
    print(f"ECMWF IFS 0.1 deg meteorology | cycle {cycle:%Y-%m-%d %HZ} | {len(hours)} forecast steps")

    fields, points = {}, {}
    with TemporaryDirectory() as folder:
        for stream, param in PARAMETERS:
            if component_source == "copernicus" and stream == "wave":
                continue
            if component_source == "mars" and param in WAVE_COMPONENT_PARAMETERS:
                continue
            print(f"Downloading {param:5s} ({stream}) ...", flush=True)
            target = Path(folder) / (param + ".grib2")
            try:
                client.retrieve(date=cycle.strftime("%Y%m%d"), time=cycle.hour,
                                stream=stream, type="fc", levtype="sfc",
                                step=[0] if param == "lsm" else hours,
                                param=param, target=str(target))
                values, point = read_point(target, param)
            except Exception as exc:
                if param not in OPTIONAL_PARAMETERS:
                    raise
                print(f"  WARNING: optional {param} unavailable: {exc}", flush=True)
                values, point = {}, None
            expected = [0] if param == "lsm" else hours
            missing = [h for h in expected if h not in values or values[h] is None]
            if missing and param not in OPTIONAL_PARAMETERS:
                raise RuntimeError(f"Missing/land-masked {param} at leads {missing}. "
                                   "Try a nearby offshore point or inspect the GRIB file.")
            if missing and param in OPTIONAL_PARAMETERS:
                print(f"  Optional {param}: {len(missing)} missing time step(s); will write null", flush=True)
            fields[param], points[param] = values, point
            print(f"  OK: {len(values)} decoded fields, nearest grid point {point}")
        if component_source == "mars":
            component_fields, component_points = _mars_wave_components(mars_service, cycle, hours, folder)
            fields.update(component_fields)
            points.update(component_points)
        wave_metadata = None
        if component_source == "copernicus":
            wave_fields, wave_points, wave_metadata = _copernicus_wave_fields(cycle, hours, credentials_file)
            fields.update(wave_fields)
            points.update(wave_points)
            fields.update({param: {hour: None for hour in hours} for param in SPECTRAL_BANDS})
            points.update({param: None for param in SPECTRAL_BANDS})

    # Wave fields are ocean-only; lsm is the explicit surface-grid sea check.
    # Fallback to the ocean-wave point only if coordinates match exactly.
    def same_grid_point(a, b):
        return bool(a and b and
                    abs(a["latitude"] - b["latitude"]) < 0.001 and
                    abs(a["longitude"] - b["longitude"]) < 0.001)

    skin_point = points.get("skt")
    sea_mask = fields.get("lsm", {}).get(0)
    if sea_mask is not None and same_grid_point(skin_point, points.get("lsm")):
        skin_is_sea = sea_mask < 0.5
        sea_verification = "lsm < 0.5" if skin_is_sea else "lsm >= 0.5 (land)"
    elif same_grid_point(skin_point, points.get("swh")):
        skin_is_sea = True
        sea_verification = "same valid ocean-wave grid point (lsm unavailable/misaligned)"
    else:
        skin_is_sea = False
        sea_verification = "unverified coastal grid point: no water temperature reported"
    if not skin_is_sea:
        print(f"  NOTE: skt cannot be used as ocean temperature: {sea_verification}", flush=True)

    rows = []
    for hour in hours:
        u, v = fields["10u"][hour], fields["10v"][hour]
        speed = math.hypot(u, v)
        wind_from = ((180 + math.degrees(math.atan2(u, v))) % 360) if speed >= 0.05 else None
        rows.append({
            "time_utc": (cycle + timedelta(hours=hour)).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "lead_hours": hour, "hs_m": round(fields["swh"][hour], 3),
            "tp_s": round(fields["pp1d"][hour], 3),
            "wave_direction_from_deg": round(fields["mwd"][hour] % 360, 2),
            # Raw direction-integrated offshore heights; missing is not zero.
            "spectral_band_hs_m": {
                param: (round(fields[param][hour], 4)
                        if fields[param].get(hour) is not None else None)
                for param in SPECTRAL_BANDS
            },
            "wave_components": {
                component: {
                    field: (round(wave_component_value(fields[spec["short_name"]].get(hour), field), 4)
                            if wave_component_value(fields[spec["short_name"]].get(hour), field) is not None
                            else None)
                    for field, spec in component_fields.items()
                }
                for component, component_fields in WAVE_COMPONENTS.items()
            },
            "wind_speed_ms": round(speed, 3),
            "wind_direction_from_deg": round(wind_from, 2) if wind_from is not None else None,
            # tcc is a fraction -> percent; tprate kg m-2 s-1 -> mm/h.
            "cloud_cover_pct": (round(fields["tcc"][hour], 1)
                                if fields["tcc"].get(hour) is not None else None),
            "rain_rate_mm_h": (round(fields["tprate"][hour], 3)
                               if fields["tprate"].get(hour) is not None else None),
            "rain_mm_interval": (round(fields["tprate"][hour] * (hour - (rows[-1]["lead_hours"] if rows else 0)), 2)
                                 if hour > 0 and fields["tprate"].get(hour) is not None else None),
            # These optional temperature fields are derived from GRIB Kelvin.
            "air_temperature_c": (round(fields["2t"][hour], 1)
                                  if fields["2t"].get(hour) is not None else None),
            "sea_surface_skin_temperature_c": (round(fields["skt"][hour], 1)
                                               if skin_is_sea and fields["skt"].get(hour) is not None else None),
            # Alias named for the display; ALWAYS a skin-temperature proxy.
            "water_temperature_c": (round(fields["skt"][hour], 1)
                                    if skin_is_sea and fields["skt"].get(hour) is not None else None),
        })
    result = {
        "source": ("Copernicus Marine IBI waves + ECMWF IFS 0.1 degree meteorology"
                   if component_source == "copernicus" else "ECMWF IFS 0.1 degree"),
        "cycle_utc": cycle.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "requested_point": {"latitude": LAT, "longitude": LON},
        "wave_grid_point": points["swh"], "wind_grid_point": points["10u"],
        "air_grid_point": points.get("2t"), "sea_skin_grid_point": skin_point,
        "spectral_metadata": spectral_metadata({param: points.get(param) for param in SPECTRAL_BANDS}),
        "wave_component_metadata": wave_component_metadata(
            {param: points.get(param) for param in WAVE_COMPONENT_PARAMETERS}, component_source),
        "temperature_metadata": {
            "air": "IFS 2t (2 m air temperature), K converted to degrees Celsius",
            "water": "IFS skt over sea (surface SKIN temperature, SST proxy not independent ocean SST)",
            "sea_point_verification": sea_verification,
        },
        "wave_direction_conversion": "ECMWF GRIB2 mwd native FROM (no rotation)",
        "forecast": rows,
    }
    if component_source == "copernicus":
        result["wave_source_metadata"] = wave_metadata
        result["wave_component_metadata"] = _copernicus_component_metadata(wave_metadata, points)
        result["spectral_metadata"] = _copernicus_spectral_metadata()
        result["wave_direction_conversion"] = "Copernicus Marine IBI native FROM (no rotation)"
        result["meteorology_metadata"] = {"source": "ECMWF IFS Open Data 0.1 degree", "cycle_utc": result["cycle_utc"]}
    return result


def fix_legacy_wave_directions(result, force_to=False):
    """Undo the +180 degree bug in JSON written by the earlier tide downloader.

    Only automatically correct our exact old provenance marker, never arbitrary
    third-party JSON. A user may explicitly request a TO->FROM conversion.
    """
    marker = str(result.get("wave_direction_conversion", ""))
    known_bug = marker == "ECMWF GRIB2 mwd TO -> nautical FROM (+180 degrees)"
    if force_to and known_bug:
        raise ValueError("Do not use --legacy-mwd-is-to: the old ECMWF rotation is automatically reversed")
    if known_bug or force_to:
        count = 0
        for row in result.get("forecast", []):
            old = number(row.get("wave_direction_from_deg"))
            if old is not None:
                row["wave_direction_from_deg"] = round((old + 180) % 360, 2)
                count += 1
        result["wave_direction_conversion"] = (
            "Corrected legacy +180 rotation; ECMWF mwd native FROM" if known_bug
            else "Manually converted TO bearings to FROM (+180 degrees)"
        )
        print(f"Normalized {count} previously rotated wave directions", flush=True)
    elif not marker:
        result["wave_direction_conversion"] = "Unverified input wave direction convention (not rotated)"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-json", type=Path, help="Recalculate surf metrics on saved JSON (no ECMWF download)")
    parser.add_argument("--wave-component-source", choices=("copernicus", "open", "mars"), default="copernicus",
                        help="ALL wave fields: Copernicus IBI (default); open/mars retain ECMWF waves and select component access")
    parser.add_argument("--copernicus-credentials-file", type=Path,
                        help="Optional Copernicus Toolbox credentials file path; otherwise use its normal saved/environment login")
    parser.add_argument("--refresh-waves", action="store_true",
                        help="With --from-json only: replace waves from Copernicus at existing UTC times, reusing saved meteorology")
    parser.add_argument("--extract-tpxo", type=Path, metavar="ATLAS_FOLDER",
                        help="ONE-TIME: embed TPXO9 constituents from local atlas into this .py file")
    parser.add_argument("--no-tide", action="store_true", help="Skip tide calculation")
    parser.add_argument("--legacy-mwd-is-to", action="store_true",
                        help="Force a +180 degree rotation ONLY when an input JSON really stores TO bearings")
    args = parser.parse_args()
    if args.refresh_waves and (not args.from_json or args.wave_component_source != "copernicus"):
        parser.error("--refresh-waves requires --from-json and --wave-component-source copernicus")
    if args.extract_tpxo:
        extract_and_embed_tpxo(args.extract_tpxo)
        return
    if TPXO_HARMONICS is not None and not args.no_tide:
        try:
            preflight_tides()
        except (ValueError, RuntimeError) as exc:
            parser.exit(2, f"Forecast setup error: {exc}\n")
    if args.from_json:
        result = json.loads(args.from_json.read_text(encoding="utf-8-sig"))
        if not isinstance(result.get("forecast"), list):
            raise ValueError('The JSON must contain a "forecast" list')
    else:
        result = get_forecast(component_source=args.wave_component_source,
                              credentials_file=args.copernicus_credentials_file)

    if args.from_json:
        fix_legacy_wave_directions(result, force_to=args.legacy_mwd_is_to)
    elif args.legacy_mwd_is_to:
        raise ValueError("--legacy-mwd-is-to is only for --from-json input")
    if args.refresh_waves:
        _refresh_copernicus_waves(result, args.copernicus_credentials_file)
    interpolate_three_hourly(result)
    result["forecast"] = [add_surf_metrics(row) for row in result["forecast"]]
    add_spectral_components(result)
    add_wave_components(result)
    component_count = sum(value is not None for row in result["forecast"]
                          for component in row["wave_components"].values() for value in component.values())
    print(f"Wave components: {component_count}/{len(result['forecast']) * len(WAVE_COMPONENT_PARAMETERS)} "
          "Hs/mean-period/FROM-direction values available", flush=True)
    if args.from_json and not component_count:
        print("This saved JSON has no wave-component values. Run without --from-json to download them.", flush=True)
    elif not args.from_json and not component_count and args.wave_component_source == "open":
        print("WARNING: No partition values were available in this public Open Data feed. "
              "The full ECMWF parameter catalogue does not guarantee public-feed availability. "
              "Authenticated archive users can try --wave-component-source mars. "
              "See https://www.ecmwf.int/en/forecasts/datasets/open-data and "
              "https://www.ecmwf.int/en/computing/software/ecmwf-web-api", flush=True)
    spectral_count = sum(value is not None for row in result["forecast"]
                         for value in row["spectral_band_hs_m"].values())
    print(f"Spectral components: {spectral_count}/{len(result['forecast']) * len(SPECTRAL_BANDS)} "
          "period-band heights available", flush=True)
    if result.get("spectral_metadata", {}).get("retrieval_source") == "copernicus":
        print("Copernicus integrated wave data has no period-band heights; six bands remain null.", flush=True)
    elif args.from_json and not spectral_count:
        print("This saved JSON has no period-band heights. Run without --from-json to download them.", flush=True)
    result["surf_model"] = {
        "coast_facing_from_deg": COAST_FACING_FROM_DEG,
        "breaking_method": "PRELIMINARY: linear shoaling + Snell refraction; Hbreak=gamma*depth",
        "breaking_wave_component": "primary_swell",
        "breaking_period": "Primary-swell mean_period_s as supplied; no peak-period conversion",
        "reference_status": "Merrifield et al. 2004 formula NOT verified or implemented",
        "breaking_gamma": BREAKER_GAMMA,
        "limitations": "No measured nearshore bathymetry, sheltering, reef effects or tidal-depth correction. Beach Hs excludes secondary swell and wind sea. Do not use for safety decisions.",
        "wave_direction_convention": ("FROM (nautical/meteorological); native Copernicus IBI CF-decoded direction (no rotation)"
                                      if result.get("wave_source_metadata", {}).get("retrieval_source") == "copernicus"
                                      else "FROM (nautical/meteorological); native ECMWF GRIB2 mwd (no rotation)"),
        "wind_direction_convention": "FROM (meteorological)",
        "wave_energy": "Offshore mean energy density rho*g*Hs^2/16 in kJ/m2",
        "wave_power": "Approximate deepwater power in kW/m; Te assumed 0.9*Tp",
        "wind_criteria": (f"PROVISIONAL continuous wind quality, {COAST_FACING_FROM_DEG:g} deg is onshore; "
                          f"{(COAST_FACING_FROM_DEG + 180) % 360:g} deg is offshore; "
                          "Glassy takes priority over Offshore breeze; "
                          f"offshore breeze from {OFFSHORE_BREEZE_ANGLE_DEG:g} deg deviation"),
        "wind_threshold_interpolation": "piecewise linear at 0, 90, 135 and 180 deg; equal 135/180 deg thresholds give a full-offshore plateau",
        "offshore_breeze_angle_deg": OFFSHORE_BREEZE_ANGLE_DEG,
        "full_offshore_tolerance_min_deviation_deg": 135.0,
        "wind_polar_anchors_kt": {str(angle): {"glassy": vals[0], "texture": vals[1],
                                                "choppy": vals[2], "blown_out": vals[3]}
                                  for angle, vals in WIND_POLAR_ANCHORS_KT.items()},
        "wind_quality_categories": ["Glassy", "Offshore breeze", "With texture", "Choppy", "Quite messy", "Blown out"],
        "surf_quality_categories": ["Glassy", "Offshore breeze", "With texture", "Choppy", "Quite messy", "Blown out"],
        "weather_note": "tcc in percent; ECMWF tprate converted to mm/h; rain_mm_interval approximates preceding time interval; intense rain icon does not assert thunder",
        "temperature_note": "IFS 2t is 2-m air temperature. IFS skt is a surface skin temperature; over verified sea grid points only, it is an SST proxy, not a dedicated ocean temperature forecast.",
        "height_classes_upper_bounds_m": {label: (limit if math.isfinite(limit) else None)
                                          for limit, label in HEIGHT_BANDS},
    }
    if TPXO_HARMONICS is not None and not args.no_tide:
        add_tpxo_tides(result)
        print(f"Added TPXO9 tide: {len(result['tide']['series'])} samples and "
              f"{len(result['tide']['extrema'])} high/low events")
    elif not args.no_tide:
        print("Tide not included yet. Run --extract-tpxo ATLAS_FOLDER ONCE to embed constituents.")
    if args.from_json and args.from_json.resolve() == OUTPUT.resolve():
        backup = OUTPUT.with_name(OUTPUT.stem + ".before_isurf.json")
        shutil.copy2(OUTPUT, backup)
        print(f"Backed up original input JSON to {backup}")
    OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Saved {len(result['forecast'])} forecast times to {OUTPUT.resolve()}")


if __name__ == "__main__":
    main()
