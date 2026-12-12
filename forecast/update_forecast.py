"""Download into a temporary directory; publish only a complete, fresh forecast."""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from datetime import datetime, timedelta, timezone

import copernicus_surf_forecast_with_partitions as downloader

ROOT = Path(__file__).resolve().parents[1]
OUTPUT_NAME = "ecmwf_surf_forecast.json"
COMPONENTS = ("primary_swell", "secondary_swell", "wind_sea")


def utc(value):
    timestamp = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if timestamp.utcoffset() != timedelta(0):
        raise ValueError(f"Expected a UTC timestamp: {value}")
    return timestamp


def number(value, field, minimum=None, maximum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"Missing/non-finite {field}")
    if minimum is not None and value < minimum:
        raise ValueError(f"{field} below {minimum}")
    if maximum is not None and value > maximum:
        raise ValueError(f"{field} above {maximum}")
    return value


def check_point(point):
    for key, expected in (("latitude", downloader.LAT), ("longitude", downloader.LON)):
        if abs(number(point.get(key), key) - expected) > 1e-5:
            raise ValueError(f"Forecast/tide {key} differs from configured location")


def validate(data, *, now=None, fresh=True):
    now = now or datetime.now(timezone.utc)
    cycle = utc(data["cycle_utc"])
    if fresh and not timedelta(hours=-1) <= now - cycle <= timedelta(hours=30):
        raise ValueError("ECMWF cycle is stale or in the future; keeping published forecast")
    check_point(data["requested_point"])
    if data["wave_component_metadata"]["retrieval_source"] != "copernicus":
        raise ValueError("Expected real Copernicus wave partitions")
    rows = data["forecast"]
    hours = list(range(0, min(downloader.END_HOUR, 144) + 1, 3))
    hours += list(range(150, downloader.END_HOUR + 1, 6))
    if len(rows) != len(hours):
        raise ValueError(f"Expected {len(hours)} forecast times, received {len(rows)}")
    times = [utc(row["time_utc"]) for row in rows]
    if times != [cycle + timedelta(hours=h) for h in hours]:
        raise ValueError("Forecast times are missing, duplicated or misaligned")
    if fresh and times[-1] < now + timedelta(days=5):
        raise ValueError("Forecast does not cover the next five days")
    for row in rows:
        for field in ("hs_m", "breaking_hs_m", "wind_speed_ms"):
            number(row.get(field), field, 0)
        number(row.get("tp_s"), "tp_s", 0.01)
        number(row.get("wave_direction_from_deg"), "wave direction", 0, 360)
        number(row.get("tide_m"), "tide_m")
        number(row.get("air_temperature_c"), "air temperature")
        if row["wind_speed_ms"] >= 0.05:
            number(row.get("wind_direction_from_deg"), "wind direction", 0, 360)
        for name in COMPONENTS:
            component = row["wave_components"][name]
            height = number(component.get("hs_m"), f"{name} height", 0)
            # Calm partitions legitimately have no period or direction.
            if height >= 0.1:
                number(component.get("mean_period_s"), f"{name} period", 0.01)
                number(component.get("direction_from_deg"), f"{name} direction", 0, 360)
    tide = data["tide"]
    check_point(tide["location"])
    if tide["model"] != "TPXO9" or not tide["extrema"]:
        raise ValueError("TPXO9 tide predictions and extrema are required")
    series = tide["series"]
    tide_times = [utc(sample["time_utc"]) for sample in series]
    if not tide_times or tide_times[0] > times[0] or tide_times[-1] < times[-1]:
        raise ValueError("Tide curve does not cover forecast")
    if any(b - a != timedelta(minutes=downloader.TIDE_INTERVAL_MIN)
           for a, b in zip(tide_times, tide_times[1:])):
        raise ValueError("Tide curve has gaps or duplicate times")
    for sample in series:
        number(sample.get("level_m"), "tide level")
    for event in tide["extrema"]:
        utc(event["time_utc"])
        number(event.get("level_m"), "tide extremum")
    return f"{len(rows)} forecast times; {len(series)} tide samples; cycle {data['cycle_utc']}"


def download(root=ROOT):
    # No credentials are passed on the command line or written to the repository.
    for key in ("COPERNICUSMARINE_SERVICE_USERNAME", "COPERNICUSMARINE_SERVICE_PASSWORD"):
        if not os.environ.get(key):
            raise ValueError(f"Configure the private GitHub Actions secret {key}")
    with TemporaryDirectory(prefix="surf-forecast-") as temporary:
        subprocess.run([sys.executable, str(Path(downloader.__file__).resolve())],
                       cwd=temporary, check=True)
        candidate = Path(temporary) / OUTPUT_NAME
        data = json.loads(candidate.read_text(encoding="utf-8-sig"))
        summary = validate(data)
        # Stage on the destination filesystem for an atomic replacement.
        pending = root / (OUTPUT_NAME + ".pending")
        try:
            shutil.copyfile(candidate, pending)
            pending.replace(root / OUTPUT_NAME)
        finally:
            pending.unlink(missing_ok=True)
    print(f"Validated: {summary}")


def prepare_site(root=ROOT):
    # Only public display files enter the Pages artifact.
    site = root / "_site"
    site.mkdir(exist_ok=True)
    for name in ("index.html", OUTPUT_NAME):
        shutil.copyfile(root / name, site / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish-existing", action="store_true",
                        help="Publish a manual site/data edit without downloading again")
    args = parser.parse_args()
    if args.publish_existing:
        data = json.loads((ROOT / OUTPUT_NAME).read_text(encoding="utf-8-sig"))
        print(f"Validated existing data: {validate(data, fresh=False)}")
    else:
        download()
    prepare_site()
