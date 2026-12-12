"""Publication checks: incomplete/stale data must never replace a good forecast."""

import copy
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import update_forecast as update


class PublicationTests(unittest.TestCase):
    def setUp(self):
        self.cycle = datetime(2026, 12, 12, tzinfo=timezone.utc)
        stamp = lambda value: value.isoformat().replace("+00:00", "Z")
        hours = list(range(0, 145, 3)) + list(range(150, 181, 6))
        point = {"latitude": update.downloader.LAT, "longitude": update.downloader.LON}
        self.data = {
            "cycle_utc": stamp(self.cycle), "requested_point": point,
            "wave_component_metadata": {"retrieval_source": "copernicus"},
            "forecast": [{
                "time_utc": stamp(self.cycle + timedelta(hours=h)),
                "hs_m": 1.5, "breaking_hs_m": 1.3, "wind_speed_ms": 4,
                "tp_s": 12, "wave_direction_from_deg": 310, "tide_m": 0.4,
                "air_temperature_c": 15, "wind_direction_from_deg": 180,
                "wave_components": {name: {"hs_m": 0.8, "mean_period_s": 8,
                                          "direction_from_deg": 300}
                                    for name in update.COMPONENTS},
            } for h in hours],
            "tide": {"model": "TPXO9", "location": copy.deepcopy(point),
                     "series": [{"time_utc": stamp(self.cycle + timedelta(minutes=m)),
                                 "level_m": 0.4} for m in range(0, 180 * 60 + 1, 10)],
                     "extrema": [{"time_utc": stamp(self.cycle), "level_m": 1.2}]},
        }

    def check(self):
        return update.validate(self.data, now=self.cycle + timedelta(hours=5))

    def test_complete_forecast(self):
        self.assertIn("55 forecast times", self.check())

    def test_stale_cycle_rejected(self):
        with self.assertRaisesRegex(ValueError, "stale"):
            update.validate(self.data, now=self.cycle + timedelta(days=2))

    def test_missing_time_rejected(self):
        self.data["forecast"].pop()
        with self.assertRaises(ValueError):
            self.check()

    def test_calm_component_can_have_no_period_or_direction(self):
        self.data["forecast"][0]["wave_components"]["wind_sea"] = {
            "hs_m": 0, "mean_period_s": None, "direction_from_deg": None}
        self.check()

    def test_energetic_component_needs_period(self):
        self.data["forecast"][0]["wave_components"]["primary_swell"]["mean_period_s"] = None
        with self.assertRaises(ValueError):
            self.check()

    def test_wrong_tide_location_rejected(self):
        self.data["tide"]["location"]["latitude"] = 36
        with self.assertRaises(ValueError):
            self.check()

    def test_tide_gap_rejected(self):
        self.data["tide"]["series"].pop(2)
        with self.assertRaisesRegex(ValueError, "gaps"):
            self.check()

    def test_bad_download_preserves_published_file(self):
        def fake_download(*args, **kwargs):
            (Path(kwargs["cwd"]) / update.OUTPUT_NAME).write_text(json.dumps(self.data))

        self.data["forecast"][0]["hs_m"] = None
        with TemporaryDirectory() as temporary, \
                patch.dict(update.os.environ, {"COPERNICUSMARINE_SERVICE_USERNAME": "test",
                                               "COPERNICUSMARINE_SERVICE_PASSWORD": "test"}), \
                patch.object(update.subprocess, "run", side_effect=fake_download):
            target = Path(temporary) / update.OUTPUT_NAME
            target.write_bytes(b"last good forecast")
            with self.assertRaises(ValueError):
                update.download(Path(temporary))
            self.assertEqual(target.read_bytes(), b"last good forecast")


if __name__ == "__main__":
    unittest.main()
