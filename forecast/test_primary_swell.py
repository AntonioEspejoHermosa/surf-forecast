"""Beach Hs must use only the primary swell, with its unmodified mean period."""

import copy
import unittest

import copernicus_surf_forecast_with_partitions as forecast


class PrimarySwellTests(unittest.TestCase):
    def setUp(self):
        self.row = {
            "hs_m": 3.2, "tp_s": 16, "wave_direction_from_deg": 290,
            "wind_speed_ms": 4, "wind_direction_from_deg": 180,
            "wave_components": {
                "primary_swell": {"hs_m": 1.1, "mean_period_s": 9,
                                  "direction_from_deg": forecast.COAST_FACING_FROM_DEG},
                "secondary_swell": {"hs_m": 2.5, "mean_period_s": 14,
                                    "direction_from_deg": 280},
                "wind_sea": {"hs_m": 1.8, "mean_period_s": 5,
                             "direction_from_deg": 310},
            },
        }

    def test_primary_height_period_and_direction_drive_beach_hs(self):
        result = forecast.add_surf_metrics(self.row)
        expected = forecast.breaking_height(1.1, 9, forecast.COAST_FACING_FROM_DEG)
        self.assertEqual(result["breaking_hs_m"], round(expected, 2))
        self.assertNotEqual(result["breaking_hs_m"], round(forecast.breaking_height(
            self.row["hs_m"], self.row["tp_s"], self.row["wave_direction_from_deg"]), 2))
        self.assertNotEqual(result["breaking_hs_m"], round(forecast.breaking_height(
            1.1, 9 * 1.4, forecast.COAST_FACING_FROM_DEG), 2))

    def test_other_seas_do_not_change_beach_hs(self):
        before = forecast.add_surf_metrics(self.row)
        changed = copy.deepcopy(self.row)
        changed.update(hs_m=10, tp_s=25, wave_direction_from_deg=100)
        changed["wave_components"]["wind_sea"]["hs_m"] = 8
        changed["wave_components"]["secondary_swell"]["hs_m"] = 6
        after = forecast.add_surf_metrics(changed)
        for field in ("breaking_hs_m", "wave_exposed", "surf_height_class"):
            self.assertEqual(before[field], after[field])

    def test_raw_offshore_data_and_components_are_preserved(self):
        original = copy.deepcopy(self.row)
        result = forecast.add_surf_metrics(self.row)
        self.assertEqual(self.row, original)
        for key in ("hs_m", "tp_s", "wave_direction_from_deg", "wave_components"):
            self.assertEqual(result[key], original[key])

    def test_missing_primary_does_not_fall_back_to_total_waves(self):
        self.row["wave_components"].pop("primary_swell")
        result = forecast.add_surf_metrics(self.row)
        self.assertIsNone(result["breaking_hs_m"])
        self.assertIsNone(result["surf_suitable"])

    def test_missing_primary_period_is_unavailable(self):
        self.row["wave_components"]["primary_swell"]["mean_period_s"] = None
        self.assertIsNone(forecast.add_surf_metrics(self.row)["breaking_hs_m"])

    def test_calm_primary_is_zero_even_without_period_or_direction(self):
        self.row["wave_components"]["primary_swell"] = {
            "hs_m": 0, "mean_period_s": None, "direction_from_deg": None}
        self.assertEqual(forecast.add_surf_metrics(self.row)["breaking_hs_m"], 0)

    def test_primary_from_landward_side_is_not_exposed(self):
        self.row["wave_components"]["primary_swell"]["direction_from_deg"] = (
            forecast.COAST_FACING_FROM_DEG + 180) % 360
        result = forecast.add_surf_metrics(self.row)
        self.assertEqual(result["breaking_hs_m"], 0)
        self.assertFalse(result["wave_exposed"])


if __name__ == "__main__":
    unittest.main()
