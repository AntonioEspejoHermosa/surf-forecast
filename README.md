# Surf forecast

[Open the forecast](https://antonioespejohermosa.github.io/surf-forecast/)

GitHub Actions downloads and publishes the forecast daily at **06:00 Europe/Madrid**, including summer/winter clock changes. GitHub may queue scheduled jobs, so publication can occur a little later. The computer can be off.

Waves and the two swell partitions plus wind sea come from **Copernicus Marine IBI**; wind and weather from **ECMWF Open Data (CC BY 4.0)**; tides use the cached **TPXO9** constituents for the configured location. The existing display and compass settings are unchanged.

Beach Hs is calculated from the **primary swell only**, using its supplied height, mean period and FROM direction. Secondary swell and wind sea remain visible in the compasses but do not contribute to Beach Hs. Component periods are displayed as supplied by the model, without a mean-to-peak multiplier; the main Period row retains the supplied total-wave peak period.

The output uses a consistent **3-hour interval**. Native six-hour intervals beyond day six are filled at their midpoint, with interpolated times marked by an asterisk in the display and identified in the JSON. Scalars use linear interpolation, wave directions use the shortest arc across north, and wind uses vector interpolation. Beach Hs and conditions are recalculated from those inputs. Native forecast values are retained, and tides keep their separate 10-minute prediction series. Interpolation follows partition labels rather than tracking individual swell systems.

## Automatic updates

The workflow is `.github/workflows/update-forecast.yml`. It downloads into a temporary folder, checks forecast freshness, partitions, location and tides, commits only `ecmwf_surf_forecast.json`, then deploys the website. A failed download leaves the last published forecast online. Check the cycle date displayed on the forecast.

Repository **Settings → Secrets and variables → Actions** must contain these private secrets:

- `COPERNICUSMARINE_SERVICE_USERNAME`
- `COPERNICUSMARINE_SERVICE_PASSWORD`

Never put login details in the code or JSON. GitHub Pages **Settings → Pages → Source** must be **GitHub Actions**.

To update immediately, open **Actions → Update forecast and website → Run workflow → main**. Check the run there for errors. Public repository schedules can be disabled by GitHub after 60 days without repository activity; daily forecast commits normally keep this active.

Pushing an updated `index.html` or manually downloaded JSON to `main` also republishes the site without downloading again.

## Downloader

The cloud copy is `forecast/copernicus_surf_forecast_with_partitions.py`; dependencies in `forecast/requirements.txt` use Python 3.12. Edit the cloud copy when changing forecast settings. The original downloader outside this repository stays available for local use.

The current point is **43.4611° N, 3.9253° W**, with seaward beach normal **340°**. Changing location also requires replacing the embedded TPXO constituents for that point.

After automatic updates, run `git pull --rebase` in your local repository before making/pushing changes, to include the new forecast commits.
