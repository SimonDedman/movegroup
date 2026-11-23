---
title: "NEWS.md"
author: "Simon Dedman"
date: "2024-05-13"
output: html_document
---
# development version
* **Location error fix (changes results).** `moveLocErrorCalc()` previously returned the half-width of the input confidence interval (about 1.96 x SE for the default 95% limits), but `movegroup()` passes `moveLocError` to `move` functions that treat it as the standard deviation of the location error. Location error was therefore overestimated about 1.96-fold (about 3.84-fold as a variance), which lowers the estimated Brownian motion variance and smooths and enlarges UD contours. `moveLocErrorCalc()` gains a `ci` argument (default 0.95) and now returns the standard deviation (half-width / `qnorm(1 - (1 - ci) / 2)`). Results from earlier versions that used `moveLocErrorCalc()` should be rerun. Reported by Vital Heim.
* `moveLocErrorCalc()` now measures great circle distances in metres by default (`projectedcrs = NULL`), so results are correct anywhere on the globe. Previously it always projected to `projectedcrs` (default 32617, UTM zone 17N), which distorts distances away from that zone (e.g. about +40% in south-east Australia and at 60 degrees N). Pass a CRS to `projectedcrs` to keep the old behaviour.
* `moveLocErrorCalc()` returned the four individual limit distances instead of their mean when given a single row, and failed on tibbles despite documenting them as accepted; both fixed.
* `moveLocError` documentation in `movegroup()`, the README, and the vignette now states that it is a standard deviation in metres, and gives guidance for choosing it for raw Argos, GPS, and acoustic data. The previous advice to use the receiver detection range for acoustic data overestimated the location error.

# v2026.07.01 
* dBGB engine added, plotraster functionality increased by adding user definable contour and UD surface levels, changed from raw probability UD calculations to volumetric UD calculations, long time gaps in data masked via @segments approach in move object rather than via bursting

# v2025.05.13
* stitchraster added, movegroup made more efficient and updated for tidyselect 1.2.0

# v2024.03.05
* first CRAN release


<!-- If an item is related to an issue in GitHub, include the issue number in parentheses, e.g. (#​10).
If an item is related to a pull request, include the pull request number and the author, e.g. (#​101, @hadley).
Doing this makes it easy to navigate to the relevant issues on GitHub.-->
