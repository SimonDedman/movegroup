
<!-- README.md is generated from README.Rmd. Please edit that file -->

# movegroup

<!-- badges: start -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10607926.svg)](https://doi.org/10.5281/zenodo.10607926)
[![R-CMD-check](https://github.com/SimonDedman/movegroup/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/SimonDedman/movegroup/actions/workflows/R-CMD-check.yaml)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/movegroup)](https://cran.r-project.org/package=movegroup)
[![CRAN RStudio mirror
downloads](https://cranlogs.r-pkg.org/badges/movegroup)](https://cran.r-project.org/package=movegroup)
<!-- badges: end -->
<!-- badgeplacer(location = ".", status = "active", githubaccount = SimonDedman, githubrepo = movegroup, branch = master, name = "README.Rmd") -->

<p align="center">
<img src="man/figures/logo.png" width="200">
</p>

### Install, help, background reading

To install on Linux systems it may be required to type, in terminal:

``` r
sudo apt install libgeos-dev
sudo apt install libproj-dev
sudo apt install libgdal-dev
```

then manually install `rgeos` and `rgdal` in R/RStudio. However be
advised these packages are being depreciated in late-2023.

The `cropsavedimage` parameter in the plotraster function crops the
output image, removing excess whitespace, and uses `magick::image_trim`.
`magick` requires system preinstall.

``` r
deb: libmagick++-dev (Debian, Ubuntu)
rpm: ImageMagick-c++-devel (Fedora, CentOS, RHEL)
csw: imagemagick_dev (Solaris)
brew: imagemagick@6 (MacOS)
```

Also see each script’s Details section in the manual pages, as these
frequently contain tips or common bugfixes.

------------------------------------------------------------------------

### Academic background and rationale

An animal’s home range can be defined as the area traversed by an animal
within which it engages in normal activities e.g., foraging, mating
([Burt,
1943](https://academic.oup.com/jmammal/article-abstract/24/3/346/894801)).
The most basic home range estimation method is the minimum convex
polygon (MCP), which draws a polygon enclosing all relocations ([Mohr,
1947](https://www.jstor.org/stable/2421652)). However, due to
subjectivity of the home range definition, a new term was coined: the
utilization distribution (UD; [Winkle,
1975](https://www.jstor.org/stable/3800474)).

The UD is an improvement upon the MCP-derived home range estimation
because this definition not only quantifies the size of a tracked
animal’s home range, but also the intensity with which sub-areas within
the home range are used ([Worton,
1989](https://esajournals.onlinelibrary.wiley.com/doi/10.2307/1938423)).
The kernel utilization distribution (KUD) is the first method that
incorporated UDs for home range estimation. This method applies a
bivariate kernel function over each location fix, after which resulting
values are averaged. However, the KUD assumes no spatial and temporal
autocorrelation in the data, which is of course unrealistic in the
context of animal movement data that are inherently spatially and
temporarily autocorrelated.

<figure>
<img src="./vignettes/figures/relocationsUDvignette.png"
alt="Relocations and UD" />
<figcaption aria-hidden="true">Relocations and UD</figcaption>
</figure>

[Horne et
al. (2007)](https://esajournals.onlinelibrary.wiley.com/doi/10.1890/06-0957.1)
describe the use of movement models that incorporate Brownian motion
(Brownian bridge moment model, BBMM), which offers a more sophisticated
way to estimate space use. The traditional BBMM integrates the temporal
component of tracking data by explicitly modelling movements between
consecutive relocations. This is achieved by accounting for both the
order of subsequent relocations as well as the travel time between them.
The BBMM reconstructs the movement path by computing biased random walk
iterations, creating a probability density distribution or “bridge”
between two consecutive relocations where the animal could have been
when it was not detected.

<figure>
<img src="./vignettes/figures/BBtrajectoryvignette.png"
alt="KUD vs BBKUD" />
<figcaption aria-hidden="true">KUD vs BBKUD</figcaption>
</figure>

A minimal time difference among relocations is then suggestive of a
straight-line movement, and therefore the variance in Brownian motion
(the associated error of the movement path) would be small; conversely,
a larger time difference is suggestive of a tortuous movement path,
which would result in a larger Brownian motion variance of the bridge.

<figure>
<img src="./vignettes/figures/BBvariancesvignette.png"
alt="Variances" />
<figcaption aria-hidden="true">Variances</figcaption>
</figure>

Kranstauber et al. (2012) later introduced the dynamic BBMM (dBBMM),
which improves upon the traditional BBMM in its calculation of
utilization distribution (UD) statistics. While the Brownian motion
variance in the BBMM is static i.e., constant throughout the movement
track, the dBBMM allows this variance to vary to allow for changes in in
behaviour along the movement trajectory (e.g., foraging, travelling,
resting, etc.). The result is improved performance in predicting animal
locations. The dBBMM is also better equipped in dealing with irregular
sampling of tracks, and would therefore be applied more appropriately to
telemetry data for which you can anticipate gaps in detection (e.g., due
to tags requiring to breach the ocean surface to transmit their location
to a satellite (‘Smart Position Only Tag’ or SPOT), which depends on the
animal’s behaviour, or tag-equipped aquatic animals leaving a fixed
acoustic receiver array, or a tag’s line of sight with a satellite being
obstructed by physical structures, etc.). However, the movement across
Brownian bridges is assumed to be diffusive, which means that the
movement between consecutive locations is equally likely to happen is
all directions. This assumption has been challenged as animal movement
likely contains directional bias and consequently, Kranstauber et
al. (2014), introduced dynamic Bivariate Gaussian Bridges (dBGB), where
the diffusion between two locations, i.e. the Brownian variance
estimate, is split into two directions: one aligned with the direction
towards the next location and one orthogonal to it. Thus, dBGBs may
provide a more accurate method to capture directional correlation in
movement, which may improve the quantification of UDs via estimating
movement anisotropies.

The dBBMM and the dBGB are calculated using the ‘move’ package. While
this package is great for calculating UDs, the package can only
calculate a model and output a UD for a single individual. Grouping
individuals together to create a group-level/aggregated UD is not
realistic, because the brownian.bridge.dyn() and dynBGB() functions
require a chronological movement path as input; grouping multiple
individuals together would imply that individuals can teleport. This
package that builds on the move package by being able to handle multiple
individuals simultaneously, and aggregates individual UDs in a single
group-level UD, offering significant advancements in the investigation
of group-/population level space use estimation of telemetered animals.
Of additional benefit is the ability to incorporate heterogeneous survey
design e.g. unbalanced numbers of receivers across multiple arrays. All
functions are designed to maximally automate the typical methodological
pipeline, offloading the workload and technical skill required to (e.g.)
scale and reproject multiple movement tracks to an optimal shared
projection and extent, and plot output maps containing various disparate
elements.

We strongly recommend that you download papers:

[Kranstauber](https://doi.org/10.1111/j.1365-2656.2012.01955.x), B.,
Kays, R., LaPoint, S. D., Wikelski, M. and Safi, K. (2012) A dynamic
Brownian bridge movement model to estimate utilization distributions for
heterogeneous animal movement. Journal of Animal Ecology.

[Kranstauber](https://link.springer.com/article/10.1186/2051-3933-2-5),
B., Safi, K. & Bartumeus, F. (2014) Bivariate Gaussian bridges:
directional factorization of diffusion in Brownian bridge movement
models. Movement Ecology.

[Kranstauber](https://CRAN.R-project.org/package=move), B., M. Smolla &
A. K. Scharf. (2019) Move: visualizing and analyzing animal track data.
R package version 4.2.4 (at 2023-08-15).

[van Zinnicq Bergmann](https://doi.org/10.1016/j.biocon.2022.109469), M.
P. M., Guttridge, T. L., Smukall, M. J., Adams, V. M., Bond, M. E.,
Burke, P. J., Fuentes, M. M. P. B., Heinrich, D. D. U., Huveneers, C.,
Gruber, S. H., and Papastamatiou, Y. P. (2022) Using movement models and
systematic conservation planning to inform marine protected area design
for a multi-species predator community. Biological Conservation.

[Strickland](https://doi.org/10.1007/s10750-021-04764-x), B. A.,
Gastrich, K., Beauchamp, J. S., Mazzotti, F. J. and Heithaus, M. R.
(2021) Effects of hydrology on the movements of a large-bodied predator
in a managed freshwater marsh. Hydrobiologia

Also it’s imperative you read the R help files for each function before
you use them. In RStudio: Packages tab, scroll to movegroup, click its
name, the click the function to see its man (manual) page. Read the
whole thing. Function man pages can also be accessed from the console by
typing `?function`.

------------------------------------------------------------------------

### movegroup

Visualizing and Quantifying Space Use Data for Groups of Animals

Automates dynamic Brownian bridge movement model calculation for
utilization distribution (UD) estimation for multiple individuals
simultaneously, using functions in the ‘move’ package. The authors are
indebted to the move package authors Bart Kranstauber, Marco Smolla, and
Anne K Scharf, and to Sarah Becker for seed code which inspired the
development of the movegroup::movegroup function.

The movegroup function takes a dataframe of positions, datetimes, and
IDs, e.g. from marine species, such as sharks or turtles being tracked
by satellite or acoustic tags. These data are filtered to remove
individuals with too few data to process, a group-level basemap raster
is created upon which to calculate and later plot dBBMM utilisation
distribution hotspots, then each individual has a movement track
calculated using the move package, data gaps are assessed and the track
split into multiple segments if gaps are too long, those segments have a
dynamic Brownian Bridge Movement Model and variance calculated on them
again using the move package, then the 50 and 95% utilisation
distribution volume areas are calculated. Finally the outputs are saved
on a per-unique-ID basis.

For this and all functions, see the function’s help for specifics on the
function parameters, as well as errors and their origins.

Running the function is as simple as:

``` r
data("TracksCleaned")
mysavedir <- "/your/directory/here/"
movegroup(
 data = TracksCleaned,
 ID = "Shark",
 Datetime = "Datetime",
 Lat = "Lat",
 Lon = "Lon",
 savedir = mysavedir)
```

The function does not contain a parameter to define grouping variables,
i.e. the option to automatically aggregate individual utilization
distributions (UDs) within multiple treatment groups (e.g. species, sex,
season, etc.) into a single group-level UD for each of those treatment
groups. However, we provide an example code how this can be achieved and
automated without having to specify a parameter withing the function.
Please see inst/Misc/example_groups.R.

It is imperative that you appraise yourself of the meaning of the
various parameters as they pertain to your data, most notably the
location error standard deviation `moveLocError` (see Location error
below), and variously buffpct, rasterExtent, rasterResolution, centre
for sizing your data and rasters, which has implications for later
plotting. It might be that you need to adjust these elements after later
seeing the resulting plots from `plotraster`, or if an overly large
raster has caused a crash.

------------------------------------------------------------------------

### stitchraster

If over-large datasets cause RAM crashes for movegroup, one can run
batches of individuals in movegroup then join the individual saved
area.ct csv files.

------------------------------------------------------------------------

### scaleraster

Scales Individual Utilization Distribution Rasters and Volume Area
Estimates

Scales individual-level utilization distribution (UD) rasters from 0 to
1 to facilitate interpretation as relative intensity of utilization (as
opposed to absolute), making comparisons across individuals and
interpretations at the group level more straightforward. Subsequently,
scaled individual-level rasters are aggregated to create a single
group-level UD raster. See <https://github.com/SimonDedman/movegroup/>
for issues, feedback, and development suggestions. There is an option to
account for bias in acoustic receiver array spatial representation (see
Details).

The process employed by the function is:

1.  Scale rasters: Individual-level UD rasters are scaled from 0 to 1 by
    dividing each raster by the maximum probability density value
    occurring within the raster set.

2.  Aggregate into a group-level raster: Scaled individual-level rasters
    are summed to create a single group-level UD raster.

3.  Re-scale to 0 to 1: The group-level raster is divided by its own
    maximum value.

4.  Weight raster (optional): The scaled group-level UD raster is
    divided by the specified weighting factor(s). Note that this is only
    useful if you want to account for an unbalanced listening station
    (e.g., acoustic receivers) array and have split up the study site
    and receivers in regions, and have run `movegroup` for each regional
    dataset separately. See [van Zinnicq Bergmann et
    al. 2022](https://doi.org/10.1016/j.biocon.2022.109469) for example.
    If not applicable, leave as `1`, the default.

5.  Standardize raster: Standardize the potentially weighted and scaled
    group-level UD raster so that its values sum to 1.

6.  Export as geographical (latlon) CRS file: Change crs to latlon for
    plotting and calculation purposes, save file, continue.

7.  Estimate 50 and 95pct contour volume areas: For each scaled
    individual-level UD raster, estimate 50 and 95pct contour volume
    areas, as well as their mean and standard deviation. Additionally,
    the 50 and 95pct volume area is estimated for the group-level UD
    raster.

8.  Export the projected-CRS group-level raster.

Having run the `movegroup` function above, `scaleraster` is run with:

``` r
scaleraster(path = mysavedir)
```

To weigh by number of positions per ID, fewer locations = lower
weighting value = higher final values after dividing by weighting. This
scales all IDs up to match the group max.

``` r
Weighting <- TracksCleaned |>
   dplyr::group_by(Shark) |>
   dplyr::summarise(N = n()) |> 
   dplyr::filter(N > 23) |> 
   dplyr::mutate(N = N / max(N, na.rm = TRUE)) |> 
   dplyr::pull(N)
scaleraster(path = mysavedir, weighting = Weighting)
```

------------------------------------------------------------------------

### alignraster

Combines Region-Specific Group-Level UD Rasters into a Single Raster

Extends the spatial extent of each area-specific group-level raster to
the spatial extent shared by all rasters. This will only be required if
you have multiple individuals (e.g. different sharks) divided amongst a
few discrete areas (e.g. around different islands) and the effort
(e.g. receiver coverage) is different among islands. Not required for
multiple individuals all within the same region or sampling regime.

To loop `movegroup` and `scaleraster` through `tide` subsets:

``` r
tide <- c("H", "M", "L")
for (i in tide) {
 dir.create(paste0(mysavedir, i))
  movegroup(
    data = TracksCleaned[TracksCleaned$T.Ph == i, ],
    ID = "Shark",
    Datetime = "Datetime",
    Lat = "Lat",
    Lon = "Lon",
    savedir = paste0(mysavedir, i, "/"))
  
  scaleraster(path = paste0(mysavedir, i),
              crsloc = paste0(mysavedir, i))
}

alignraster(folderroots = paste0(mysavedir, tide),
            foldernames = tide,
            savefolder = paste0(mysavedir, "Aligned"))
```

------------------------------------------------------------------------

### plotraster

Plots a Group-Level Utilization Distribution

Plots 50 and 95pct contours of a group-level utilization distribution
raster on a spatial map background. Contains functionality to also
visualize geographic locations of individual listening stations (e.g.,
acoustic receivers) as well as the entire surface UD.

This function plots the outputs of `scaleraster`, and individual
`movegroup` rasters if desired.

For plottitle, you can use the term ‘home range’ when an animal can be
detected wherever it goes i.e. using GPS, satellite or acoustic
telemetry whereby it is known that acoustic receivers cover the entire
home range of the study species. This term is problematic when applied
to a passive acoustic telemetry setting where an array of
non-overlapping receivers are used to assess local space use patterns
i.e. the home range is bigger than the coverage by the acoustic array.

See the function’s help for specifics on the function parameters, as
well as errors and their origins.

*To get Google map basemaps:*

(from [here](https://www.youtube.com/watch?v=O5cUoVpVUjU)):

1.  Sign up with dev console
    1.  You must enter credit card details, but won’t be charged if your
        daily API requests stay under the limit.
    2.  Follow the
        [link](https://console.cloud.google.com/projectselector2/apis/dashboard?supportedpurview=project).
    3.  Sign up for Google cloud account (it may auto populate your
        current gmail), click agree and continue.
    4.  Click the navigation email in the top left corner and click on
        Billing.
    5.  Create a billing account – they will NOT auto charge after trial
        ends.
    6.  Enter information, click on ‘start my free trial’. They may
        offer a free credit for trying out their service. More pricing
        details [here](https://mapsplatform.google.com/pricing/).
    7.  Click “Select a Project” then “New project” in the top right
        corner.
    8.  Enter Project Name, leave Location as is, click “Create”.
    9.  You should now see your project name at the top, where the
        drop-down menu is.
2.  Enable Maps and Places API
    1.  Click ‘Library’ on the left.
    2.  In the search field type “Maps”.
    3.  Scroll down, click “Maps Java Script API”.
    4.  Click Enable.
    5.  Click ‘Library’ again, search “Places”, click on “Places API”.
    6.  Click Enable.
3.  Create Credentials for API Key
    1.  Return to ‘APIs & Services’ page.
    2.  Click on Credentials.
    3.  At the top click ‘Create Credentials \> API Key’.
    4.  API key should pop up with option to copy it.
    5.  You can restrict the key if you want by following steps 4 & 5
        [here](https://www.youtube.com/watch?v=O5cUoVpVUjU&t=232s).

Having run the movegroup and scaleraster function examples:

``` r
plotraster(
 x = paste0(mysavedir, "Scaled/All_Rasters_Scaled_Weighted_UDScaled.asc"),
 mapsource = "stamen",
 maptype = "terrain",
 savedir = paste0(mysavedir, "Plot"),
 xlatlon = paste0(mysavedir, "Scaled/All_Rasters_Scaled_Weighted_LatLon.asc"),
 locationpoints = TracksCleaned |> dplyr::rename(lat = "Lat", lon = "Lon"),
 pointsincontourssave = paste0(mysavedir, "Scaled/pointsincontours.csv"))
```

If you’ve setup your Google maps API, you can expect graphics such as:

![plotraster-output](./vignettes/figures/plotrasterVignette.png) \*\*\*

### plotUDmap

While `plotraster` is a useful function to prepare submission-ready
visualisations of your dBBMM/dBGB-derived UDs, it may sometimes be
informative to plot the UDs together with environmental information such
as elevation (bathymetry or topography), temperature information, or
habitat suitability rasters.

We therefore wrote the `plotUDmap` function that plots the general
(e.g. 95pct) and core (e.g. 50pct) utilization distribution (UD)
contours of a group-level UD raster from `movegroup` on a map optionally
with bathymetry, land elevation, landmasses, state borders and EEZ
boundaries. Similar to `plotraster`, the function still contains
functionality to visualize the entire UD surface area on a continuous
scale, geographic locations of individual listening stations
(e.g. acoustic receivers), original animal positions, their centre of
activity. However, `plotUDmap` replaces the ggmap basemaps (i.e. google
or stadia) from `plotraster` by basemap layers of bathymetry,
topography, land, EEZs, and state borders, which are all downloaded
automatically and stored in ‘cachedir’. The function allows specifying
user-preferred rasters and aesthetics such as contour line types,
contour labels, legends, and theme. An optional scalebar and north arrow
can be added.or a user-specified background raster.

If you use ‘plotUDmap’ with its defaults, use data from an aquatic
species, and add a scalebar and north arrow you can expect maps that
look like this:

![plotUDmap-output](./vignettes/figures/plotUDmapVignette.png) \*\*\*

### Location error

`moveLocError` is the standard deviation (SD) of each position’s
location error, in metres. `movegroup()` passes it to
`move::brownian.motion.variance.dyn()` and `move::brownian.bridge.dyn()`
(dBBMM), or to `move::dynBGBvariance()` and `move::dynBGB()` (dBGB),
which square it and use it as the variance of a normally distributed
error around each position. Supply a single value for all positions, or
a vector with one value per row of `data`.

It is not a confidence interval half-width, a maximum error, or a
receiver detection range. Passing any of those overestimates the error:
more of the animal’s movement is attributed to measurement error, the
estimated Brownian motion variance drops, and UD contours become
smoother and larger. Versions of movegroup before 2026.11 returned the
95% half-width (about 1.96 SD) from `moveLocErrorCalc()`, and suggested
the detection range for acoustic data; results produced that way should
be rerun.

Find your data type below and follow its steps. The sources, verbatim
quotes, and arithmetic behind this section are in
[location_error_sources.md](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md),
and for boat GPS in active tracking,
[boat_gps_sources.md](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/boat_gps_sources.md);
both are also installed with the package, in
`system.file("Misc", package = "movegroup")`.

#### 1. State space model output with confidence limits (e.g. aniMotum)

1.  Build lower and upper limits for each location. The aniMotum
    workflow linked under `moveLocErrorCalc` below uses x ± 1.96 ×
    `x.se` and y ± 1.96 × `y.se`, converted to the longitude and
    latitude columns `lon025`, `lon975`, `lat025` and `lat975`.
2.  Run `moveLocErrorCalc()`, giving the confidence level of your limits
    as `ci`. Distances are measured on the globe (great circle), so no
    projection is needed:

``` r
myMoveLocError <- moveLocErrorCalc(myData, ci = 0.95)
```

| Your limits are | `ci` |
|----|----|
| ±1.96 SE, or 2.5 and 97.5 percent posterior percentiles | 0.95 (default) |
| ±1.645 SE, or 5 and 95 percent posterior percentiles | 0.90 |
| ±1 SE | `pnorm(1) - pnorm(-1)` (0.6827) |

Shortcut for aniMotum users: before fitting, aniMotum converts your
longitudes and latitudes into Mercator map coordinates in kilometres
(unless you supplied your own projection), and reports each location’s
standard errors, `x.se` and `y.se`, in those Mercator kilometres. They
are already SDs, so you can skip building limits and calling
`moveLocErrorCalc()`: average them, convert kilometres to metres, and
multiply by the cosine of latitude, because Mercator stretches distances
by 1 / cos(latitude) (a Mercator kilometre at 60 degrees N is half a
real kilometre). If you fitted with your own projection, use steps 1 and
2 instead.

``` r
myMoveLocError <- (fit$x.se + fit$y.se) / 2 * 1000 * cos(fit$lat * pi / 180)
```

If your limits are percentiles (e.g. 95%) of a skewed posterior
distribution (e.g. light-based geolocation near the equinoxes, or a
posterior truncated by a land mask), the SD from `moveLocErrorCalc()` is
an approximation, because the conversion assumes normal errors placed
symmetrically around the location.

#### 2. Raw Argos data with Kalman filter error ellipses

Argos locations processed with the Kalman filter come with an error
ellipse: a semi-major axis and a semi-minor axis (in metres) and an
orientation. The state space model packages ‘crawl’ and ‘aniMotum’ both
treat each semi-axis as √2 × the SD along that axis ([Jonsen et al.,
2020](https://doi.org/10.1186/s40462-020-00217-7)). To reduce an ellipse
to the single SD that `move` takes:

``` r
# column names depend on where you downloaded your Argos data
myData$moveLocError <- sqrt((myData$semi_major^2 + myData$semi_minor^2) / 4)
```

Treat these values as a minimum. In a stationary test, the Argos error
ellipse “included the true position only 15–29% of the time for location
codes 3, 2, 1, and A” ([Boyd & Brightsmith,
2013](https://doi.org/10.1371/journal.pone.0063051)). Fitting a state
space model (route 1) handles ellipses properly and is the better
option. Other ways to reduce an ellipse to one SD are compared in
[location_error_sources.md, section
2](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md#2-argos-kalman-error-ellipses-semi-major-semi-minor-orientation).

#### 3. Raw Argos data with location classes only

Look up an SD per location class (LC). Use the empirical column matching
how your data were processed (Kalman filter or least squares; check your
Argos processing settings). The CLS nominal values are the
manufacturer’s stated one-sigma error radius ([CLS Argos User’s
Manual](https://www.argos-system.org/wp-content/uploads/2023/01/CLS-Argos-System-User-Manual.pdf),
section 3.4). Independent tests disagree on whether real errors are
larger or smaller than stated. [Teo et
al. (2004)](https://doi.org/10.3354/meps283081), citing [Vincent et
al. (2002)](https://doi.org/10.1111/j.1748-7692.2002.tb01025.x), noted
that “the precision of these locations may be better than stated by
Argos”. [Costa et
al. (2010)](https://doi.org/10.1371/journal.pone.0008677), tracking
free-ranging pinnipeds at sea, found errors “approximately 300% greater
for LC-3 and LC-2”, but that comparison was against the older Argos
values of 150, 350 and 1000 m for LC 3, 2 and 1, which Argos has since
relaxed. Against the current values the differences are small: the
empirical SDs below are slightly above the CLS bound for LC 3, and
similar to or below it for LC 2 and LC 1 (Vincent et al.’s captive-seal
values, as reported by Costa et al., convert to SDs of about 236, 389
and 802 m). Wild, diving animals tend to give larger errors than captive
or stationary tests, so prefer the empirical columns for wild animals.

| LC | CLS nominal 1 SD (m) | Empirical SD, Kalman filter (m) | Empirical SD, least squares (m) |
|----|----|----|----|
| 3 | \< 250 | 314 | 288 |
| 2 | 250 to 500 | 440 | 613 |
| 1 | 500 to 1500 | 840 | 742 |
| 0 | \> 1500 | 1750 | 2385 |
| A | none given | 980 | 3667 |
| B | none given | 1261 | 6696 |
| Z | invalid: remove these locations |  |  |

The empirical SDs are sqrt((lat² + lon²) / 2) of the per-axis 68th
percentile errors (for one axis, the 68th percentile of absolute error
is about 1 SD), from pinnipeds carrying both Argos and Fastloc GPS tags:
Kalman filter from [Lowther et
al. (2015)](https://doi.org/10.1371/journal.pone.0124754), Table 1
(combined); least squares from [Costa et
al. (2010)](https://doi.org/10.1371/journal.pone.0008677), Table 4.
Errors vary with species and dive behaviour: Costa et al. found much
larger LC A and B errors for deep-diving elephant seals. Longitude
errors are typically larger than latitude errors, which a single SD
can’t represent. Per-class values from further studies are in
[location_error_sources.md, section
1](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md#1-argos-location-classes-least-squares-and-kalman).

``` r
lcSD <- c("3" = 314, "2" = 440, "1" = 840, "0" = 1750, "A" = 980, "B" = 1261) # Kalman filter column
myData <- myData[myData$lc != "Z", ]
myData$moveLocError <- unname(lcSD[as.character(myData$lc)])
```

#### 4. GPS

In order of preference:

1.  **Measure it with a stationary test of your own tags.** Leave the
    tags at a fixed point, in conditions as close to deployment as you
    can (Costa et al. (2010) used four tags for 24 hours), then take the
    SD of the projected fixes:

    ``` r
    library(sf)
    xy <- st_coordinates(st_transform(st_as_sf(testFixes, coords = c("lon", "lat"), crs = 4326), 32617))
    gpsSD <- sqrt((sd(xy[, "X"])^2 + sd(xy[, "Y"])^2) / 2)
    # heavy-tail check: compare with the 95th percentile radial distance / 2.45
    r <- sqrt((xy[, "X"] - mean(xy[, "X"]))^2 + (xy[, "Y"] - mean(xy[, "Y"]))^2)
    quantile(r, 0.95) / 2.45
    ```

    If the second number is much larger than `gpsSD`, the error has a
    heavy tail, so consider the larger value or filtering poor fixes.

2.  **Use published values for your tag type**, converted to an SD (see
    the conversion table below; more values are in
    [location_error_sources.md, section
    3](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md#3-gps)):

    - Fastloc GPS (marine animals): “when Fastloc-GPS locations were
      calculated using 4 GPS satellites, 50% of locations were within 36
      m and 95% within 724 m of the true position. These values improved
      to 18 and 70 m, respectively, when 6 satellites were used” ([Dujon
      et al., 2014](https://doi.org/10.1111/2041-210X.12286)). The
      typical scatter is an SD of about 15 to 30 m, but at 4 satellites
      the 95% figure implies about 300 m, so filter fixes with few
      satellites or use a larger SD. Costa et al. (2010) measured a
      stationary mean error of 36 m with 95% of fixes within 86 m, an SD
      of about 30 to 35 m.
    - Terrestrial GPS collars: “The 95% circular error probable (CEP)
      equalled 106.8 m for locations at all test sites, and varied
      substantially with canopy cover, terrain obstruction and signal
      quality categories, ranging from 14.3 m to 557.0 m” ([Lewis et
      al., 2007](https://doi.org/10.1111/j.1365-2664.2007.01286.x)),
      i.e. an SD of about 44 m overall (6 to 228 m). Two-dimensional
      fixes and fixes with a high position dilution of precision (PDOP)
      were worse.

3.  **Estimate a lower bound from HDOP**, if your fixes report the
    horizontal dilution of precision (HDOP): SD per axis ≈ UERE × HDOP /
    √2, where UERE (the user equivalent range error) for a
    single-frequency receiver is about 14.8 m at 95%, i.e. 7.6 m at 1 SD
    ([GPS Standard Positioning Service Performance Standard,
    2020](https://www.gps.gov/sites/default/files/2025-07/2020-SPS-performance-standard.pdf),
    Appendices A and B). For HDOP = 2 that gives about 11 m. Animal tags
    usually do worse than this.

**Active tracking** (following the animal by boat and logging the boat’s
GPS position): the boat’s GPS error is small. A dedicated marine
receiver with a fixed external antenna, powered throughout the track, is
typically specified at 3 m (95% of fixes) with WAAS satellite correction
and 10 m without it ([Furuno GP-39 Operator’s
Guide](https://www.furunousa.com/-/media/sites/furuno/document_library/documents/manuals/public_manuals/gp39_operators_guide.pdf)),
or “\< 1 meter, 88% typical” with WAAS ([Garmin GPS 24xd
specifications](https://static.garmin.com/pumac/GPS24xd_TechSpecs.pdf)).
Measured performance is better than these specifications: “high quality,
single-frequency GPS receivers attaining horizontal accuracy of ≤1.82 m
(5.97 ft.), 95% of the time” without correction
([GPS.gov](https://archive.gps.gov/systems/gps/performance/accuracy/)),
and 0.64 to 1.39 m (95%) with WAAS ([FAA WAAS Performance Analysis
Report 94,
2025](https://www.nstb.tc.faa.gov/reports/FAA_WAAS_PAN_Report_94_v1.0.pdf)),
though these are fixed monitoring stations. That is an SD of about 0.3
to 1.2 m per axis with WAAS, and about 0.7 to 4 m without. For
comparison, “GPS-enabled smartphones are typically accurate to within a
4.9 m (16 ft.) radius under open sky” (GPS.gov, same page; the statistic
isn’t stated). No published at-sea comparison of a boat receiver with a
phone was found. Either way, the error is dominated by the distance
between boat and animal. If you stayed within D metres of the animal for
about 95% of fixes, SD ≈ D / 2.45; adding the GPS error, √(SD_D² +
SD_GPS²), changes this little. Sources and their caveats:
[boat_gps_sources.md](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/boat_gps_sources.md).

#### 5. Passive acoustic telemetry

**Receiver detections or centres of activity.** No published standard
converts a detection range into an SD. Published Brownian bridge studies
have used, for example, 200 m as “a conservative estimate of potential
COA location error” ([Anderson et al.,
2021](https://doi.org/10.3389/fmars.2021.645142)), a median detection
range of 300 m ([Lubitz et al.,
2023](https://doi.org/10.3389/fmars.2023.1274275)), and the mean
distance from the receiver to reassigned detection locations, 216 ± 118
m ([Hardin et al., 2024](https://doi.org/10.1098/rsos.231152)). Most
passed a range directly, which by the definition above overestimates the
SD. Their stated reasoning is quoted in [location_error_sources.md,
section
4](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md#4-passive-acoustic-telemetry).
To convert detection range to location error distance:

- R95, the distance from the receiver within which 95% of its detections
  occur: SD ≈ R95 / 2.45. Treats the animal’s true position, when
  detected, as normally spread around the receiver.
- R, the maximum detection radius: SD ≈ R / 2. Treats the animal’s true
  position, when detected, as evenly spread over a disc of radius R
  around the receiver.
- R50, the distance within which half of the detections occur: SD ≈ R50
  / 1.18. Treats the animal’s true position, when detected, as normally
  spread around the receiver, as for R95.

R95 and R50 describe where detected tags were. They are not the
detection ranges a range test reports (the distance at which a given
share of transmissions is heard, e.g. D50 for 50%), because more of the
area around a receiver lies far from it than near it. To get R95 and R50
from a range test, weight the fitted detection curve by distance:

``` r
# rangeTest: one row per test transmission, with distance (m) and detected (0/1)
fit <- glm(detected ~ distance, family = binomial, data = rangeTest)
d <- seq(0, 2 * max(rangeTest$distance), length.out = 10000)
p <- predict(fit, data.frame(distance = d), type = "response") # check tail(p) is near 0
w <- p * d # P(detect | d) x circumference at d: share of detections from distance d
cdf <- cumsum(w) / sum(w)
R95 <- d[which(cdf >= 0.95)[1]]
R50 <- d[which(cdf >= 0.50)[1]]
c(R95 = R95, R50 = R50, ratio = R95 / R50)
```

This assumes animals are spread evenly around the receiver. In a
simulated range test with D50 = 300 m, this gave R50 = 231 m, so using
D50 in place of R50 overstated it by about 30%. The ratio R95 / R50
shows which shape fits: about 2.08 if positions are normally spread,
about 1.38 if evenly spread over a disc. Typical logistic detection
curves fall between the two (1.8 in the simulation), so R95 / 2.45 and
R50 / 1.18 give a plausible range for the SD.

Then state the conversion choice and above assumptions in your methods.
A detection-probability curve is not the same thing as a location-error
distribution.

Where 2.45, 2, and 1.18 come from:

1.  `move` assumes each position’s error is normal with SD σ,
    independently in x (east-west) and y (north-south).
2.  The straight-line distance from the true position to the recorded
    one is r = √(x² + y²). With equal σ on both axes, r follows a
    Rayleigh distribution, whose cumulative probability is P(r ≤ R) = 1
    − exp(−R² / 2σ²).
3.  Solving that for the radius R containing a fraction p of fixes gives
    R = σ × √(−2 ln(1 − p)).
    - p = 0.95: √(−2 ln 0.05) = √5.99 = 2.4477, so 95% of fixes lie
      within 2.45σ, and σ = R95 / 2.45.
    - p = 0.50: √(2 ln 2) = 1.1774, so half the fixes lie within 1.18σ,
      and σ = R50 / 1.18.
    - The 2 is different: for positions spread evenly over a disc of
      radius R, the variance along each axis is R² / 4, so σ = R / 2.

It’s 2.45 rather than the familiar 1.96 because 1.96 covers 95% along
one axis. A circle has to catch error in both axes at once, so it must
reach further out to hold 95% of fixes.

**Fine-scale positioning systems (e.g. the VEMCO/Innovasea Positioning
System, VPS).** Horizontal position error (HPE) is a unitless
sensitivity index, not metres. Calibrate it with fixed reference or sync
tags to get the measured error for each HPE bin ([Smith,
2013](https://oceans-research.com/?p=2486)). If the calibration gives
twice the distance root mean square error (2DRMS, 2 × √(σx² + σy²)), SD
≈ 2DRMS / 2.83.

#### Converting other error statistics to an SD

These divisors assume normally distributed errors, equal in both axes.
Real telemetry errors usually have heavier tails: most fixes are close
to the truth, but a few are much further off than a normal distribution
allows. For Fastloc GPS with 4 satellites, the median error of 36 m
implies an SD of about 31 m, which predicts 95% of fixes within about 76
m, but the measured figure was 724 m ([Dujon et al.,
2014](https://doi.org/10.1111/2041-210X.12286)). For Argos LC A, the
mean radial error was 31.5 km but the 68th percentile only 6.2 km,
because a few huge errors drag the mean up ([Costa et al.,
2010](https://doi.org/10.1371/journal.pone.0008677), Table 4). If you
have two statistics (e.g. a median and a 95th percentile), convert both
and compare.

| Statistic | Divide by |
|----|----|
| One-axis 95% confidence half-width (±) | 1.96 |
| One-axis 90% confidence half-width (±) | 1.645 |
| One-axis 68th percentile of absolute error | 1 |
| Radius containing 95% of fixes (R95, 95% circular error probable, CEP95) | 2.45 |
| Median radial error (circular error probable, CEP or CEP50) | 1.18 |
| Mean radial error | 1.25 |
| Distance root mean square (DRMS), √(σx² + σy²) | 1.41 |
| Twice the distance root mean square (2DRMS), 2 × √(σx² + σy²) | 2.83 |

A single SD can’t fit both the tight core and the outliers, and `move`
treats a fix far outside its SD as real movement, inflating the Brownian
motion variance and adding false excursions to the UD. So remove
outliers before running `movegroup()` (e.g. a speed filter such as
`argosfilter::sdafilter()`, dropping GPS fixes with few satellites or a
high HDOP, dropping Argos LC Z), or fit a state space model and use
route 1 (aniMotum combines a speed filter with a much larger error for
poorer location classes), and failing both, lean towards the larger SD.

### moveLocErrorCalc

moveLocError calculator for state space model locations with latlon
confidence intervals.

Converts per-location latitude and longitude confidence limits into the
standard deviation of the location error in metres, for
`movegroup(moveLocError)`. For each location it measures the mean
distance from the centre point (lon, lat) to the four limit points (lon,
lat975), (lon975, lat), (lon, lat025) and (lon025, lat), then divides by
the normal quantile matching `ci` (1.96 for the default 95% limits). See
route 1 under Location error above.

If you have positions possibly filtered by `argosfilter::sdafilter` and
with state space models applied using the `aniMotum` package (a process
you can follow thanks to scripts
[1](https://github.com/SimonDedman/SavingTheBlue/blob/main/R/06A_Filter_SPOT_data_argosfilter.R)
&
[2](https://github.com/SimonDedman/SavingTheBlue/blob/main/R/06B_CTCRW_SSM_SPOT_using_aniMotum.R)
by Vital Heim), this function converts those 95% confidence interval
latitude and longitude locations into a location error SD per position.

------------------------------------------------------------------------

## Installation

You can install the released version of movegroup from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("movegroup")
```

And the development version from [GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
remotes::install_github("SimonDedman/movegroup")
```

------------------------------------------------------------------------

## ToDo List

See GitHub issues section
<https://github.com/SimonDedman/movegroup/issues> Feel free to
contribute to this!
