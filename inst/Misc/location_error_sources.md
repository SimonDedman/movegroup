# Location-error sources for movegroup (SD in metres for move::brownian.bridge.dyn / dynBGB)

## About this document

This is the evidence base for the "Location error" section of the movegroup [README](https://github.com/SimonDedman/movegroup#location-error) and [vignette](https://cran.r-project.org/web/packages/movegroup/vignettes/Using-the-movegroup-package.html) (same section in both), which tells users how to choose `moveLocError`: the standard deviation (SD) of location error, in metres, that `movegroup()` passes to the `move` package. It was compiled on 2026-11-23 by a Claude (Anthropic) research agent at Simon Dedman's request, after Vital Heim found that `moveLocErrorCalc()` returned a 95% confidence interval half-width instead of an SD (see `NEWS.md` and `?moveLocErrorCalc`). "I" in the text below is that agent. The values the README uses (CLS one-sigma wording, Lowther et al. 2015 Table 1, Costa et al. 2010 Table 4, Boyd & Brightsmith 2013) were re-checked against the source documents before use. The companion note [boat_gps_sources.md](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/boat_gps_sources.md) covers boat GPS accuracy for active tracking.

How the sections map onto the README's Location error section:

- Conversion constants (below): "Converting other error statistics to an SD", and "Where 2.45, 2, and 1.18 come from".
- Section 1, Argos location classes: route 3, the location class SD table.
- Section 2, Argos Kalman filter error ellipses: route 2.
- Section 3, GPS: route 4.
- Section 4, passive acoustic telemetry: route 5.

Corrections and updates since compilation:

- Vincent et al. 2002 is confirmed via Crossref as Marine Mammal Science 18(1): 156-166 (doi:10.1111/j.1748-7692.2002.tb01025.x); the "18:301-322" in Jonsen et al.'s reference list is wrong. This resolves finding 3.
- Jonsen et al. 2020 is confirmed via Crossref as Movement Ecology 8: 31, doi:10.1186/s40462-020-00217-7.
- Boyd & Brightsmith 2013: the README quotes their Discussion, "The Argos error ellipse included the true position only 15–29% of the time for location codes 3, 2, 1, and A"; their Table 7 values for LC 3, 2 and 1 are in section 2.
- Dujon et al. 2014 was blocked here, so its GPS values below come from the abstract only; the author holds the full text.
- Teo et al. 2004 (Marine Ecology Progress Series 283: 81-98, doi:10.3354/meps283081), which the README cites for Argos errors possibly being smaller than stated, was found afterwards in the author's library and is not covered below.
- Finding 5 (CRAN help advising the receiver detection range for acoustic data) is fixed in the development version.
- The raw source text referred to below as fetched was a temporary working copy and was not kept.


Compiled 2026-11-23. Every quote below was read from a fetched source. Tags: MEASURED = number or wording read directly from the source; INFERRED = my arithmetic or interpretation (arithmetic shown). Source access failures are recorded as BLOCKED, never as absent. Statistics: SD = standard deviation, 68% = 68th percentile, 95% = 95th percentile, RMS = root mean square.

Conversion constants used (INFERRED, standard results for a zero-mean isotropic bivariate normal with per-axis SD sigma):
- Radial error median = 1.1774 sigma; radial 68th percentile = 1.5096 sigma; radial 95th percentile (R95, "CEP95") = 2.4477 sigma; radial RMS (DRMS) = sqrt(2) sigma = 1.4142 sigma.
- For ONE axis (e.g. a latitude component), the 68th percentile of |error| = 0.9945 sigma, so a 68th-percentile single-axis error is approximately 1 SD (heavy tails make a percentile-based SD smaller than a moment-based SD).
- 1-D 95% = 1.96 sigma.

Citations key (full citations at the foot of each section where first used):
- Boyd & Brightsmith 2013: Boyd JD, Brightsmith DJ (2013) Error properties of Argos satellite telemetry locations using least squares and Kalman filtering. PLoS ONE 8(5): e63051. doi:10.1371/journal.pone.0063051
- Costa et al. 2010: Costa DP, Robinson PW, Arnould JPY, Harrison A-L, Simmons SE, Hassrick JL, Hoskins AJ, Kirkman SP, Oosthuizen H, Villegas-Amtmann S, Crocker DE (2010) Accuracy of ARGOS locations of pinnipeds at-sea estimated using Fastloc GPS. PLoS ONE 5(1): e8677. doi:10.1371/journal.pone.0008677 (author list beyond the first eight read from the paper, not from Crossref; check before citing in full)
- Lowther et al. 2015: Lowther AD, Lydersen C, Fedak MA, Lovell P, Kovacs KM (2015) The Argos-CLS Kalman filter: error structures and state-space modelling relative to Fastloc GPS data. PLoS ONE 10(4): e0124754. doi:10.1371/journal.pone.0124754
- Jonsen et al. 2020: Jonsen ID, Patterson TA, Costa DP, Doherty PD, Godley BJ, Grecian WJ, Guinet C, Hoenner X, Kienle SS, Robinson PW, Votier SC, Whiting S, Witt MJ, Hindell MA, Harcourt RG, McMahon CR (2020) A continuous-time state-space model for rapid quality control of Argos locations from animal-borne tags. Movement Ecology 8: 31, doi:10.1186/s40462-020-00217-7 (confirmed via Crossref; the arXiv text, arXiv:2005.00401, was read).
- Argos User's Manual: CLS (2016) Argos User's Manual, last updated 15 June 2016. https://www.argos-system.org/wp-content/uploads/2023/01/CLS-Argos-System-User-Manual.pdf

---

## 1. Argos location classes (least-squares and Kalman)

### 1a. CLS/Argos official nominal accuracy

| LC | CLS nominal "estimated error" | Source statistic | 1 SD in metres (as CLS states it) | Tag |
|---|---|---|---|---|
| G (GPS) | < 100 m | not stated | not stated | MEASURED |
| 3 | < 250 m | "radius of error ... one standard deviation (sigma)" | < 250 | MEASURED (value), INFERRED (that it is per-axis; see caveat) |
| 2 | 250 m < e < 500 m | same | 250 to 500 | MEASURED |
| 1 | 500 m < e < 1500 m | same | 500 to 1500 | MEASURED |
| 0 | > 1500 m | same | > 1500 (no upper bound) | MEASURED |
| A | LS: no accuracy estimation; Kalman: unbounded accuracy estimation | none | none | MEASURED |
| B | LS: no accuracy estimation; Kalman: unbounded accuracy estimation | none | none | MEASURED |
| Z | Invalid location (Service Plus / Auxiliary Location Processing only) | none | none | MEASURED |

Verbatim quote (Argos User's Manual, section 3.4 "Location classes", PDF p. 13): "Regardless of the number of messages received during a satellite pass, an estimated error is calculated. For classification purposes, the error is assumed to be isotropic and hence characterized by a single number called the radius of error. It corresponds to one standard deviation (sigma) of the estimated location error. The location class is attributed based on the radius of error."

Same wording and the class bounds, CLS support page ("What is the accuracy of Doppler locations?"): "Class 3: better than 250 m radius / Class 2: better than 500 m radius / Class 1: better than 1500 m radius / Class 0: over 1500 m radius ... The error is assumed to be isotropic and hence characterized by a single number called the radius of error. It corresponds to one standard deviation (sigma) of the estimated location error." URL: https://www.argos-system.org/manual/3-location/34_location_classes.htm (301-redirects to https://www.argos-system.org/support/users/?tabs=categories&tab=13-location/34_location_classes.htm). Table text from the manual: "3 Argos < 250m ... 2 Argos 250m < < 500m ... 1 Argos 500m < < 1500m ... 0* Argos > 1500m ... A Argos No accuracy estimation / Unbounded accuracy estimation ... B ... Z Argos Invalid location".

Caveats (important for choosing the SD):
- CLS says a single "radius of error" equal to 1 sigma of an isotropic error. It does not say whether sigma is per axis or of the radial distance. Taken literally as one isotropic sigma it maps directly onto move's location.error; CLS bounds are therefore the NOMINAL (manufacturer) SD, tagged MEASURED for the wording.
- Several independent studies find the nominal values too small (see 1b). Costa et al. 2010: "our estimates of ARGOS error were significantly larger than those provided by ARGOS (approximately 300% greater for LC-3 and LC-2)". Boyd & Brightsmith 2013: "Under either error distribution assumption (normal or lognormal), the Argos given errors for LCs 1, 2, and 3 were smaller than either the empirically observed errors or the 68th estimated errors assuming lognormal distributions."
- Boyd & Brightsmith 2013 (Table 1 caption) labels the CLS values "1-dimensional accuracy ... Estimated error (68th percentile)" and write "assumed to include 68% of positions with that LC". That is Boyd's reading; the 2016 manual itself says one sigma. For a 1-D normal the two are within 1% of each other (0.9945 sigma), so the discrepancy is immaterial.
- Costa 2010 Table 4 (reproducing an older Argos statement) lists "ARGOS Theoretical, 68th percentile, 0.15/0.15 (LC-3), 0.35/0.35 (LC-2), 1.00/1.00 (LC-1) km (lat/long)". These differ from the current 250/500/1500 m. The older numbers are MEASURED as a quote, but the current manual governs.

URLs: manual PDF above; CLS support page above. Retrieved 2026-11-23.

### 1b. Empirical per-class errors against GPS truth

IMPORTANT: choose the row that matches your data type (least-squares vs Kalman filter) and species/behaviour; surfacing behaviour changes the error (Costa 2010: elephant seal A/B errors much larger than sea lion).

#### Lowther et al. 2015 (Kalman-filtered Argos vs Fastloc GPS, ringed and bearded seals, Svalbard; n = 26 to 3952 per class)
Table 1, "Combined", 68th percentile of error (km), latitude and longitude components given separately. The paper says "we present the overall 68th and 95th percentile values of error (km) as well as those for latitude and longitude for each LC" (MEASURED). That the component values are 68th percentiles of absolute component error is INFERRED from that sentence and the table layout (the text does not define sign handling).

| LC | N | 68th pct distance (km) | 68th pct latitude (km) | 68th pct longitude (km) | Isotropic SD = sqrt((lat^2+lon^2)/2) (m) | Tag |
|---|---|---|---|---|---|---|
| 3 | 26 | 0.57 | 0.26 | 0.36 | sqrt((0.0676+0.1296)/2) = 0.314 km = 314 | MEASURED inputs; INFERRED SD |
| 2 | 66 | 0.74 | 0.45 | 0.43 | sqrt((0.2025+0.1849)/2) = 0.440 km = 440 | same |
| 1 | 68 | 1.32 | 1.00 | 0.64 | sqrt((1.0000+0.4096)/2) = 0.840 km = 840 | same |
| 0 | 51 | 2.42 | 1.88 | 1.61 | sqrt((3.5344+2.5921)/2) = 1.750 km = 1750 | same |
| A | 396 | 1.51 | 1.01 | 0.95 | sqrt((1.0201+0.9025)/2) = 0.980 km = 980 | same |
| B | 3952 | 2.02 | 1.30 | 1.22 | sqrt((1.69+1.4884)/2) = 1.261 km = 1261 | same |

Per-axis 95th percentiles (latitude/longitude, km) are also in the table: LC3 0.82/0.91, LC2 1.31/0.89, LC1 2.10/1.48, LC0 3.73/3.07, A 2.82/3.71, B 3.96/3.66 (MEASURED). Fitted t-distribution "Theta" (scale) and DF per axis are in the table (e.g. LC3 lat theta 0.18, lon theta 0.17; LC B lat 0.95, lon 0.90).

Verbatim quotes: "The errors associated with the highest quality LCs (3,2 and 1) have a 68th percentile error described by Argos as ranging from 0.25 to 1.5 km while the remaining LCs (0, A, B and Z) have no estimated errors." Table note: "Values in parentheses in the combined 68th percentile estimates represent data derived from Least Squares processed Argos telemetry data taken from [9] and [12]". The authors' summary: "the 68th percentile of errors from high-quality LCs (3,2 and 1) SRUKF-derived locations are comparable to those from similar studies using LS [9,10,12]. However there was a dramatic increase in the accuracy of lower-quality LCs (0,A and B)".

URL: https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0124754&type=printable (PDF fetched). Table 1 is on p. 7.

#### Costa et al. 2010 (least-squares Argos vs Fastloc GPS, 5 pinniped species, 2006-2008; matched within 5 min, interpolated GPS truth)
Table 4 row "This study, on animals, at sea, 68th percentile Lat/long" (km): LC3 0.225/0.340; LC2 0.468/0.729; LC1 0.574/0.879; LC0 1.795/2.855; A 2.788/4.373; B 4.642/8.253 (MEASURED; header says "If two values are present in a cell, this indicates 'latitude/longitude'"). Same table, 68th percentile radial distance: 0.486, 1.011, 1.201, 4.182, 6.185, 10.276 km; mean radial: 0.487, 0.939, 1.110, 4.342, 31.512, 36.077 km.

Isotropic SD from the lat/long 68th percentiles (INFERRED; sqrt((lat^2+lon^2)/2)):

| LC | arithmetic | SD (m) |
|---|---|---|
| 3 | sqrt((0.0506+0.1156)/2) = 0.288 km | 288 |
| 2 | sqrt((0.2190+0.5314)/2) = 0.613 km | 613 |
| 1 | sqrt((0.3295+0.7726)/2) = 0.742 km | 742 |
| 0 | sqrt((3.222+8.151)/2) = 2.385 km | 2385 |
| A | sqrt((7.773+19.12)/2) = 3.667 km | 3667 |
| B | sqrt((21.55+68.11)/2) = 6.696 km | 6696 |

Table 2 (lognormal fit to radial error distance, km; "m" and "s" are lognormal location and scale on the log scale): LC3 n = 33, m 21.198 (typographical in the PDF text; the plain-text extraction reads "21.198", likely 1.198 with a footnote artefact, so DO NOT USE), LC2 n = 107 m 1.026 s 0.693; LC1 n = 251 m 1.199 s 0.712; LC0 n = 167 m 1.381 s 0.521; A n = 192 m 1.622? (extraction shows 1.622 s 0.506); B n = 336 m 1.623 s 0.612. These parameters are unreliable as transcribed (the paper's own units for m are unclear), so I do not recommend using them without reading the PDF table image.

Note: species-specific variation was large (Costa Table 1, mean radial error km, LC3/2/1/0/A/B): Cape fur seal 1.38/1.08/1.13/3.03/6.58/6.98; California sea lion 0.60/0.95/1.05/3.87/4.41/7.67; Galapagos sea lion 0.26/0.94/1.04/4.34/5.22/20.50; northern elephant seal -/0.91/3.04/3.99/101.17/49.23. SDs in that table have a mixed "6" prefix artefact in the extraction (e.g. "61.62") and are not reliable as transcribed.

Verbatim quote: "We found larger than expected errors for the three LCs (3, 2, and 1) for which error estimates are provided by ARGOS". Method sentence: "We then calculated several error statistics from each ARGOS-GPS pair: great-circle distance, bearing, longitude component of error, and latitude component of error."

URL: https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0008677&type=printable (PDF fetched; Table 4 on p. 7, Table 1 on p. 3).

#### Vincent et al. 2002 and Hays et al. 2001: SECONDARY ONLY (originals BLOCKED)
Vincent C, McConnell BJ, Ridoux V, Fedak MA (2002) Assessment of Argos location accuracy from satellite tags deployed on captive gray seals. Marine Mammal Science 18(1): 156-166 (page range confirmed via Crossref; a Jonsen et al. 2020 reference list wrongly prints "18:301-322"; the DOI is 10.1111/j.1748-7692.2002.tb01025.x). Original BLOCKED (Wiley, Cloudflare 403 on doi.org and onlinelibrary.wiley.com).

As reproduced in Costa et al. 2010, Table 4 (so a secondary quote, MEASURED as a quote of Costa): "Vincent et al. 2002 | on animals, study pool | 68th percentile Lat/long | 0.157/0.295 | 0.259/0.485 | 0.494/1.021 | 2.271/3.308 | 0.762/1.244 | 4.596/7.214" (km; LC 3, 2, 1, 0, A, B). Isotropic SD (INFERRED, sqrt((lat^2+lon^2)/2)): LC3 236 m, LC2 389 m, LC1 802 m, LC0 2837 m, A 1032 m, B 6048 m.
Hays et al. 2001 (Hays GC, Akesson S, Godley BJ, Luschi P, Santidrian P, The implications of location accuracy for the interpretation of satellite-tracking data, Animal Behaviour 61: 1035-1040; citation from memory, DOI not fetched), as reproduced in Costa Table 4: "Hays et al. 2001 | stationary test on land | Mean Lat/long | 0.12/0.32 | 0.28/0.62 | 1.03/1.62 | 4.29/15.02 | 1.39/0.81 | 5.23/7.79" (km). These are MEAN absolute errors (not SD, not 68th percentile). For a normal single-axis error, mean |e| = 0.798 sigma, so sigma = mean/0.798 (INFERRED): LC3 lat 150 m, lon 401 m; LC2 351/777 m; LC1 1291/2030 m (original not read; treat as indicative).
Douglas et al. 2012 (Moderating Argos location errors in animal tracking data, Methods Ecol Evol 3: 999-1007, doi:10.1111/j.2041-210X.2012.00245.x): full text BLOCKED (Wiley). Abstract only, via Crossref (publisher-deposited abstract, MEASURED): "The 95th error percentiles for unfiltered Argos locations 0, A, B and Z were within 35.8, 59.6, 163.2 and 220.2 km of the true location, respectively ... Standard-quality animal tracking locations (Argos classes 3, 2 and 1) have larger errors than those reported in Argos manuals." These are 95th percentiles of radial error on waterfowl and condors; not usable as SDs without the full distribution.

#### Boyd & Brightsmith 2013 (stationary transmitters, Peru; radial 1-D error, both processing methods)
This study reports RADIAL error (distance), not per-axis components, in Tables 4 and 5, plus an E-W and N-S 68% ellipse in Table 8 (km, "82nd percentile" of each axis by method 5). Table 4 (normal assumption; mean, SD of radial error in metres): LS: LC3 n 94 mean 482 SD 493; LC2 n 91 mean 694 SD 515; LC1 n 78 mean 1881 SD 2192; LC0 n 44 mean 4941 SD 3472; A n 169 mean 1836 SD 2474; B n 173 mean 47672 SD 390181. KF: LC3 n 131 mean 507 SD 413; LC2 n 68 mean 1088 SD 1200; LC1 n 78 mean 1932 SD 1532; LC0 n 41 mean 4833 SD 3789; A n 178 mean 1827 SD 2329; B n 340 mean 14457 SD 56783. Table 5 (lognormal; geometric mean m*, multiplicative SD s*, 68th percentile): LS LC3 367 m, 2.15, 514 m; LC2 509 m, 2.37, 762 m; LC1 1250 m, 2.50, 1920 m; KF LC3 373 m, 2.32, 553 m; LC2 712 m, 2.64, 1121 m; LC1 1424 m, 2.26, 2086 m (first rows only; table continues in the source). Table 8 empirical 68% accuracy ellipse, method 5 (82nd percentile of longitude and latitude errors, km): LS LC3 0.606/0.267, LC2 1.071/0.444, LC1 2.631/1.182, A 2.703/1.223; KF LC3 0.786/0.297, LC2 1.423/0.686, LC1 2.867/1.131, A 2.507/1.119.

Conversion of Boyd's radial values to a per-axis SD (INFERRED): a radial error with mean R-bar from a zero-mean isotropic normal has R-bar = 1.2533 sigma, so sigma = R-bar / 1.2533; e.g. LS LC3 482 / 1.2533 = 385 m; KF LC3 507 / 1.2533 = 405 m. Because the errors are lognormal (heavy-tailed, and Boyd stresses E-W errors 2 to 3 times N-S: Table 6 longitude/latitude ratio 2.28 LS and 1.97 KF overall), treat as a rough scale only. Their 82nd-percentile axis values (Table 8) are not SDs.

Verbatim quotes: "In brief, 'good' positions (location codes 3, 2, 1, A) are accurate to about 2 km, while 0 and B locations are accurate to about 5-10 km." "Longitude errors are larger than latitude errors by a factor of 2 to 3, supporting the use of elliptical error ellipses." "We also find that KF processing does not significantly increase location accuracy."

URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC3656847/ (fetched before PMC began returning a reCAPTCHA; see coverage).

### 1c. Default per-LC values in analysis packages

#### aniMotum (CRAN aniMotum 1.3-0 / GitHub ianjonsen/aniMotum main, commit cfe0b67 dated 2026-11-03; DESCRIPTION "Version: 1.3-0")
Function `emf()` in `R/utils.R` (the CRAN-documented function `emf` is in man/emf.Rd). Code, verbatim:

```r
emf <- function(gps = 0.1,
                emf.x = c(1, 1.54, 3.72, 13.51, 23.9, 44.22),
                emf.y = c(1, 1.29, 2.55, 14.99, 22.0, 32.53)
) {
  ...
  data.frame(
    emf.x = c(gps[1], emf.x, emf.x[6]),
    emf.y = c(gps[2], emf.y, emf.y[6]),
    lc = as.character(c("G", "3", "2", "1", "0", "A", "B", "Z"))
  )
}
```
Documentation: "@param emf.x error multiplication factors for Argos longitude classes 3, 2, 1, 0, A, B (Z assumed equal to B)"; "Default assumption is that GPS locations are 10x more accurate than Argos lc 3 in both x and y directions."

So the defaults are DIMENSIONLESS MULTIPLIERS, not metres:

| LC | emf.x (longitude) | emf.y (latitude) |
|---|---|---|
| G (GPS) | 0.1 | 0.1 |
| 3 | 1 | 1 |
| 2 | 1.54 | 1.29 |
| 1 | 3.72 | 2.55 |
| 0 | 13.51 | 14.99 |
| A | 23.9 | 22.0 |
| B | 44.22 | 32.53 |
| Z | 44.22 (= B) | 32.53 (= B) |

In the TMB observation model (`src/TMB/sub/crw.hpp`, MEASURED): `Type s = tau(0) * K(i,0); Type q = tau(1) * K(i,1); cov_obs(0,0) = s * s; cov_obs(1,1) = q * q;` with `DATA_MATRIX(K); // error weighting factors for LS obs model` and `PARAMETER_VECTOR(l_tau); // error dispersion for LS obs model (log scale)`. Therefore the SD in x for an observation of class c is tau_x * emf.x[c], where tau_x is ESTIMATED from the data (not given), in projected km (Mercator, `+units=km`; `pf_sf_project.R`: "Converting projection units from m to km for efficient optimization"). Absolute SDs in metres are therefore NOT recoverable from the defaults alone.

Provenance of the multipliers (Jonsen et al. 2020, Methods, "Argos Least-Squares data", MEASURED): "We use the class information, along with independent estimates of their associated standard errors from Argos transmitters deployed on seals held captive at a known location [9], to construct the following variance-covariance matrix ... the error weighting factors are the standard error ratios between the best quality class, 3, and each other class (2, 1, 0, A, B, Z)." Reference [9] in the paper is Vincent et al. (2002) (the arXiv reference list prints "9. Vincent C, McConnell BJ, Fedak MA, Ridoux V. Assessment of ARGOS location accuracy from satellite tags deployed on captive grey seals. Marine Mammal Science. 2002;18:301-322."). The code comments carry no further provenance, so INFERRED: emf values are Vincent-derived SE ratios to LC3, longitude and latitude separately. For comparison, ratios of the Costa-reproduced Vincent 68th percentiles (section 1b) to LC3 are lat 1.65/3.15/14.5/4.85/29.3 and lon 1.64/3.46/11.2/4.22/24.5 for LC 2/1/0/A/B, i.e. similar in magnitude but not identical, so the emf values were evidently computed from different statistics.

Kalman-filter data in aniMotum (crw.hpp, MEASURED): `double z = sqrt(2.); ... Type M2 = (M(i) / z) * (M(i) / z); Type m2 = (m(i) * psi / z) * (m(i) * psi / z); cov_obs(0,0) = (M2 * s2c + m2 * c2c); cov_obs(1,1) = (M2 * c2c + m2 * s2c); cov_obs(0,1) = (h * (M(i) * M(i) - (m(i) * psi * m(i) * psi))) * cos(c(i)) * sin(c(i));` with `h = 0.5`. M = semi-major, m = semi-minor, c = orientation, psi = an estimated rescaling of the semi-minor axis. Details in section 2.

URLs: https://raw.githubusercontent.com/ianjonsen/aniMotum/main/R/utils.R ; https://raw.githubusercontent.com/ianjonsen/aniMotum/main/src/TMB/sub/crw.hpp ; https://raw.githubusercontent.com/ianjonsen/aniMotum/main/man/emf.Rd ; https://raw.githubusercontent.com/ianjonsen/aniMotum/main/R/pf_sf_project.R . Retrieved 2026-11-23. Note: `emf()` is in `R/utils.R`, not its own file (`R/emf.R` returns 404).

#### crawl (NMML/crawl, DESCRIPTION Version 2.3.1, Date 2026-02-25, commit 1bd8346)
`argosDiag2Cov(Major, Minor, Orientation)`, `R/argosDiag2Cov.R`. Verbatim:

```r
theta = pi*(theta/180)
k=sqrt(2)
v1 = (a/k)^2*sin(theta)^2 + (b/k)^2*cos(theta)^2
v2 = (a/k)^2*cos(theta)^2 + (b/k)^2*sin(theta)^2
c12 = ((a^2 - b^2)/k^2)*cos(theta)*sin(theta)
rho = c12/(sqrt(v1)*sqrt(v2))
...
return(data.frame(ln.sd.x=log(sqrt(v1)), ln.sd.y=log(sqrt(v2)), error.corr=rho, diag.check=check))
```
Docs: "Using this function the user can transform the Argos diagnostic data for location error into a form usable as a covariance matrix to approximate the location error with a bivariate Gaussian distribution"; "@param Orientation A vector containing the angle orientation of the Major axis from North". There are no per-LC defaults in crawl; crawl takes the LS classes as user-supplied. crawl's output is the log of the SD (x and y) in the same units as Major/Minor (so metres if the CLS metre columns are passed; crawl users usually project to km or m consistently).

URL: https://raw.githubusercontent.com/NMML/crawl/master/R/argosDiag2Cov.R ; DESCRIPTION at the same path root. Retrieved 2026-11-23.

### Recommended per-LC SD table (for users WITHOUT a state-space model)

Pick by data type. Single isotropic SD per location because move takes one SD; the column "isotropic RMS of axis SDs" is sqrt((lat^2+lon^2)/2). All INFERRED conversions from MEASURED tables; label them "empirical, 68th-percentile-component approximation of 1 SD".

| LC | CLS nominal 1 sigma (m) | Kalman filter, Lowther 2015 (m) | Least squares, Costa 2010 (m) |
|---|---|---|---|
| 3 | < 250 | 314 | 288 |
| 2 | 250 to 500 | 440 | 613 |
| 1 | 500 to 1500 | 840 | 742 |
| 0 | > 1500 | 1750 | 2385 |
| A | none | 980 | 3667 |
| B | none | 1261 | 6696 |
| Z | none | none (no data) | none |

Rough guidance (INFERRED): for KF data use Lowther column (class A and B in KF data are far better than LS data); for LS data use Costa, but species with long dives (elephant seals) have larger errors, so inflate A and B (Costa Table 1). CLS nominal values are lower bounds in practice. If Kalman ellipses are available use section 2 instead.

---

## 2. Argos Kalman error ellipses (semi-major, semi-minor, orientation)

### What the statistic is
CLS manual (3.2.4 "Error estimation", PDF p. 11-12), MEASURED: "Due to the satellite's polar orbit, the Argos position error is better represented by an ellipse rather than by a circle. For those users who wish to use it, CLS provides the following values corresponding to the ellipse of error for all locations: Error radius / Length of the semi-major axis / Length of the semi-minor axis / Ellipse orientation (expressed as an angle with the North, going towards to the East) / GDOP". Units table: "Error radius Meters; Semi-major axis Meters; Semi-minor axis Meters; Ellipse orientation Degrees (from North when heading East); GDOP m/Hz". "Users can employ this description of the location error for example to assimilate positions into an animal movement model." The manual does NOT state the probability content (1 sigma, 39%, 68%, 95%) of the ellipse axes. That is a gap in the primary source; the 1-SD statement in the manual applies only to the isotropic "radius of error" (section 1a).

Error radius definition (Boyd & Brightsmith 2013, Methods, MEASURED): "the error radius R (the square root of the product of semimajor and semiminor axes of the error ellipse)" i.e. R = sqrt(a b).

Convention in the analysis literature (MEASURED code and text, INFERRED meaning): crawl (`k=sqrt(2)`; variance along an axis = (axis/sqrt 2)^2) and aniMotum (`z = sqrt(2.)`; `M2 = (M(i)/z)*(M(i)/z)`) both take the SD along each ellipse axis as axis length / sqrt(2). Jonsen et al. 2020 Eqs 5-8 (arXiv text, MEASURED): "Building on McClintock et al. [14], the error variance-covariance matrix is: tau_x^2 = (M_i / sqrt2)^2 sin^2 c_i + (m_i psi / sqrt2)^2 cos^2 c_i ... where M_i is the ellipse semi-major axis length of the i-th observation, m_i is the semi-minor axis length and c_i is the semi-major axis orientation [11, 14]" with refs [11] Lopez et al. 2014 IEEE TGRS 52:4744 and [14] McClintock et al. 2015 MEE 6:266-277 ("Modelling animal movement using the Argos satellite telemetry location error ellipse"). McClintock et al. 2015 itself is BLOCKED (Wiley 403, also on `doi.org` and the Semantic Scholar pdfdirect link); Lopez 2014 is paywalled (not attempted). Reading: the sqrt(2) factor says the Argos axis lengths are on a scale where axis = sqrt(2) times the per-axis SD (a Mahalanobis radius of sqrt 2, enclosing 1 - exp(-1) = 63.2% of a bivariate normal; INFERRED arithmetic, not stated in any fetched source). The factor is NOT verbatim documented in the CLS manual.

Empirical check (Boyd & Brightsmith 2013, Table 7, MEASURED): the true location lay within the Argos error ellipse only 25% (LS LC3), 24% (LC2), 22% (LC1) and 15%/19%/24% (KF LC3/2/1); within a circle of radius equal to the semi-major axis, 46% to 86% (LS) and 38% to 93% (KF). Verbatim: "we show the Argos error ellipses generally contain <25% of the true locations and therefore do not adequately describe the true location errors." Jonsen et al. 2020: "Argos error ellipses under-represent the true location uncertainty" and "ellipses appear to be so commonly biased low in the semi-minor axis direction" (MEASURED from the arXiv text; hence their psi rescaling). Conclusion (INFERRED): ellipses are internally consistent as relative precision but biased small, so move's single SD should be chosen conservatively.

### Reducing an ellipse to a single isotropic SD for move (INFERRED; show arithmetic)
Let a = semi-major, b = semi-minor, both in metres (CLS columns). Following the crawl/aniMotum convention, the SDs along the ellipse axes are sigma_a = a/sqrt2 and sigma_b = b/sqrt2.

| Option | Formula | Example a = 1000, b = 300 | Comment |
|---|---|---|---|
| Conservative (major axis) | a / sqrt 2 | 1000/1.4142 = 707 m | Matches Boyd's finding that a circle of radius = semi-major axis captured the true location 38% to 93% of the time |
| RMS of axis SDs (preserves total variance, trace/2) | sqrt((a^2+b^2)/2) / sqrt 2 = sqrt((a^2+b^2)/4) | sqrt((10^6+9x10^4)/4) = 522 m | Best single-SD match to a covariance matrix: per-axis variance averaged over any rotation |
| Geometric mean (equal area; CLS "error radius" R = sqrt(ab), then /sqrt 2) | sqrt(ab)/sqrt 2 | sqrt(300000)/1.4142 = 387 m | Smallest; underestimates elongated ellipses |
| Mean of axes (no sqrt 2) | (a+b)/2 | 650 m | Used only if a user treats the axes as already 1 SD |

Recommendation: use the RMS-of-axes option, sqrt((a^2+b^2)/2)/sqrt 2, and scale up (psi in aniMotum is an estimated factor; no fixed value in a fetched source) if tracks look over-smoothed. The three options differ by at most about 2x for a 3:1 ellipse. The alternative sqrt((a^2+b^2)/2) is the RMS axis length; it equals the SD only if the axes are already 1 SD (i.e. omit the /sqrt 2). That would be 735 m for the example, versus 522 m with the crawl/aniMotum /sqrt 2 convention. State which one you choose.

Alternative that avoids the unspecified ellipse convention: use per-location SD from the CLS "error radius" column (1 sigma, section 1a) but note it is also biased small (Boyd: only 14 to 55% of true KF locations within the error radius).

---

## 3. GPS

### 3a. Fastloc GPS error versus number of satellites
- Dujon, Lindstrom & Hays 2014, Methods Ecol Evol 5: 1162-1169, doi:10.1111/2041-210X.12286. Full text BLOCKED (Wiley). Publisher abstract via Crossref (MEASURED): "We assessed the accuracy of Fastloc-GPS locations using fixed trials of tags in which >45 000 locations were obtained ... The accuracy of Fastloc-GPS locations varied as a function of the number of GPS satellites used in the location calculation. For example, when Fastloc-GPS locations were calculated using 4 GPS satellites, 50% of locations were within 36 m and 95% within 724 m of the true position. These values improved to 18 and 70 m, respectively, when 6 satellites were used." Statistic: radial error median (50%) and 95th percentile. Conversion to a normal-theory SD (INFERRED): sigma = median/1.1774 or R95/2.4477. 4 satellites: 36/1.1774 = 31 m (from median) but 724/2.4477 = 296 m (from R95). 6 satellites: 18/1.1774 = 15 m but 70/2.4477 = 29 m. The two disagree by up to 10x for 4 satellites, so the error is heavy-tailed, not normal; a central-scatter SD (about 15 to 30 m) understates the tail. Suggested single SD for movegroup: about 30 m (4 satellites) to 15 m (6 satellites) for the core scatter, but state that tails are heavier; or use 95%/2.4477 for a conservative value (about 296 m and 29 m). URL: https://doi.org/10.1111/2041-210X.12286 (abstract via https://api.crossref.org/works/10.1111/2041-210x.12286).
- Costa et al. 2010 stationary Fastloc test (MEASURED): "The GPS positions obtained from the 4 tags used in the stationary test had a mean error of 35.69 m with 95% of GPS positions falling within 86 m of the mean geographic location of all positions (Fig. 2)." (N = 257, 24 h at Long Marine Lab.) Conversion (INFERRED): R95 86 m / 2.4477 = 35 m, in good agreement with the mean error 35.69 m x (1/1.2533) = 28 m; so about 28 to 35 m per axis. Same URL as section 1b.
- Hardin et al. 2024 (Hardin EE, Cullen JA, Fuentes MMPB, Comparing acoustic and satellite telemetry: an analysis quantifying the space use of Chelonia mydas in Bimini, Bahamas, R. Soc. Open Sci. 11: 231152; read via Europe PMC XML, PMC10776224), MEASURED but secondary: "With average location errors of less than 40 m in stationary tests, it can provide a higher spatial resolution than typical acoustic telemetry [30, 33-35]."
- Hazel 2009 (J Exp Mar Biol Ecol), Bryant 2007 (thesis), Witt et al. 2010 (Animal Behaviour 80: 571-581, doi:10.1016/j.anbehav.2010.05.022): NOT FETCHED. Witt and Hazel are on Elsevier ScienceDirect (403 to automated requests); Crossref holds no abstract for Witt; Bryant not located. Costa 2010 Table 4 lists Hazel 2009 "on animals, at sea, 68th percentile" radial 0.482, 0.785, 1.430, 5.179, 8.072, 11.484 km (LC 3, 2, 1, 0, A, B) (secondary; MEASURED as a quote of Costa).

### 3b. Collar / terrestrial GPS error versus HDOP, PDOP, fix type
- Lewis et al. 2007 (Lewis JS, Rachlow JL, Garton EO, Vierling LA, Effects of habitat on GPS collar performance: using data screening to reduce location error, J Appl Ecol 44: 663-671, doi:10.1111/j.1365-2664.2007.01286.x). Full text BLOCKED (Wiley). Abstract via Crossref (MEASURED): "The 95% circular error probable (CEP) equalled 106.8 m for locations at all test sites, and varied substantially with canopy cover, terrain obstruction and signal quality categories, ranging from 14.3 m to 557.0 m. Location errors for two-dimensional (2-D) fixes were more variable at higher PDOP values and were significantly larger compared with 3-D fixes." Conversion (INFERRED): CEP95 here is the radius containing 95%, so sigma = R95/2.4477: overall 106.8/2.4477 = 44 m; range 14.3 to 557 m gives 5.8 to 228 m. Screening 2-D fixes and high-PDOP fixes is what reduces large errors.
- Frair et al. 2010 (Phil Trans R Soc B 365: 2187-2200, doi:10.1098/rstb.2010.0084; citation from the Europe PMC record, which gave the PMC id PMC2894963): all routes BLOCKED (PMC reCAPTCHA, royalsocietypublishing.org 403, scholarworks.umt.edu 403, Europe PMC full-text 500/503). No values recorded.
- A fetched practical formula (incidental, not a peer-reviewed standard): Bennett & Stahr 2014 (University of Washington School of Oceanography, "GPS positional accuracy of Seagliders", August 2014): "Our standard formula for computing expected error in meters from HDOP was 3.04*hdop + 3.57 meters." The same note reports that "the actual error is often significantly larger than the expected 10 meters based on HDOP <= 2" and "the data does not show the expected correlation between HDOP values and actual position error" (MEASURED; Garmin 15H-W/15xH-W units). URL: https://digital.lib.washington.edu/researchworks/bitstreams/89c5048e-c06c-4d2e-ba05-3c79ebd018b1/download . Treat as a cautionary example, not a recommendation.
- Kraft et al. 2023 (Kraft S, Gandra M, Lennox RJ, Mourier J, Winkler AC, Abecasis D, Residency and space use estimation methods based on passive acoustic telemetry data, Mov Ecol 11: 12; Europe PMC XML PMC9976422), MEASURED: "Filtering can be done using the HDOP, commonly defined as being proportional to a location error's standard deviation, with higher HDOP values indicating greater variance". That is a general statement in the VPS context.

### 3c. Computing nominal error yourself
(i) Stationary test (MEASURED approach in Costa 2010 and Dujon 2014, formula INFERRED): leave the tag at a fixed point with open sky for 24 h or more (Costa used 24 h with 4 tags, N = 257 fixes; Dujon >45 000 fixes from fixed trials); project to a metric CRS (UTM); compute the SD of easting and of northing about the mean (or about the surveyed true point if known; the second includes bias); use sd_E and sd_N separately, or sqrt((sd_E^2+sd_N^2)/2) as an isotropic SD. Report also the 95th percentile of radial distance and check heavy tails: if R95/2.4477 differs strongly from the SD, note it (Dujon: 296 m versus 31 m at 4 satellites).
(ii) UERE x HDOP (GPS SPS Performance Standard, 5th Edition, April 2020, MEASURED): "The basic equation for PVT accuracy in GPS is: Accuracy = UERE x DOP (B-1)" and "UHNE = UERE x HDOP (B-2) ... UHNE = User Horizontal Navigation Error (RMS)". Note 2 under B.2.3.1: "Equations B-1 through B-7 are all formulated using RMS statistics ... UERE values ... expressed as 95% statistics can be converted to RMS statistics ... by dividing them by a factor of 1.96 assuming that the errors are zero mean and normally distributed." Section B.2.4 defines "EHE = Estimated Horizontal Error (2-D, RMS, meters)". Illustrative UERE budgets (Table A.4-1, dual-frequency receiver, zero age of data) give "95% System UERE (SPS) 8.0" m, and A.4-2 (single-frequency L1 C/A) gives "14.8" m at maximum age of data in normal operations, with the table note "All statistical values are expressed at the 95% probability level". Per-axis SD recipe (INFERRED arithmetic): UERE_1sigma = UERE_95 / 1.96 (8.0/1.96 = 4.1 m dual-frequency; 14.8/1.96 = 7.6 m single-frequency); UHNE = UERE_1sigma x HDOP is a 2-D RMS (DRMS = sqrt(sigma_E^2+sigma_N^2)), so per-axis SD = UHNE / sqrt 2 = UERE_1sigma x HDOP / sqrt 2. Example: single-frequency, HDOP = 2: 7.6 x 2 / 1.4142 = 10.7 m per axis. The standard says (Section B.3.2.8) "R95 = UHNE x 2.0" as its conversion factor (and 1.73 in worst-case DOP examples), so R95 = 2 x DRMS. Real-world UERE for animal tags is worse than the budget (SPS PS says the user segment contributions are "for illustration only, actual SPS receiver performance varies significantly"), and Bennett & Stahr (above) found HDOP did not track the real error. Use it as a lower bound; prefer a stationary test. URL: https://www.gps.gov/sites/default/files/2025-07/2020-SPS-performance-standard.pdf . Retrieved 2026-11-23. The performance-standard URL I guessed first (`/technical/ps/2020-SPS-performance-standard.pdf`) returned 404; the working one is above.

### 3d. Handheld and smartphone accuracy (GPS.gov)
GPS.gov "GPS Accuracy" page (archived copy), MEASURED: "GPS-enabled smartphones are typically accurate to within a 4.9 m (16 ft.) radius under open sky (view source at ION.org). However, their accuracy worsens near buildings, bridges, and trees. High-end users boost GPS accuracy with dual-frequency receivers and/or augmentation systems ... Recent FAA data shows their high quality, single-frequency GPS receivers attaining horizontal accuracy of <=1.82 m (5.97 ft.), 95% of the time." The 4.9 m statement does not itself give a probability level on that page (the page's other figures are 95%; the ION source is linked but not fetched). Treating 4.9 m as a 95% radius (INFERRED, label as an assumption): sigma = 4.9/2.4477 = 2.0 m per axis (normal theory) or DRMS = 4.9/2.0 = 2.45 m, per-axis 1.73 m using the SPS PS factor 2.0. FAA high-quality receiver: 1.82/2.4477 = 0.74 m. The government commitment (same page) is a signal-in-space URE of "<= 2.0 m (6.6 ft.), with 95% probability" and the page warns "URE is not user accuracy". The SPS PS also states (Table 3.8-3, MEASURED) "<= 8 m 95% Horizontal Error" for global average position accuracy under representative user conditions, i.e. sigma about 8/2.4477 = 3.3 m per axis (INFERRED) as the official benchmark. Handheld/smartphone values in the open are therefore 2 to 3 m per axis; under canopy or near buildings expect several times larger (Lewis 2007: 95% CEP range 14.3 to 557 m for collars).
URL: https://archive.gps.gov/systems/gps/performance/accuracy/ (the live www.gps.gov/systems/gps/performance/accuracy/ path returned 404 on 2026-11-23). Retrieved 2026-11-23.

---

## 4. Passive acoustic telemetry

### 4a. Location error values used in dBBMM papers on receiver-detection data (no standard; four stated choices found)
| Paper | Value used | Statement / reasoning (verbatim) | Tag |
|---|---|---|---|
| Hardin et al. 2024 (Hardin EE, Cullen JA, Fuentes MMPB, R. Soc. Open Sci. 11: 231152), green turtles, Bimini; dBBMM in `move` | per-COA mean distance from receiver to reassigned detection locations; mean 216 +/- 118 m (mean 50% detection range about 266 m) | "Location errors for the acoustic telemetry data (COAs) were estimated to be the mean distance from the receiver to the reassigned detection locations for all detections used to calculate a particular COA." "Based on receiver detection ranges, the average 50% detection range at our study site was approximately 266 m, and we estimated an average location error radius for COAs to be 216 m. It should be noted, however, that location errors are difficult to assess with certainty due to fluctuating detection probabilities." For the satellite arm: "the location errors were taken to be the standard errors (SE) provided by the SSM output from the aniMotum R package ... The package provides the SE in both the north-south and east-west directions, of which the smaller of the two errors was selected as the input for the dBBMM." | MEASURED |
| Kraft et al. 2023 review (Mov Ecol 11: 12), Fig. caption | 250 m | "Dynamic Brownian Bridge Movement Model ... using a location error of 250 m, margin size m = 11, and window size w = 31" (also "Brownian Bridge Movement Model ... using a location error of 250 m") | MEASURED (illustrative figure; reasoning not given in the caption) |
| Lubitz et al. 2023 (Lubitz N, Abrantes K, Crook K, et al., Front Mar Sci 10: 1274275), great hammerhead and bull sharks; dBBMM via RSP | 300 m | "The wide distribution of the array in space and time had receivers deployed in different habitats with detection ranges ranging from 150 m in coral reefs to 500 m in pelagic environments ... Therefore, a conservative median 300 m range estimate was used as a standard for analysis." The text does not use the words "location error" for this value; that it was the dBBMM error input is INFERRED from context. | MEASURED (value), INFERRED (use) |
| Anderson et al. 2021 (Anderson JM, Burns ES, Meese EN, et al., Front Mar Sci 8: 645142), young white sharks; Brownian bridge KUD via VTrack (not `move`) | 200 m | "Imprecision of locations (h) was set at 200 m as a conservative estimate of potential COA location error." (the paper also states a nominal 500 m detection range per search snippet; not verified in the fetched text, so not used) | MEASURED |

Unresolved from search snippets only (NOT fetched, so not reported as findings): Futia et al. 2024 (lake trout; reported as location error = average detection range 250 m) is BLOCKED (Springer/BMC client challenge); the Caribbean/Florida study with a "100 m" error is unidentified.

None of the four papers gives the error as an SD. Each uses either a detection-range-derived radius or a conservative judgement. The detection range is a distance at a given detection probability (usually 50%), not an SD of a normal location error, so passing it as location.error inflates the SD. How inflated depends on what fraction of the range the real positional uncertainty occupies (INFERRED; no fetched source quantifies it). A defensible mapping, clearly INFERRED: if the study treats the 95th percentile of true position as within the detection range R, then sigma = R / 2.4477 (about 0.41 R); if the 50% detection range R50 is treated as the median radial error, sigma = R50 / 1.1774 (about 0.85 R50). I found no paper that states or tests either mapping.

movegroup's own documentation conflicted on this point at the time (since fixed in the development version): the published `movegroup` on CRAN (rdrr.io copy of R/movegroup.R, fetched 2026-11-23) says "If using passive acoustic data this is the detection range of the receiver(s). Default 1." whereas the local development source (`R/movegroup.R`, @param moveLocError) says it is an SD and "It is NOT a confidence interval half-width, a maximum error, or a detection range". The local text is the newer version of this guidance; CRAN's text is stale.

### 4b. VEMCO / Innovasea VPS: what HPE, HPEm mean
Smith F (2013) Understanding HPE in the VEMCO Positioning System (VPS), V1.0, 27 September 2013, VEMCO Document DOC-005457-01. Retrieved from the copy at https://oceans-research.com/?p=2486 (served as the PDF; 1057 lines of extracted text).

MEASURED, Table 1 of the document: "HPEb: Error sensitivity of a basic position, Unitless; HPEs: Error sensitivity of a synthesized position, Unitless; HPE: Error sensitivity of a synthesized position, Unitless; HPEm: Horizontal distance between a synthesized position and the known location of the transmitter (e.g. a GPS measurement), Metres (sync/ref tags only, not animal tags)". "We recognize that the naming convention can be confusing because 'HPE' could mean error sensitivity (HPEb, HPEs, or HPE), or measured error (HPEm), depending on the context."

MEASURED, on converting HPE to metres: "HPE is derived by applying knowledge of measured error from fixed locations to the sensitivity of the system. This takes the form of a linear transformation ... The A and B values are the slope and y-intercept of a linear transformation applied to HPEs in order to derive HPE as a 'rough guide' error estimate measured in metres. Interpretation of HPE as an error estimate in metres should only be used for informal purposes, e.g. casual inspection of results in Google Earth. In practice, due to its simplistic nature, it may significantly under- or over-estimate actual error, so this interpretation is not to be used for formal purposes ... HPE should only be interpreted as a relative unitless estimate of error sensitivity." And: "HPE is not intended to predict what error is equal to for a specific calculated position; it is intended to predict the relative precision or spread of calculated positions that have that value of HPE." The comparison to GPS HDOP is explicit: "The relationship between HPE and HPEm is similar to the relationship between GPS horizontal dilution of precision (HDOP) ... Higher HDOP means that the scatter of positions is greater, but that obtaining a position with low error is as likely as obtaining one with high error."

Appendix A (MEASURED): the calibration regresses bin-average HPEb (X) on "Y = 2DRMS of the calculated positions from the bin" with "2DRMS (twice the distance root mean square, (Enge & Misra, 2006, p. 215) of a set of calculated positions is 2 sqrt(sigma_x^2 + sigma_y^2), where sigma_x and sigma_y are the standard deviations of the x and y components". So the metres reading of HPE is, by construction, a rough 2DRMS (INFERRED reading of the appendix: the linear map is fitted to 2DRMS, so HPE_m approximates 2DRMS).

Conversion of HPE (metres reading) to a per-axis SD for move (INFERRED): 2DRMS = 2 sqrt(sigma_x^2 + sigma_y^2); for an isotropic error sigma_x = sigma_y = sigma: 2DRMS = 2 sqrt(2) sigma = 2.83 sigma, so sigma = HPE_m / 2.83. Example: HPE_m = 20 m gives sigma = 7.1 m. Use only after the study-specific calibration, because Smith says the mapping is dataset-specific ("HPE characterizations ... observations such as these are specific to a given dataset"; he cites Scheel & Bisson 2012: "HPE<20 represented a positional error average of 5.2m in their dataset"). The recommended practice (Smith; Coates et al. 2013 via Smith; Meckley et al. 2014) is to calibrate with fixed sync tags: bin positions by HPE and compute the 2DRMS (or median, 90th and 95th percentile HPEm) per bin; convert as above.

Meckley et al. 2014 (Meckley TD, Holbrook CM, Wagner CM, Binder TR, An approach for filtering hyperbolically positioned underwater acoustic telemetry data with position precision estimates, Animal Biotelemetry 2: 7, doi:10.1186/2050-3385-2-7): full text BLOCKED (BMC/Springer client challenge on both the article page and the PDF endpoint). Not quoted. Roy et al. 2014 (Anim Biotelemetry 2: 1, doi:10.1186/2050-3385-2-1) likewise BLOCKED. A snippet in a search result attributed to Roy ("HPE less than 15 retained 79% of VPS positions, decreasing positioning error 33%") was NOT verified from the source and is not reported as a finding.

Secondary statement (Kraft et al. 2023, MEASURED): "Positional error is expressed as Horizontal Position Error (HPE), a relative unitless estimate of error sensitivity used to retain the highest quality estimated positions [62, 167], which is not comparable across studies because calibration is specific to each study [182]."

### Recommended acoustic guidance (INFERRED synthesis)
- For receiver-detection (COA or raw) data, no published rule maps detection range to the SD. Papers use a radius of 200 to 300 m (Anderson 2021; Kraft 2023 fig.; Lubitz 2023) or the measured mean receiver-to-assigned-location distance (Hardin 2024, mean 216 m). If you must pass a single number, treat any of those as an upper-end value; to convert a detection range R at 95% to an SD use R/2.4477; to convert a 50%-detection range use R50/1.1774 (the latter two are normal-theory conversions, not tested by the cited papers).
- For VPS positions use 2DRMS from a study-specific HPE-versus-HPEm calibration, then SD = 2DRMS/2.83.

---

## Findings worth flagging
1. Argos ellipse probability level is undocumented in the CLS manual; only the 1-SD isotropic "radius of error" is stated. The sqrt(2) convention in crawl and aniMotum cannot be traced to the manual; its origin (McClintock et al. 2015) was BLOCKED.
2. aniMotum's emf defaults are SD ratios to LC3 (Vincent 2002 derived per Jonsen 2020), not metres; absolute SD = tau (estimated) x multiplier, in km.
3. Vincent et al. 2002 page range: a fetched reference list gives 18:301-322. RESOLVED: Crossref confirms 18(1): 156-166.
4. Costa Table 2 and several SD cells in Costa Table 1 are garbled in the PDF text extraction; use Table 4 only, or read the table images.
5. Published CRAN movegroup help treats location.error for acoustic data as the detection range; the local source treats it as an SD. The documentation should be reconciled. RESOLVED in the development version.

---

## Coverage table

| Class | Count | Items |
|---|---|---|
| Sources attempted | 38 | see below |
| Fetched and read (full or relevant section) | 22 | (1) Argos User's Manual PDF; (2) CLS support page 34_location_classes (FAQ); (3) crawl argosDiag2Cov.R and DESCRIPTION; (4) aniMotum utils.R (emf), crw.hpp, pf_add_emf.R, pf_sf_project.R, prefilter.R, emf.Rd, DESCRIPTION; (5) Boyd & Brightsmith 2013 (PMC, one successful fetch); (6) Costa et al. 2010 (PLoS PDF); (7) Lowther et al. 2015 (PLoS PDF); (8) Jonsen et al. 2020 (arXiv PDF); (9) GPS.gov accuracy page (archive.gps.gov); (10) GPS SPS Performance Standard 5th ed. 2020 PDF; (11) Smith 2013 VPS document (oceans-research.com copy); (12) Bennett & Stahr 2014 UW Seaglider note (incidental); (13) Hardin et al. 2024 (Europe PMC XML); (14) Kraft et al. 2023 (Europe PMC XML); (15) Lubitz et al. 2023 (Frontiers PDF); (16) Anderson et al. 2021 (Frontiers XML); (17) Carlisle et al. 2019 (Frontiers PDF; read, no location-error value stated, nothing recorded); (18) movegroup source (local and rdrr.io copy); (19) RSP package dynBBMM.R/runRSP.R on GitHub (read; error derived from an inter-point `distance` and `er.ad` increment, not recorded as a finding); (20) Crossref abstract: Dujon 2014; (21) Crossref abstract: Douglas 2012; (22) Crossref abstract: Lewis 2007 |
| Blocked (403/CAPTCHA/client challenge/503) | 12 | McClintock et al. 2015 (Wiley 403 on besjournals, onlinelibrary pdf, pdfdirect, doi.org; so full text of Dujon, Douglas, Lewis, Vincent 2002 also BLOCKED at Wiley); PMC (reCAPTCHA after the Boyd fetch; blocks PMC copies of Costa and Jonsen, not needed because PLoS and arXiv were used; Frair 2010 PMC blocked); sciencedirect.com 403 (Witt 2010); royalsocietypublishing.org 403 (Frair 2010; Hardin 2024 page, read via Europe PMC instead); link.springer.com and animalbiotelemetry.biomedcentral.com client challenge (Meckley 2014, Roy 2014, Futia 2024); mdpi.com 403 (bull shark 2026 paper); scholarworks.umt.edu 403 (Frair 2010 PDF); Europe PMC full-text intermittently 500/503 (Frair 2010; one Costa attempt); api.crossref.org returned 429 after about 10 rapid queries (waited, then succeeded; not blocked) |
| Not attempted, with reason | 6 | Hays et al. 2001 original (Animal Behaviour, Elsevier host already blocked; values given only via Costa Table 4); Hazel 2009 and Witt 2010 (same Elsevier block; Witt abstract absent from Crossref); Bryant 2007 (no accessible source located); Lopez et al. 2014 IEEE TGRS (paywalled); D'Eon HDOP collar papers (time; Lewis 2007 abstract and the SPS PS used instead) |

Counts note: "attempted 38" counts distinct source items touched (22 fetched, 10 blocked at their primary host, 6 not attempted). Several blocked items have partial coverage from a secondary or abstract-only route, as stated in the text.
