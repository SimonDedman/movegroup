# Boat GPS (marine chartplotter) versus smartphone GPS: sources fetched 2026-11-23

## About this document

This is the evidence behind the "Active tracking" paragraph of route 4 (GPS) in the "Location error" section of the movegroup [README](https://github.com/SimonDedman/movegroup#location-error) and [vignette](https://cran.r-project.org/web/packages/movegroup/vignettes/Using-the-movegroup-package.html). In active tracking, a boat follows a tagged animal and logs its own GPS position, and the docs previously cited only a smartphone accuracy figure for that position. It was compiled on 2026-11-23 by a Claude (Anthropic) research agent at Simon Dedman's request, to test whether a boat's dedicated marine GPS receiver is more accurate than a smartphone. "I" in the text below is that agent. The Furuno, Garmin, GPS.gov and FAA WAAS figures the README uses were re-checked against the fetched documents before use. Osborne & Mossman 2025 and Tomaštík et al. 2017 appear only as unverified search snippets (their hosts blocked access) and are not cited in the README. The raw source text referred to below was a temporary working copy and was not kept. The companion note [location_error_sources.md](https://github.com/SimonDedman/movegroup/blob/main/inst/Misc/location_error_sources.md) covers every other data type and the conversions to an SD.


Conversion used throughout: 2-D 95% radius R95 ≈ 2.45 × (1 SD per axis), so sigma = R95 / 2.45 (INFERRED; assumes equal, uncorrelated axes, which GNSS errors only roughly satisfy). Every quote below was read from the fetched document text (pdftotext or HTML), not from a search snippet, unless marked.

## 1. The 4.9 m smartphone figure (the statement the docs cited before this review)

- Value: 4.9 m (16 ft) radius, "under open sky". Statistic: NOT STATED on gps.gov. MEASURED that the page gives no statistic.
- Quote (verbatim, gps.gov): "For example, GPS-enabled smartphones are typically accurate to within a 4.9 m (16 ft.) radius under open sky ( view source at ION.org ). However, their accuracy worsens near buildings, bridges, and trees."
- URL: https://www.gps.gov/node/70 (also https://archive.gps.gov/systems/gps/performance/accuracy/; the canonical /systems/gps/performance/accuracy/ path returned 404 to me on 2026-11-23). Link target for the source: https://www.ion.org/publications/abstract.cfm?jp=p&articleID=13079
- Underlying source (cited by gps.gov, not read by me): van Diggelen, F., and Enge, P. (2015), "The World's First GPS MOOC and Worldwide Laboratory Using Smartphones", Proc. ION GNSS+ 2015, Tampa, FL, pp. 361-369 (page range INFERRED from memory; verify). ION abstract page BLOCKED (Cloudflare 403 challenge). The Stanford slide deck (https://web.stanford.edu/group/scpnt/pnt/PNT15/2015_Presentation_Files/I15-vanDiggelen-GPS_MOOC-Smartphones.pdf) downloaded, but its Lab A results slides are images with no text layer; the only text I could extract is "Lab A, Accuracy", "Lab A, Results" and an urban-multipath rule "Mean Accuracy (m) = Building height (floors) + 5". So whether 4.9 m is a 95% radius, CEP, or median is UNCONFIRMED. Other secondary sources describe it as a "radius", which suggests (does not prove) a 95% figure.
- If it is a 95% radius: sigma = 4.9 / 2.45 = 2.0 m per axis (INFERRED). If it were a median/CEP50, sigma = 4.9 / 1.18 = 4.2 m (INFERRED; 1.18 is the CEP50-to-sigma factor). Do not quote it with a statistic until the ION paper is read.

## 2. GPS SPS commitment and measured SPS performance

### 2a. GPS SPS Performance Standard, 5th edition, April 2020
- Value: 8 m 95% horizontal (global average); 15 m 95% horizontal (worst site). Statistic: 95% horizontal error. Confirms your "8 m" recollection. MEASURED (document text).
- Quote (Table 3.8-3): "Global Average Position Accuracy ... Defined for a position/time solution meeting the representative user conditions ... ≤ 8 m 95% Horizontal Error ... Worst Site Position Accuracy ... ≤ 15 m 95% Horizontal Error".
- Conversion: 8 / 2.45 = 3.3 m per axis; 15 / 2.45 = 6.1 m (INFERRED).
- Caveat: the standard describes the commitment the US Government makes, for a user with a single-frequency C/A receiver meeting "representative user conditions". It is a ceiling, not typical performance.
- URL: https://www.gps.gov/sites/default/files/2025-07/2020-SPS-performance-standard.pdf (HTTP 200, 2,166,466 bytes; the older /technical/ps/2020-SPS-performance-standard.pdf path returns 404). Citation: U.S. Department of Defense (2020), Global Positioning System (GPS) Standard Positioning Service (SPS) Performance Standard, 5th Edition, April 2020.

### 2b. Measured SPS horizontal accuracy: FAA William J. Hughes Technical Center, SPS PAN Report #130
- Report: "Global Positioning System Standard Positioning Service Performance Analysis Report", Report #130, July 2025, reporting period 1 April to 30 June 2025, FAA William J. Hughes Technical Center, NSTB/WAAS T&E Team. URL: https://www.nstb.tc.faa.gov/reports/FAA_SPS_PAN_Report_130_v1.0.pdf
- Value (Table 5-2, 95% horizontal, 1-second data, 24-hour 95% values, per site, quarter): 27 site rows were in the table I read (the text elsewhere says 28 WAAS sites); minimum 2.00 m (Seattle), median 3.04 m, mean 3.43 m, maximum 8.93 m (Honolulu). Most CONUS sites 2.2 to 4.2 m. Statistic: 95% horizontal. MEASURED values; median and mean are my arithmetic (INFERRED summary of the table).
- Quote: "Every 24-hour analysis period this quarter passed both the worst-case and global average position accuracy requirements set forth by the SPS specification." Table 5-2 row example: "Albuquerque 4.84 2.70 10.05 6.71" (95% vertical, 95% horizontal, 99.99% vertical, 99.99% horizontal, metres).
- Conversion: median 3.04 / 2.45 = 1.2 m per axis; range 0.8 to 3.6 m (INFERRED).
- Caveat: data are from fixed, surveyed WAAS reference-station receivers with good antennas on a known point (GPS SPS only). This is the signal-in-space plus good-receiver floor for GPS-only, in open sky, not a moving boat.
- Earlier report for comparison: SPS PAN #101 (Q1 2018, revised 21 May 2018), https://www.nstb.tc.faa.gov/REPORTS/PAN101_0518.pdf, Table 5-1: 95% horizontal 1.34 to 3.34 m, median 1.67 m across 28 sites (INFERRED summary); the report states "the maximum 95% horizontal and vertical SPS errors were 3.95 meters at Maspalomas, Spain and 6.98 meters at Kourou" for IGS sites. So measured GPS SPS has been 2 to 4 times better than the 8 m commitment.

## 3. SBAS (WAAS) performance

- Report: "Wide Area Augmentation System Performance Analysis Report", Report #94, October 2025, reporting period 1 July to 30 September 2025, FAA WJHTC. URL: https://www.nstb.tc.faa.gov/reports/FAA_WAAS_PAN_Report_94_v1.0.pdf
- Value: 95% horizontal accuracy, WAAS-corrected (LPV solution): CONUS 0.638 m (Salt Lake City) to 1.387 m (Atlantic City); Alaska 0.683 m (Cold Bay) to 0.872 m (Juneau). Statistic: 95% horizontal accuracy. MEASURED.
- Quote: "The maximum 95% CONUS horizontal LPV error was 1.387 meters observed at Atlantic City." and "The minimum 95% CONUS horizontal LPV errors was 0.638 meters observed at Salt Lake City." The same report states the requirement "LPV Accuracy Horizontal ≤1.5 m error 95% of the time", and warns the FAA test-bed sites "are outliers due to receiver quality issues".
- Conversion: 0.638 to 1.387 m / 2.45 = 0.26 to 0.57 m per axis (INFERRED).
- Caveat: aviation-grade multi-frequency-capable reference receivers, static, open sky, solution computed only when all WAAS corrections are applied. A consumer marine receiver will not match this. The same report's NPA (lateral navigation) maximum 95% horizontal error was 5.917 m at Honolulu (a poor site), showing how site-dependent it is. EGNOS Open Service performance: NOT ATTEMPTED (no fetch; study vessels are likely in WAAS or EGNOS regions; add if the study area is European).

## 4. Marine receiver standards and manufacturer specifications

### 4a. IMO MSC.112(73) (adopted 1 December 2000), shipborne GPS receivers
- Value: 100 m (95%) static and dynamic accuracy at HDOP = 4 (or PDOP = 6); 10 m (95%) when equipped with a differential receiver. Statistic: 95%. MEASURED (document text).
- Quote: "have static accuracy such that the position of the antenna is determined to within 100 m (95%) with horizontal dilution of precision (HDOP) = 4 (or PDOP = 6)" and "When a GPS receiver is equipped with a differential receiver, performance standards for static and dynamic accuracies (paragraphs 3.4 and 3.5 above) should be 10 m (95%)".
- Conversion: 100 m / 2.45 = 41 m; 10 m / 2.45 = 4.1 m (INFERRED).
- Caveat: this is a type-approval minimum for SOLAS-class navigation (set when Selective Availability had just ended), not what a modern receiver delivers. It cannot be used as a typical-accuracy figure; it only shows the regulatory floor is 10 m (95%) for DGPS-capable units.
- URL: https://www.navcen.uscg.gov/sites/default/files/pdf/marcomms/imo/msc_resolutions/MSC73-21a3-25.pdf (MSC 73/21/Add.3, Annex 25). Citation: IMO (2000), Resolution MSC.112(73), Adoption of the Revised Performance Standards for Shipborne Global Positioning System (GPS) Receiver Equipment.

### 4b. Furuno GP-39 (marine GPS/WAAS navigator with external antenna)
- Value: GPS 10 m, WAAS 3 m, each "95% of the time, HDOP ≦ 4". Statistic: 95% horizontal. MEASURED (manufacturer claim, not independent test).
- Quote (GP-39 Operator's Guide, spec 1.5): "Position accuracy GPS 10 m (95% of the time, HDOP ≦ 4) WAAS 3 m (95% of the time, HDOP ≦ 4) MSAS 7 m (95% of the time, HDOP ≦ 4) QZSS (SLAS) 3 m (95% of the time, HDOP ≦ 4)". Also "Position fixing time Warm start: 12 s typical, Cold start: 90 s typical".
- Conversion: 10 / 2.45 = 4.1 m; 3 / 2.45 = 1.2 m per axis (INFERRED).
- URL: https://www.furunousa.com/-/media/sites/furuno/document_library/documents/manuals/public_manuals/gp39_operators_guide.pdf. Citation: Furuno Electric Co., GP-39 GPS Navigator Operator's Guide.
- Caveat: manufacturer specifications are conservative. The 10 m (95%) GPS-only figure is looser than the FAA-measured GPS SPS (median 3.0 m 95% in section 2b), so these numbers are ceilings.

### 4c. Garmin GPS 24xd HVS (marine external GPS/GNSS antenna, WAAS capable)
- Value: "< 1 meter, 88% typical", WAAS enabled. Statistic: an unusual 88% (not 95%, not CEP50); Garmin does not define "typical" in this document. MEASURED (manufacturer claim).
- Quotes (GPS 24xd HVS Technical Specifications, 190-02316-07_0A, October 2024): "1.7.3.4 Accuracy • Position: < 1 meter, 88% typical"; "Differential DGPS capability using real-time WAAS corrections (when WAAS is enabled) yielding position errors of less than 1 meter."; "Acquisitions: Approx. 30 seconds".
- Conversion: a 2-D radius containing 88% is 2.06 sigma (sqrt(-2 ln 0.12)), so sigma <= 1 / 2.06 = 0.49 m; as a 95% radius this would be about 1.2 m (INFERRED, assuming the 88% radius is 1 m).
- URL: https://static.garmin.com/pumac/GPS24xd_TechSpecs.pdf. Citation: Garmin Ltd. (2024), GPS 24xd HVS Technical Specifications, 190-02316-07_0A.
- Not confirmed: a retailer listing quoted by search ("< 3 meters, 95%") was not seen on a Garmin document; do not use it.

### 4d. Lowrance Point-1; Garmin GPSMAP; Simrad/B&G; Furuno GP-330B
- Lowrance Point-1: official page BLOCKED (HTTP 403). Search-snippet only (UNVERIFIED): "3m (9.8 ft)" position accuracy with no stated statistic.
- Garmin GPSMAP series, Simrad/B&G, Furuno GP-330B, GPS 24xd press page: NOT ATTEMPTED (time; GP-39 and GPS 24xd already show the manufacturer range).

## 5. Field comparisons

### 5a. Smartphone at sea (the only vessel result found)
- Park, S. G., and Park, S. H. (2018), "The Comparison and Analysis of Maritime Precise Positioning using GPS Based Smartphone", Journal of Positioning, Navigation, and Timing 7(4): 217-226, doi 10.11003/JPNT.2018.7.4.217. https://koreascience.kr/article/JAKO201809242559904.pub?lang=en
- Value at sea (Samsung S9, Android raw measurements, post-processed, GPS code stand-alone): "RMS horizontal error was 8.6 m", against a VRS reference. Authors say: "Considering the distance from VRS, we can expect a performance within RMS 5 m." Statistic: horizontal RMS (2-D RMS = sqrt(2) sigma, so sigma = 8.6 / 1.414 = 6.1 m per axis, INFERRED; for the author's expected 5 m, 3.5 m per axis). MEASURED for 8.6 m; the 5 m is the authors' expectation, not a measurement.
- Static (not at sea) in same paper: horizontal RMS 1.81 m for the phone versus 0.38 m for a NovAtel receiver ("more than 5 times"), DGPS phone 1.74 m. A search snippet misleadingly presented the 1.81 m as at-sea; it is a static test.
- Caveats: one roughly 90-minute trial; reference antenna about 5 m from the phone with lever-arm uncertainty; no marine chartplotter in the comparison. Evidence of phone performance on a boat, not of chartplotter superiority.

### 5b. Smartphone versus surveyor-grade or handheld receivers in the open
- Merry, K., and Bettinger, P. (2019), "Smartphone GPS accuracy study in an urban environment", PLoS ONE 14(7): e0219890, doi 10.1371/journal.pone.0219890. https://pmc.ncbi.nlm.nih.gov/articles/PMC6638960/. Fetched. Value: iPhone 6 (Avenza), GPS-only: "The RMSE for all data collected with the iPhone in GPS-only mode was about 9.9 m" (minimum 0.05 m, maximum 99.7 m). Statistic: RMSE. Urban (multipath-heavy) test over survey caps; NOT open sky and has no dedicated-receiver comparison in the paper's own data (it only cites other studies). Quotes on A-GPS: "A-GPS precludes the need of a warm-up period required for traditional GPS units. However, data collected using A-GPS is less accurate than traditional GPS receivers". It cites older iPhone results of about 10 m (iPhone 3G, Zandbergen) and about 6.5 m (iPhone 4S, Garnett and Stewart). Those two are second-hand through Merry and Bettinger; not read at source.
- Osborne, A., and Mossman, H. (2025), Ecological Solutions and Evidence (smartphone vs specialist handheld GNSS for ecological fieldwork): SEARCH-SNIPPET ONLY, BLOCKED at the repository (HTTP 403): "surveyor-grade GNSS performed significantly better with lower horizontal distance estimates at the 50th centile and more consistent performance at the 95th centile"; phones' open-sky median errors "roughly 0.9-3.4 m" per the search summary. UNVERIFIED; fetch the paper before citing. https://e-space.mmu.ac.uk/638413
- Tomaštík, J., Saloň, Š., Piroh, R., and Tomaštík, J. Sr. (2017), "Horizontal accuracy and applicability of smartphone GNSS positioning in forests", Forestry 90(2): 187-198. PDF BLOCKED (OUP, Cloudflare 403). Only search-snippet statement seen: survey-grade receiver significantly better than all other devices under leaf-on. UNVERIFIED numbers.
- Garnett and Stewart (2015): NOT ATTEMPTED at source (cited second-hand above).

### 5c. Warm versus cold start / time to first fix on phone accuracy
- Only the second-hand A-GPS statement from Merry and Bettinger above ("A-GPS precludes the need of a warm-up period...") and Furuno's marine receiver "Warm start: 12 s typical, Cold start: 90 s typical", Garmin 24xd "All acquisitions: Approx. 30 seconds". No measurement of phone accuracy degradation after cold start was found. NOT FOUND (not "absent").

## 6. Animal-tracking papers stating boat-GPS error

- Nielsen, J. K., Niezgoda, G. H., Taggart, S. J., Cooke, S. J., and Anson, P. (2011), "Mobile Positioning of Tagged Aquatic Animals Using Acoustic Telemetry with a Synthetic Hydrophone Array (SYNAPS)", American Fisheries Society Symposium 76 (publisher copy dated 2011; file hosted as Nielsen_2012). https://www.fecpl.ca/wp-content/uploads/2012/01/Nielsen_2012_Mobile-positioning-of-tagged-aquatic-animals.pdf (downloaded; text extracted).
  - Quote (abstract): "Accuracy of position estimates ranged from 1.2 m using hull-mounted hydrophones and survey-quality GPS equipment to 23.4 m using towed hydrophones and a navigation-grade GPS receiver."
  - Quote (methods): "A WAAS-enabled Garmin 76 GPS with 3 m resolution was used to record vessel position every second." and the processing grid of 10 m "was chosen as a conservative estimate of the error that results from using vessel GPS positions with 3 m resolution to estimate towed hydrophone positions". The survey-quality DGPS was "Trimble TSC ... with 0.5 m precision". The authors do not state the statistic for the "3 m".
  - Use: shows animal-tracking practice treats a WAAS marine/handheld Garmin as roughly 3 m, and that the error budget is dominated by hydrophone offset and geometry when the boat's own GPS is within a few metres. 3 m / 2.45 = 1.2 m per axis if it were a 95% value (INFERRED, statistic unknown).
- Meese and Lowe (2020), Sundstrom, Gruber (lemon shark, Bimini): searched, NOT FOUND. No source located that states the boat GPS error or the boat-to-animal distance treatment. Nothing fetched at source.
- Search-snippet only (not fetched): a review stating active tracking spatial accuracy "roughly 5 to 30 m"; not cited.

## Verdict on the claim

The claim tested: a dedicated marine GPS receiver (a chartplotter or navigator with a fixed external antenna mounted high, powered throughout the track) logs the boat's position more accurately than a smartphone's GPS.

Supported in direction, not in measured magnitude. Evidence that a dedicated marine unit with an external antenna is better than a phone:
(a) Manufacturer specifications for external marine receivers with WAAS are tighter than the phone figure: Furuno GP-39 WAAS 3 m (95%), Garmin 24xd < 1 m (88% typical). They are claims, not trials.
(b) FAA measurements show GPS SPS alone, with a good antenna and receiver in open sky, achieves a median 3.0 m (95% horizontal), and WAAS-corrected 0.6 to 1.4 m (95%). Neither is a chartplotter.
(c) The antenna argument (high, clear, continuously powered) is physically sound but no source I fetched measured it on a boat. The only at-sea phone test (Park and Park) gave 8.6 m horizontal RMS against an imperfect reference and used no chartplotter.
(d) The 4.9 m phone figure is itself uncertain: statistic unconfirmed, and it is already comparable to a GPS-only marine unit's 95% figure (Furuno GPS-only 10 m, FAA GPS-only median 3.0 m). The real separation appears only when WAAS/SBAS is active on the marine unit.
No head-to-head test of chartplotter versus smartphone at sea was found.

Best citable numbers: (1) GPS SPS Performance Standard 2020: 8 m 95% horizontal commitment; FAA SPS PAN #130: median site 95% horizontal 3.04 m (range 2.00 to 8.93 m). (2) FAA WAAS PAN #94: 95% horizontal 0.64 to 1.39 m CONUS. (3) Furuno GP-39: 10 m GPS, 3 m WAAS (95%, HDOP <= 4). (4) Garmin 24xd: < 1 m, 88% typical, WAAS on. Plus Nielsen et al. for "WAAS Garmin ~3 m" in shark/fish active tracking.

## Coverage table

| Item | Attempted | Fetched and read | Blocked | Not attempted / not found |
|---|---|---|---|---|
| gps.gov accuracy statement (4.9 m) | yes | gps.gov/node/70 and archive.gps.gov | canonical /accuracy/ 404 | statistic not on page |
| ION source (van Diggelen and Enge 2015) | yes | Stanford slides (images only, no figure extractable) | ION abstract page (Cloudflare 403) | 4.9 m statistic UNCONFIRMED |
| SPS Performance Standard 2020 | yes | yes (gps.gov 2025-07 path) | old path 404 | none |
| FAA SPS PAN | yes | #130 (2025), #101 (2018) | none | other quarters |
| FAA WAAS PAN | yes | #94 (2025) | none | EGNOS Open Service: not attempted |
| IMO MSC.112(73) | yes | yes (USCG NAVCEN copy) | none | A.819(19) not fetched |
| Furuno GP-39 | yes | yes | none | GP-330B not attempted |
| Garmin GPS 24xd | yes | yes | none | GPSMAP series not attempted |
| Lowrance Point-1 | yes | no | Lowrance page 403 | Simrad/B&G not attempted |
| Merry and Bettinger 2019 | yes | yes | none | no dedicated-receiver comparison in it |
| Osborne and Mossman 2025 | yes | no | MMU repository 403 | snippet only |
| Tomaštík et al. 2017 | yes | no | OUP PDF 403 | snippet only |
| Garnett and Stewart 2015 | no | no | none | not attempted (second-hand only) |
| Park and Park 2018 (at sea) | yes | yes | none | one trial |
| Nielsen et al. SYNAPS | yes | yes | none | none |
| Meese and Lowe 2020, Sundstrom, Gruber (boat GPS error) | yes (2 searches) | no | none | NOT FOUND |
| Warm/cold start effect on phone accuracy | yes (within the above) | no direct measurement | none | NOT FOUND |

Counts: 17 rows; 11 documents fetched and read at source (gps.gov page, SPS PS, PAN #130, PAN #101, WAAS #94, IMO, Furuno, Garmin, the Merry paper, the Park paper, and Nielsen); blocked 4 hosts (ION, Lowrance, MMU repository, OUP; all 403); not found 2 topics; not attempted 4 items.
