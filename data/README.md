# Data

The radar recordings and the balloon soundings were downloaded on 24 December
2026 and need no login. The two files of radar echoes were cut out of the
recordings, selected and rounded, and are not original NOAA data. The other
files are extracts from the named sources or were computed from them.

| File | Content | Source |
|---|---|---|
| `high_echoes_1997-01.npz` | Echoes higher than 9 km and up to 200 km away (the paper counts those at 30 to 150 km), in 17 recordings of eight radars: eight of 22 January 1997 and nine of other nights from 19 to 28 January | cut out of [NEXRAD Level II](https://registry.opendata.aws/noaa-nexrad) recordings |
| `kansas_city_echoes_1997-01.npz` | Echoes higher than 1.5 km and 20 to 160 km from the radar at Kansas City, 08:54 to 11:26 UT on 17, 21, 22 and 25 January 1997 | same |
| `radars.csv` | Positions of the nine radars and heights of their antennas | [NOAA National Centers for Environmental Information](https://www.ncei.noaa.gov/access/homr/) |
| `balloons_1997-01-22.csv` | Wind by height at 12 UT over Topeka (`KTOP`), Springfield (`KSGF`) and Norman (`KOUN`) | [Iowa Environmental Mesonet](https://mesonet.agron.iastate.edu/archive/raob/) |
| `ground_track.csv` | Ground track of a heavy body in still air | computed from the state at the break-up in Table 5 of [Ailor et al. (2005)](https://conference.sdo.esoc.esa.int/proceedings/sdc4/paper/44/SDC4-paper44.pdf) |
| `kansas_city_forecast.csv` | Forecast for each scan of the radar at Kansas City: number of echoes above 2 km, their median height, and the range of their distances and bearings | computed from the echoes at Topeka before the Kansas City recordings of that night were opened |
| `control_scores.npz` | Scores of the two tests with computed falls, for the event (`event`) and for the control sets | computed from the recordings |
| `kansas_city_stretches.csv` | Score of the test at Kansas City in separate stretches of 80 minutes, in the direction of the event and in any direction | same |
| `kansas_city_nights.csv` | Plain count at Kansas City in recordings of 7.5 to 10 hours from seven nights, with a start every five minutes and in 36 directions: highest difference between a line and the strips beside it, and highest number on a line. On 22 January only the hours before the break-up | same, from longer recordings that are not part of this copy |
| `heavy_pieces.csv` | 42 passages of the tank, the sphere and the thrust chamber through a radar beam, with the chance of an echo | computed before the recordings of that night were opened |

In the two files of echoes every recording has two arrays, named after the radar
and the night. Times are UT. The recordings of 22 January that were used begin
at 03:00 UT, those at Kansas City at 08:54 UT, although the archive holds
earlier ones.

- `_cells` has one row for each cell with an echo: number of the antenna turn,
  kind (0 for strength, 1 for speed), time in 0.1 s, bearing in 0.01 degrees,
  distance in m, and value in half dBZ or half m/s.
- `_turns` has one row for each turn of the antenna: number of the scan, start
  and end in s, angle of elevation in degrees, scan pattern, largest unambiguous
  speed in m/s, and two columns that are 1 if strength and speed were recorded.

At the two lowest angles strength and speed come from separate turns, so one
echo can be counted twice there. This happened to 9 of the 329 echoes on the
line at Kansas City (Table 2). All control sets were counted in the same way.

The forecast for Kansas City holds 147 echoes. Other assumptions about size and
drag of the pieces gave up to 295. The score of the test was expected to be
about 120, in the range 85 to 156. The recording of 23 January served to set up
the test, and the five stretches of that night are marked `tuning` and not
counted.

In `control_scores.npz` the names begin with `high` for the test with seven
radars and with `kansas_city` for the test at Kansas City. Sets named
`other_directions` are turned about the radar. The array `kansas_city_rain`
gives the day of January, the number of control sets and their highest score for
two nights with rain.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Tests with computed falls (Sections 3 and 4).** Both use all echoes above 2 km
and up to 150 km away that were not within 1 degree and 1 km of an echo in the
six scans before (three at Kansas City) or are at least 10 dB stronger, whatever
their size and speed. An echo agrees with a fall within 1.6 km in distance, 0.7
degrees and 1 km across it, 0.8 degrees and 0.3 km in height and 6 m/s in speed.
Its weight is minus the natural logarithm of the chance of such an agreement,
taken from the scans before. For each scan and 20 km of the line only the
highest weight counts, and only its part above 6. The score is their sum. The
turned sets are turned by 40 to 320 degrees for the seven radars and by 120 to
240 degrees for Kansas City. With any limit from 2 to 10 in place of 6 the event
stays above the sets from the same night and from 21 and 25 January.

**Line of any speed and start (Section 3).** It is the line with the highest
score in strips of 8 km. A straight line is then fitted to the echoes within 8
km, twenty times over.

**Wind and size (Section 5).** In the comparison of the speeds with one wind the
pieces are taken to sink at 3 m/s over Kansas City and at 6 m/s over Topeka and
Tulsa, and a misfit above 6 m/s counts as 6 m/s. The recorded strength is a mean
over 1 km of distance, so the cross-section uses the volume of 1 km and not that
of one pulse, which would give a median of 1.6 instead of 7 cm2.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **Radar recordings.** NOAA National Weather Service (NWS) Radar Operations
  Center (1991): NOAA Next Generation Radar (NEXRAD) Level 2 Base Data. January
  1997, nine radars in the central United States. NOAA National Centers for
  Environmental Information.
  [doi:10.7289/V5W9574V](https://doi.org/10.7289/V5W9574V), accessed 24 December
  2026. "NEXRAD on AWS was accessed on 2026-12-24 from
  https://registry.opendata.aws/noaa-nexrad." NOAA's data are open and may be
  used as desired.
- **Radar positions.** NOAA National Centers for Environmental Information,
  public domain.
- **Balloon soundings.** U.S. National Weather Service, from the archive of the
  Iowa Environmental Mesonet of Iowa State University, public domain.
- **Ground track.** Computed here from numbers published by W. Ailor, W.
  Hallman, G. Steckel and M. Weaver, cited in the paper.
