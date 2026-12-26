# Weather radar echoes from Delta II debris over Kansas and Oklahoma on 22 January 1997

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](kansas-rocket-debris-radar.pdf) | [LaTeX source](kansas-rocket-debris-radar.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

The second stage of a Delta II rocket broke up over Kansas on 22 January 1997,
at 09:36:07 UT in the
[published reconstruction](https://conference.sdo.esoc.esa.int/proceedings/sdc4/paper/44/SDC4-paper44.pdf).
The weather radars at Topeka, Tulsa and Kansas City very probably recorded light
debris of this stage. Within 35 minutes of the break-up Topeka and Tulsa show
128 faint echoes at heights of 13 to 24 km, and 124 of them lie on a line that
leaves the stage's ground track at the break-up. Kansas City shows hundreds
more, later and lower. The echoes move with the wind and sink below 2 km in an
hour and three quarters.

| Test | Score | Highest of the control sets |
|---|---:|---:|
| Moving line of echoes, Topeka and Tulsa | 123 | 19 |
| Computed falls, seven radars | 235 | 75 |
| Forecast, Kansas City | 52 | 23, in rain 35 |

The first score is the number of echoes on a line that moves east at 20 m/s,
minus those on an equal area beside it. The line was devised after the echoes
had been seen, and the control sets were treated in the same way. The other two,
fixed beforehand, measure the agreement with computed falls. The control sets
are echoes of other hours, nights and directions, 41,652, 60,000 and 15,000 in
number, with 6000 more for the third test from two nights with rain. They come
from at most seven nights, and most overlap in time. In 164 separate stretches
of time the first test gives at most 12.

The echoes at Kansas City were forecast from those at Topeka before the Kansas
City files of that night were opened. The radar recorded 298 more echoes on the
line than beside it, twice the 147 that were forecast. The score is 52 instead
of about 120, because so many echoes raise the level with which they are
compared. No echo can be tied to a piece that was found. The three heavy pieces
found in Texas left no recognisable echo, and the material of the light debris
is unknown. No earlier report of this re-entry on weather radar was found, but
it may be one of six that a NASA summary of 2016 counts without naming them.

## Files

| File | Contents |
|---|---|
| [kansas-rocket-debris-radar.pdf](kansas-rocket-debris-radar.pdf), [kansas-rocket-debris-radar.tex](kansas-rocket-debris-radar.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Echoes cut out of the radar recordings, balloon winds, the forecast and the scores of the control sets, with sources and terms |
| [figures/](figures) | The two figures of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** The radars, what counts as an echo, and the nights used for
   comparison.
2. **Section 3.** The echoes above 13 km at Topeka and Tulsa, the line on which
   they lie, and the same search at other times, in other directions and on
   other nights.
3. **Section 4.** The forecast for Kansas City and what the radar recorded.
4. **Section 5.** The wind read from the echoes and measured by balloons, the
   sinking of the echoes, and the moment at which the pieces came off.
5. **Sections 6 and 7.** Aircraft, weather, chaff and the heavy pieces, and what
   the data leave open.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 60 statements of the paper against the files in `data/` and
takes a few seconds. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figures. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic kansas-rocket-debris-radar.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 8 of the paper lists what the verifier leaves out.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the echoes, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
