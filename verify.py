#!/usr/bin/env python3
"""Recompute the numbers in "Weather radar echoes from Delta II debris over Kansas and
Oklahoma on 22 January 1997".

python3 verify.py             check the paper against the files in data/
python3 verify.py --figures   also redraw the figures

Ranges in parentheses hold nine tenths of the values.
"""

import argparse
import csv
import sys
import textwrap
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

NIGHT = "1997-01-22"
BREAKUP = 9 * 3600 + 36 * 60 + 7.42  # UT in seconds, like all times below
STAGE = (0.0, 78853.8, 7696.7, -73.5)  # at the break-up: m along the track, m high, m/s forward, m/s up

results = []


def check(label, passed):
    results.append(bool(passed))
    text = f"[{'PASS' if passed else 'FAIL'}] {label}"
    print(textwrap.fill(text, 110, initial_indent="  ", subsequent_indent=" " * 9, break_on_hyphens=False))


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def clock(seconds):
    return f"{int(seconds // 3600):02d}:{int(seconds % 3600 // 60):02d}"


# ---------------------------------------------------------------- Section 2

RADARS = {
    r["radar"]: (float(r["latitude"]), float(r["longitude"]), float(r["antenna_m"]) / 1000)
    for r in rows("radars.csv")
}
TRACK = np.array([(float(r["latitude"]), float(r["longitude"])) for r in rows("ground_track.csv")])[::-1]


def beam(radar, distance, elevation):
    """Height above sea level and distance along the ground, in km, for a normally bent beam."""
    earth, antenna, e = 6371 * 4 / 3, RADARS[radar][2], np.radians(elevation)
    top = np.sqrt(distance**2 + (earth + antenna) ** 2 + 2 * distance * (earth + antenna) * np.sin(e))
    return top - earth, earth * np.arcsin(distance * np.cos(e) / top)


def position(radar, ground, bearing):
    latitude0, longitude0, _ = RADARS[radar]
    b = np.radians(bearing)
    latitude = latitude0 + ground * np.cos(b) / 111.0
    longitude = longitude0 + ground * np.sin(b) / (111.32 * np.cos(np.radians((latitude + latitude0) / 2)))
    return latitude, longitude


def east_of_track(latitude, longitude):
    """Distance in km east of the ground track. Points beyond its ends are put far away."""
    x = (longitude - np.interp(latitude, *TRACK.T)) * 111.32 * np.cos(np.radians(latitude))
    return np.where((latitude > TRACK[0, 0]) & (latitude < TRACK[-1, 0]), x, 1e6)


def along_track(latitude):
    """Distance in km from the break-up point along the ground track."""
    north, east = np.radians(np.diff(TRACK, axis=0)).T * 6371
    length = np.r_[0, np.cumsum(np.hypot(north, east * np.cos(np.radians(TRACK[1:, 0]))))]
    return length[-1] - np.interp(latitude, TRACK[:, 0], length)


def distance_from(radar, e):
    """Distance in km from a radar along the ground."""
    latitude, longitude, _ = RADARS[radar]
    east = (e["longitude"] - longitude) * 111.32 * np.cos(np.radians(e["latitude"]))
    return np.hypot((e["latitude"] - latitude) * 111.0, east)


def recording(archive, night):
    """Turns of the antenna, cells with an echo, their height and their distance along the ground."""
    turns = archive[night + "_turns"].astype(float)
    cells = archive[night + "_cells"] / [1, 1, 10, 100, 1000, 2]  # s, degrees, km, dBZ or m/s
    return turns, cells, *beam(night[:4], cells[:, 4], turns[cells[:, 0].astype(int), 3])


def echoes(archive, night, lowest, nearest, farthest, largest=6):
    """Separate echoes: at most `largest` touching cells of one turn, on a grid of 1 degree by 1 km."""
    fields = "time scan bearing elevation distance height ground latitude longitude strength speed folding"
    kind = [(name, float) for name in fields.split()]
    turns, cells, height, ground = recording(archive, night)
    keep = (height > lowest) & (cells[:, 4] >= nearest) & (cells[:, 4] <= farthest)
    if not keep.any():
        return np.zeros(0, kind), turns
    height, ground = height[keep], ground[keep]
    turn, is_speed, time, bearing, distance, value = cells[keep].T
    grid = np.column_stack([np.rint(bearing) % 360, np.rint(distance), 10 * turn])
    grid, cell = np.unique(grid, axis=0, return_inverse=True)
    pairs = cKDTree(grid, boxsize=(360, 1e3, 1e6)).query_pairs(1, p=np.inf, output_type="ndarray")
    links = coo_matrix((np.ones(len(pairs)), pairs.T), (len(grid), len(grid)))
    number, group = connected_components(links, directed=False)
    size, group = np.bincount(group), group[cell.ravel()]

    def mean(x, weight=np.ones(len(turn))):
        return np.bincount(group, x * weight, number) / np.bincount(group, weight, number)

    b = np.radians(bearing)
    e = np.zeros(number, kind)
    e["time"], e["distance"], e["height"], e["ground"] = (
        mean(time),
        mean(distance),
        mean(height),
        mean(ground),
    )
    e["bearing"] = np.degrees(np.arctan2(mean(np.sin(b)), mean(np.cos(b)))) % 360
    e["scan"], e["elevation"], e["folding"] = turns[np.rint(mean(turn)).astype(int)][:, [0, 3, 5]].T
    e["latitude"], e["longitude"] = position(night[:4], e["ground"], e["bearing"])
    e["strength"] = -np.inf
    np.maximum.at(e["strength"], group[is_speed == 0], value[is_speed == 0])
    with np.errstate(invalid="ignore"):
        e["speed"] = mean(value, is_speed)  # not a number where no speed was recorded
    return e[size <= largest], turns


def moving(e):
    return e[~(np.abs(e["speed"]) < 2)]


def scan_starts(turns):
    return {n: turns[turns[:, 0] == n, 1].min() for n in np.unique(turns[:, 0])}


def section_data(archive, kansas_city, high):
    print("Section 2. Data")
    scans = sum(len(np.unique(turns[:, 0])) for _, turns in high.values())
    top = max(recording(archive, night)[2].max() for night in high)
    check(
        f"{len(high)} recordings with {scans} scans; no echo of any kind higher than {top:.1f} km",
        (len(high), scans, round(top, 1)) == (17, 1105, 23.8),
    )
    turns = archive[f"KTWX_{NIGHT}_turns"], archive[f"KINX_{NIGHT}_turns"], kansas_city[f"KEAX_{NIGHT}_turns"]
    steps = [np.median(np.diff(list(scan_starts(t).values()))) / 60 for t in turns]
    check(
        "minutes from scan to scan: Topeka {:.1f}, Tulsa {:.1f}, Kansas City {:.1f}".format(*steps),
        [round(step, 1) for step in steps] == [5.9, 5.1, 9.8],
    )
    e = high["KINX_" + NIGHT][0]
    before = e[e["time"] < BREAKUP]
    still = (np.abs(before["speed"]) < 2).sum()
    check(
        f"Tulsa before the break-up: {still} of {len(before)} echoes above 13 km stand still",
        (still, len(before)) == (499, 515),
    )


# ---------------------------------------------------------------- Section 3


def excess(x, half):
    """Number of echoes within `half` km of a line, less a third of the number in the strips beside it."""
    x = np.abs(x)
    return (x < half).sum(-1) - ((x >= half) & (x < 4 * half)).sum(-1) / 3


def line_score(radar, e, start, turned=0):
    """Best line through the echoes 2 to 36 minutes after `start`: score, echoes on it, speed in m/s."""
    e = e[(e["time"] > start + 120) & (e["time"] < start + 2160)]
    speeds = np.arange(5, 36)
    x = east_of_track(*position(radar, e["ground"], e["bearing"] - turned))
    x = x - speeds[:, None] * (e["time"] - start) / 1000
    score = excess(x, 5)
    best = score.argmax()
    return score[best], (np.abs(x[best]) < 5).sum(), speeds[best]


def pair_score(e, start, turned):
    """Score of both lines when one recording is taken as that of Topeka and as that of Tulsa."""
    return line_score("KTWX", e, start, turned)[0] + line_score("KINX", e, start, turned)[0]


def free_line(e):
    """Line with the most echoes for any speed up to 60 m/s and any start within an hour of the break-up, then
    fitted to the echoes within 8 km of it: speed in m/s, start with its range, echoes on the line."""
    t, x = e["time"] - BREAKUP, east_of_track(e["latitude"], e["longitude"])
    starts = np.arange(-3600, 3601, 30)
    best = (-1, 0, 0)
    for v in np.arange(0, 0.0601, 0.0005):  # km/s
        score = excess(x - v * (t - starts[:, None]), 8)
        if score.max() > best[0]:
            best = (score.max(), v, -v * starts[score.argmax()])
    slope, offset = best[1:]
    for _ in range(20):
        on = np.abs(x - offset - slope * t) < 8
        slope, offset = np.polyfit(t[on], x[on], 1)
    sample = np.random.default_rng(1).integers(on.sum(), size=(2000, on.sum()))
    fits = np.array([np.polyfit(t[on][k], x[on][k], 1) for k in sample])
    return slope * 1000, BREAKUP + np.percentile(-fits[:, 1] / fits[:, 0], [50, 5, 95]), on


def section_high(high):
    print("\nSection 3. High echoes at Topeka and Tulsa")
    event = {}
    for radar, place, printed in (
        ("KTWX", "Topeka", (3, 67, 1, [0, 1, 2, 9, 4, 7, 0])),
        ("KINX", "Tulsa", (16, 77, 4, [5, 32, 34, 16, 13, 5, 4])),
    ):
        e, turns = high[f"{radar}_{NIGHT}"]
        scans = [(t, (e["scan"] == n).sum()) for n, t in scan_starts(turns).items()]
        before = [n for t, n in scans if t < BREAKUP - 300]
        after = [(t, n) for t, n in scans if BREAKUP < t < BREAKUP + 2160]
        check(
            f"{place}: {sum(before)} moving echoes above 13 km in {len(before)} scans before the break-up, "
            f"at most {max(before)} in one; then "
            + ", ".join(f"{clock(t)} {n}" for t, n in after),
            (sum(before), len(before), max(before), [n for _, n in after]) == printed,
        )
    for radar, place, printed in (
        ("KTWX", "Topeka", (23, 23, 20, 0)),
        ("KINX", "Tulsa", (105, 101, 20, 1)),
    ):
        every = high[f"{radar}_{NIGHT}"][0]
        e = event[radar] = every[(every["time"] > BREAKUP + 120) & (every["time"] < BREAKUP + 2160)]
        score, on, speed = line_score(radar, e, BREAKUP)
        early = max(line_score(radar, every, t)[0] for t in np.arange(11100, BREAKUP - 2220, 60))
        check(
            f"{place}: {on} of {len(e)} echoes on a line moving east at {speed} m/s, score {score:.0f}; "
            f"earlier that night at most {early:.0f}",
            (len(e), on, speed, round(early)) == printed,
        )

    score, on, _ = np.sum([line_score(radar, event[radar], BREAKUP) for radar in event], axis=0)
    total = sum(len(e) for e in event.values())
    shifted, separate, filled = [], [], 0
    for night, (e, turns) in high.items():
        end = BREAKUP if night.endswith(NIGHT) else 1e9
        e, first, last = e[e["time"] < end], turns[:, 1].min(), min(turns[:, 2].max(), end)
        starts = np.arange(first - 120, last - 2160, 300)
        shifted += [pair_score(e, t, a) for t in starts for a in range(0, 360, 10)]
        for t in np.arange(first, last - 2160, 2160):
            filled += ((e["time"] > t) & (e["time"] < t + 2040)).any()
            separate.append(max(pair_score(e, t - 120, a) for a in range(0, 360, 40)))
    check(
        f"both radars: {on:.0f} of {total} echoes on the line, score {score:.0f}; at most {max(shifted):.0f} "
        f"in {len(shifted):,} control sets from {len({night[5:] for night in high})} nights",
        (on, total, round(score), round(max(shifted)), len(shifted)) == (124, 128, 123, 19, 41652)
        and len({night[5:] for night in high}) == 7,
    )
    check(
        f"{len(separate)} separate stretches of time, {filled} of them with a moving echo, each in nine "
        f"directions: at most {max(separate):.0f}",
        (len(separate), filled, round(max(separate))) == (164, 36, 12),
    )
    for radar, place, printed in (
        ("KTWX", "Topeka", (18, 23, [-1.4, -4.3, 0.6])),
        ("KINX", "Tulsa", (20, 103, [-1.1, -2.2, -0.2])),
    ):
        speed, start, on = free_line(event[radar])
        start = [round((t - BREAKUP) / 60, 1) for t in start]
        check(
            f"{place}, best line of any speed and start: {speed:.0f} m/s, {on.sum()} echoes, leaves the track"
            " {} min after the published break-up ({} to {})".format(*start),
            (round(speed), on.sum(), start) == printed,
        )
        event[radar] = event[radar][on]
    s = np.load(DATA / "control_scores.npz")
    groups = [s["high_" + name] for name in ("earlier", "other_directions", "other_nights")]
    most = [round(float(g.max())) for g in groups]
    full, six = (round(float(x)) for x in s["high_event"])
    check(
        f"computed falls: score {full}, {six} with the six radars that have other nights; {np.size(groups):,}"
        f" control sets, a third each: at most {most[0]} earlier, {most[1]} turned, {most[2]} on other"
        " nights",
        (full, six, most, np.size(groups)) == (235, 179, [38, 75, 25], 60000),
    )
    e = np.concatenate([event["KTWX"], event["KINX"]])
    s = along_track(e["latitude"])
    check(
        f"the {len(s)} echoes on the two lines lie {s.min():.0f} to {s.max():.0f} km down the track",
        (len(s), round(s.min()), round(s.max())) == (126, 45, 482),
    )
    others = [night[:4] for night in high if night.endswith(NIGHT) and night[:4] not in event]
    score = max(line_score(radar, high[f"{radar}_{NIGHT}"][0], BREAKUP)[0] for radar in others)
    near = {radar: (distance_from(radar, e) < 100).sum() for radar in others}
    city, q = near.pop("KTLX"), high[f"KTLX_{NIGHT}"][0]
    dt = q["time"] - BREAKUP
    x = east_of_track(q["latitude"], q["longitude"]) - 0.020 * dt
    seen = ((np.abs(x) < 5) & (dt > 120) & (dt < 2160)).sum()
    check(
        f"the {len(others)} other radars score at most {score:.0f}; {city} of the {len(e)} echoes lie within "
        f"100 km of Oklahoma City, which recorded {seen} on the line, {sum(near.values())} within 100 km of "
        "the others",
        (len(others), round(score), city, seen, sum(near.values())) == (6, 3, 14, 0, 0),
    )
    return event


# ---------------------------------------------------------------- Section 4


def drift(e, start=BREAKUP, turned=0):
    """Distance in km from the line that Topeka and Tulsa gave, moving at 20 m/s. Nothing is fitted here."""
    latitude, longitude = position("KEAX", e["ground"], e["bearing"] - turned)
    dt = e["time"] - start
    x = east_of_track(latitude, longitude) - 0.020 * dt
    return np.where((dt > 1080) & (dt < 6300) & (latitude > 37.6), x, 1e6)


def section_kansas_city(archive):
    print("\nSection 4. Forecast and observation at Kansas City")
    names = [name[:15] for name in archive.files if name.endswith("_cells")]
    nights = {name[5:]: echoes(archive, name, 1.5, 20, 160) for name in names}
    nights = {day: (moving(e), turns) for day, (e, turns) in nights.items()}
    e, turns = nights[NIGHT]
    scans = {clock(t): n for n, t in scan_starts(turns).items()}
    table = []
    for r in rows("kansas_city_forecast.csv"):
        q = e[(e["scan"] == scans[r["scan_start_utc"]]) & (e["height"] > 2)]
        x = np.abs(drift(q))
        on, beside = (x < 8).sum(), ((x >= 8) & (x < 32)).sum() / 3
        height = np.median(q["height"][x < 8])
        table.append((r["scan_start_utc"], int(r["echoes"]), on, beside, float(r["height_km"]), height))
    check(
        "echoes above 2 km by scan, forecast, seen on the line and mean of the strips beside it: "
        + ", ".join(f"{t} {n} {on} {b:.0f}" for t, n, on, b, _, _ in table),
        [(row[2], round(row[3])) for row in table]
        == [(2, 1), (3, 2), (10, 2), (26, 3), (69, 3), (96, 8), (98, 5), (24, 4), (1, 3)],
    )
    apart = max(abs(row[4] - round(row[5], 1)) for row in table if row[2] >= 10)
    check(
        "their median height in km, forecast and seen: "
        + ", ".join(f"{t} {h:.1f} {g:.1f}" for t, _, _, _, h, g in table)
        + f"; at most {apart:.1f} apart in scans with ten or more",
        [round(row[5], 1) for row in table] == [7.0, 8.8, 6.6, 5.5, 4.1, 3.2, 2.6, 2.2, 2.2]
        and round(apart, 1) == 0.9,
    )
    forecast, on, beside = (sum(row[i] for row in table) for i in (1, 2, 3))
    check(
        f"in all {forecast} forecast, {on} on the line, {beside:.0f} beside it, difference {on - beside:.0f}",
        (forecast, on, round(beside), round(on - beside)) == (147, 329, 31, 298),
    )

    s = np.load(DATA / "control_scores.npz")
    score = round(float(s["kansas_city_event"][0]))
    _, wet, rain = s["kansas_city_rain"].T
    groups = [s["kansas_city_" + name] for name in ("earlier", "other_directions", "other_nights")]
    most = [round(float(g.max())) for g in groups]
    check(
        f"score {score}; {np.size(groups):,} control sets, a third each: at most {most[0]} earlier, {most[1]}"
        f" turned, {most[2]} on 21 and 25 January; {wet.sum():.0f} on two nights with rain: at most"
        f" {rain.max():.0f}",
        (score, most, np.size(groups), wet.sum(), rain.max()) == (52, [17, 8, 23], 15000, 6000, 35),
    )
    separate = {"control": [], "tuning": []}
    for r in rows("kansas_city_stretches.csv"):
        if r["used_as"] in separate:
            separate[r["used_as"]].append(float(r["highest_score_any_direction"]))
    most = {use: (len(x), round(max(x))) for use, x in separate.items()}
    check(
        "{} separate stretches of 80 minutes: at most {} in any direction; ".format(*most["control"])
        + "{} of 23 January, which served to set up the test: at most {}".format(*most["tuning"]),
        most == {"control": (16, 17), "tuning": (5, 20)},
    )

    def count(q, start=BREAKUP, turned=0):
        return excess(drift(q[q["time"] > start + 2160], start, turned), 8)

    turned = [count(e, BREAKUP, a) for a in range(40, 321, 2)]
    starts = range(29640, 34560, 300)
    other = {d: [count(q, t, a) for t in starts for a in range(0, 360, 10)] for d, (q, _) in nights.items()}
    quiet, showers = other["1997-01-21"] + other["1997-01-25"], other["1997-01-17"]
    late = e[e["time"] > BREAKUP + 2160]
    line = late[np.abs(drift(late)) < 8]
    check(
        f"above 1.5 km {len(line)} echoes on the line, {count(e):.0f} more than in the strips beside it",
        (len(line), round(count(e))) == (445, 380),
    )
    check(
        f"the same count at most {max(turned):.0f} in {len(turned)} other directions, {max(quiet):.0f} in "
        f"{len(quiet)} control sets of 21 and 25 January, {max(showers):.0f} in {len(showers)} of 17 January",
        [round(max(x)) for x in (turned, quiet, showers)] == [21, 44, 112]
        and [len(x) for x in (turned, quiet, showers)] == [141, 1224, 612],
    )
    whole = [
        (float(r["highest_difference"]), int(r["highest_on_a_line"]), r["date"])
        for r in rows("kansas_city_nights.csv")
    ]
    check(
        f"longer recordings of {len(whole)} nights: difference at most {max(whole)[0]:.0f} (on "
        f"{max(whole)[2]}), number on a line at most {max(n for _, n, _ in whole)}",
        (len(whole), round(max(whole)[0]), max(n for _, n, _ in whole)) == (7, 172, 466),
    )
    near = late[drift(late) < 1e5]
    speed, start, on = free_line(near)
    early = (BREAKUP - start[0]) / 60
    mean = np.median(east_of_track(line["latitude"], line["longitude"]) / (line["time"] - BREAKUP)) * 1000
    check(
        f"best line of any speed and start: {speed:.0f} m/s, {on.sum()} echoes, leaves the track at "
        f"{clock(start[0])}, {early:.0f} minutes early; mean speed since the break-up {mean:.0f} m/s",
        (round(speed), on.sum(), round(early), round(mean), clock(start[0])) == (19, 501, 9, 21, "09:27"),
    )
    t, x = near["time"][on] - BREAKUP, east_of_track(near["latitude"], near["longitude"])[on]
    slowing = np.column_stack([t, t**2])
    path = np.linalg.lstsq(slowing, x, rcond=None)[0]
    first, last = (1000 * (path[0] + 2 * path[1] * s) for s in (0, 5400))
    scatter = [np.std(x - np.polyval(np.polyfit(t, x, 1), t)), np.std(x - slowing @ path)]
    check(
        f"a path from the track at the break-up that slows down evenly, {first:.0f} m/s then and {last:.0f}"
        f" m/s after 90 minutes: scatter {scatter[1]:.1f} km, straight line {scatter[0]:.1f} km",
        (round(first), round(last), *(round(s, 1) for s in scatter)) == (23, 18, 3.0, 3.0),
    )
    return e, line


# ---------------------------------------------------------------- Section 5

BALLOONS = {}  # station: height in km, wind toward the east and toward the north in m/s
for r in rows("balloons_1997-01-22.csv"):
    speed, toward = float(r["speed_m_s"]), np.radians(float(r["from_degrees"]) + 180)
    level = (float(r["height_m"]) / 1000, speed * np.sin(toward), speed * np.cos(toward))
    BALLOONS.setdefault(r["station"], []).append(level)
BALLOONS = {station: np.array(sorted(profile)).T for station, profile in BALLOONS.items()}
LAYERS = {  # limits of the layers in km, and the wind toward the east in m/s as shown in Figure 2
    "Kansas City": ((1.5, 2, 2.5, 3, 4, 5, 6, 7, 10), (12, 15, 16, 17, 19, 21, 22, 21)),
    "Topeka": ((13, 17, 24), (20, 17)),
    "Tulsa": ((9, 10, 11, 12, 13, 14, 16, 18, 24), (58, 61, 43, 39, 32, 29, 20, 11)),
}


def misfit(e, wind, sinking):
    """Measured radial speed less that of a piece in this wind, folded like the speeds of the radar."""
    b, up = np.radians(e["bearing"]), np.radians(e["elevation"])
    expected = (wind[0] * np.sin(b) + wind[1] * np.cos(b)) * np.cos(up) - sinking * np.sin(up)
    return np.abs((e["speed"] - expected + e["folding"]) % (2 * e["folding"]) - e["folding"])


def wind_from_echoes(e, sinking, fastest=80):
    """The one wind that fits the speeds best, toward east and north, with the range of the east part.

    The pieces are taken to sink at 3 m/s over Kansas City and at 6 m/s over Topeka and Tulsa. A misfit above
    6 m/s counts as 6 m/s, so that a few wrong speeds do not move the wind."""
    wind = np.array(np.meshgrid(np.arange(-10.0, fastest + 1), np.arange(-30.0, 31))).reshape(2, -1)
    cost = np.minimum(misfit(e, wind[:, :, None], sinking), 6)
    best = wind[:, cost.mean(1).argmin()]
    near = np.abs(wind[0] - best[0]) < 20  # the others repeat this solution, folded
    weight = np.random.default_rng(1).multinomial(len(e), np.full(len(e), 1 / len(e)), 400).T
    return best, np.percentile(wind[0, near][np.dot(cost[near], weight).argmin(0)], [5, 95])


def section_wind(archive, event, line):
    print("\nSection 5.1. Wind")
    e = moving(echoes(archive, "KINX_" + NIGHT, 9, 30, 150)[0])
    dt = e["time"] - BREAKUP
    x = east_of_track(e["latitude"], e["longitude"]) - 0.020 * dt
    tulsa = e[(dt > 120) & (dt < 2160) & (x > -9) & (x < 26) & (e["latitude"] > 34.9)]
    folding = 2 * np.concatenate([line["folding"], event["KTWX"]["folding"], tulsa["folding"]])
    folding = folding[folding > 0]
    check(
        f"radial speeds known up to a multiple of {folding.min():.0f} to {folding.max():.0f} m/s",
        (round(folding.min()), round(folding.max())) == (53, 67),
    )
    profile, faster = [], []
    for place, e, sinking, stations in (
        ("Kansas City", line, 3, ("KTOP", "KSGF")),
        ("Topeka", event["KTWX"], 6, ("KTOP", "KSGF")),
        ("Tulsa", tulsa, 6, ("KOUN", "KSGF")),
    ):
        e = e[np.isfinite(e["speed"])]
        limits, winds = LAYERS[place]
        for low, high, printed in zip(limits, limits[1:], winds):
            q = e[(e["height"] >= low) & (e["height"] < high)]
            wind, spread = wind_from_echoes(q, sinking)
            height, close = np.median(q["height"]), (misfit(q, wind, sinking) < 3).sum()
            one, two = (np.interp(height, *BALLOONS[s][:2]) for s in stations)
            agrees = min(one, two) - 4 < wind[0] < max(one, two) + 4
            check(
                f"{place}, {low} to {high} km: {len(q)} echoes, median height {height:.1f} km, eastward wind "
                f"{wind[0]:.0f} m/s, {close} speeds within 3 m/s of it; balloons {one:.0f} and {two:.0f}",
                round(wind[0]) == printed
                and agrees == (low != 11)
                and (low != 11 or (close, len(q)) == (15, 41)),
            )
            profile.append((place, height, wind[0], *spread))
            wide = wind_from_echoes(q, sinking, 120)[0][0]
            if wide != wind[0]:
                faster.append((place, low, len(q), wide))
        if place != "Tulsa":
            topeka = [np.interp(e["height"], *BALLOONS["KTOP"][[0, i]]) for i in (1, 2)]
            close, random = (misfit(e, topeka, sinking) < 6).sum(), np.sum(6 / e["folding"])
            printed = {"Kansas City": (350, 238, 75.8), "Topeka": (23, 20, 4.2)}[place]
            check(
                f"{place}: {close} of {len(e)} speeds within 6 m/s of the wind above Topeka, {random:.0f} "
                "expected for random speeds",
                (len(e), close, round(random, 1)) == printed,
            )
    check(
        "layers in which a wind above 80 m/s would fit better: "
        + ", ".join(f"{place} from {low} km, {n} speeds, {wide:.0f} m/s" for place, low, n, wide in faster),
        faster == [("Topeka", 17, 11, 87)],
    )
    return profile


RELEASE = np.arange(-60, 81, 2.0)  # s after the published break-up
RATIO = np.geomspace(0.1, 20, 24)  # mass over drag area in kg/m2
ALTITUDE = np.arange(0, 90, 5)  # km; below, the density of the U.S. Standard Atmosphere 1976 in kg/m3
DENSITY = """1.2250 0.73643 0.41351 0.19476 8.8910e-2 4.0084e-2 1.8410e-2 8.4634e-3 3.9957e-3
1.9663e-3 1.0269e-3 5.6810e-4 3.0968e-4 1.6321e-4 8.2829e-5 3.9921e-5 1.8458e-5 8.2196e-6"""


def density(height):
    return np.exp(np.interp(height, ALTITUDE, np.log(np.array(DENSITY.split(), float))))


def fly(state, ratio, step, steps, slow=1):
    """Flight in the vertical plane of the track, with the state in the units of STAGE. The drag coefficient
    at low speed is `slow` times that at high speed."""

    def rates(state):
        _, height, forward, up = state
        radius, speed = 6.371e6 + height, np.hypot(forward, up)
        drag = np.interp(speed, [300, 1500], [1, 1 / slow]) * density(height / 1000) * speed / (2 * ratio)
        weight = 3.986e14 / radius**2 - forward**2 / radius
        return np.array(
            [forward * 6.371e6 / radius, up, -(drag + up / radius) * forward, -drag * up - weight]
        )

    for _ in range(steps):
        a = rates(state)
        b = rates(state + step / 2 * a)
        c = rates(state + step / 2 * b)
        d = rates(state + step * c)
        state = state + step / 6 * (a + 2 * b + 2 * c + d)
    return state


def resting_places(slow=1):
    """Distance down the track and height, in km, of pieces 300 s after they left a heavy body on the path of
    the stage, for every release time and every ratio."""
    stage = np.repeat(np.array(STAGE)[:, None], len(RELEASE), 1)
    stage = fly(stage, 100, RELEASE / 400, 400)
    pieces = fly(np.repeat(stage[:, :, None], len(RATIO), 2), RATIO, 0.1, 3000, slow)
    return pieces[0] / 1000, pieces[1] / 1000


LEVEL = np.arange(0, 85.05, 0.1)
FALL = np.r_[0, np.cumsum(np.sqrt(density(LEVEL[1:] - 0.05) / (2 * 9.81)) * 100)]


def fall_time(height):
    """Time in s from this height to the ground at terminal speed for a ratio of 1 kg/m2."""
    return np.interp(height, LEVEL, FALL)


def release(e, places):
    """Release time in s and ratio in kg/m2 for which place, height and time of an echo agree."""
    s = along_track(e["latitude"])
    ratio = np.array([np.interp(s, a, np.log(RATIO), left=np.nan, right=np.nan) for a in places[0]])
    height = np.array([np.interp(s, a, h) for a, h in zip(*places)])
    arrival = RELEASE[:, None] + 300 + (fall_time(height) - fall_time(e["height"])) * np.exp(-ratio / 2)
    late, found = arrival - (e["time"] - BREAKUP), np.full((2, len(e)), np.nan)
    for i, x in enumerate(late.T):
        ok = np.isfinite(x)
        if ok.any() and x[ok][0] < 0 < x[ok][-1]:
            found[0, i] = np.interp(0, x[ok], RELEASE[ok])
            found[1, i] = np.exp(np.interp(0, x[ok], ratio[ok, i]))
    return found


def section_sinking(event, line):
    print("\nSection 5.2. Sinking")
    tulsa = event["KINX"]
    scans = [tulsa[tulsa["scan"] == n] for n in np.unique(tulsa["scan"])]
    heights = [((np.median(q["time"]) - BREAKUP) / 60, np.median(q["height"])) for q in scans if len(q) >= 5]
    check(
        "Tulsa, minutes after the break-up and median height in km: "
        + ", ".join(f"{m:.0f} {h:.1f}" for m, h in heights),
        [(round(m), round(h, 1)) for m, h in heights]
        == [(6, 20.3), (11, 18.0), (17, 15.5), (22, 15.0), (27, 13.9), (32, 13.5)],
    )
    # Scans with fewer than five echoes are left out here and above. At Kansas City these are one echo at
    # 8.2 km after 39 minutes and four with a median height of 1.6 km after 99 minutes.
    far = line[(line["distance"] > 75) & (line["distance"] < 95)]
    scans = [far[far["scan"] == n] for n in np.unique(far["scan"])]
    heights = [((np.median(q["time"]) - BREAKUP) / 60, np.median(q["height"])) for q in scans if len(q) >= 5]
    sample = np.random.default_rng(2).integers(len(far), size=(2000, len(far)))
    slope = [np.polyfit(far["time"][k], far["height"][k], 1)[0] * -1000 for k in sample]
    slope = np.percentile(slope, [50, 5, 95])
    check(
        "Kansas City at 75 to 95 km, minutes after the break-up and median height in km: "
        + ", ".join(f"{m:.0f} {h:.1f}" for m, h in heights)
        + f"; {slope[0]:.1f} m/s down ({slope[1]:.1f} to {slope[2]:.1f})",
        [(round(m), round(h, 1)) for m, h in heights]
        == [(48, 6.5), (57, 5.3), (65, 4.6), (72, 3.1), (90, 1.5)]
        and [round(x, 1) for x in slope] == [1.6, 1.4, 1.9],
    )
    last = line[line["time"] > BREAKUP + 6000]["height"]
    check(
        f"Kansas City, the {len(last)} last echoes, after 100 to 105 minutes: median height "
        f"{np.median(last):.1f} km",
        (len(last), round(np.median(last), 1)) == (8, 1.7),
    )


def section_release(event):
    print("\nSection 5.3. Moment of release")
    places, times, medians = resting_places(), [], []
    for radar, place, printed in (
        ("KTWX", "Topeka", ([-4, -9, 2], [0.5, 0.4, 1.1])),
        ("KINX", "Tulsa", ([29, 4, 44], [1.6, 0.6, 4.0])),
    ):
        found = release(event[radar], places)
        (t, first, last), (m, low, high) = np.nanpercentile(found, [50, 5, 95], axis=1).T
        check(
            f"{place}: median release {t:.0f} s after the published break-up ({first:.0f} to {last:.0f} s), "
            f"mass per drag area {m:.1f} kg/m2 ({low:.1f} to {high:.1f})",
            ([round(x) for x in (t, first, last)], [round(x, 1) for x in (m, low, high)]) == printed,
        )
        times.extend(found[0])
        medians.append(t)
    moved, moments = [], {-300: [], 300: []}
    for radar, median in zip(("KTWX", "KINX"), medians):
        change = []
        for seconds, found in moments.items():
            e = event[radar].copy()
            e["time"] += seconds
            t = release(e, places)[0]
            found.extend(t)
            change.append(abs(np.nanmedian(t) - median))
        moved.append(max(change))
    span = [np.ptp(np.nanpercentile(t, [5, 95])) for t in (times, *moments.values())]
    check(
        f"with all echoes five minutes earlier or later the median moves by at most {moved[0]:.0f} s at "
        f"Topeka and {moved[1]:.0f} s at Tulsa, and nine tenths of all moments span {span[1]:.0f} and "
        f"{span[2]:.0f} s instead of {span[0]:.0f} s",
        ([round(x) for x in moved], round(min(span[1:]))) == ([5, 17], 49),
    )
    t = np.array(times)
    once, minute = (np.abs(t) <= 10).sum(), ((t >= -10) & (t <= 50)).sum()
    check(
        f"{once} of {len(t)} echoes fit a release within 10 s of the published break-up, {minute} one between"
        f" 10 s before and 50 s after it, {np.isnan(t).sum()} fit none",
        (once, len(t), minute, np.isnan(t).sum()) == (33, 126, 120, 2),
    )
    for slow, word, printed in ((0.5, "half", (1, 37)), (2, "twice", (-12, 16))):
        places = resting_places(slow)
        values = tuple(round(np.nanmedian(release(event[radar], places)[0])) for radar in ("KTWX", "KINX"))
        check(
            f"drag coefficient at low speed {word} that at high speed: median release {values[0]} s at "
            f"Topeka, {values[1]} s at Tulsa",
            values == printed,
        )
    stage = fly(np.array(STAGE)[:, None], 100, 0.15, 400)[:, 0] / 1000
    check(
        f"60 s after the break-up a heavy body is {stage[0]:.0f} km down the track and {stage[1]:.0f} km"
        " high",
        (round(stage[0]), round(stage[1])) == (442, 73),
    )


# ---------------------------------------------------------------- Section 6


def cross_section(e):
    """Radar cross-section in cm2 of one object in the middle of the beam that gives the same echo. The
    recorded strength is a mean over 1 km of distance, so the volume is that of 1 km and not of one pulse."""
    wavelength, width, pulse = 0.107, np.radians(0.93), 235.5  # m, width of the beam, m
    reflectivity = np.pi**5 * 0.93 / wavelength**4 * 10 ** (e["strength"] / 10) * 1e-18  # 1/m
    volume = np.pi * (e["distance"] * 1000 * width) ** 2 * 1000 / (8 * np.log(2))  # of a cell of 1 km
    return reflectivity * volume * 1e4


def section_other(archive, event):
    print("\nSection 6. Other explanations")
    larger = [
        len(echoes(archive, f"{radar}_{NIGHT}", 13, 30, 150, n)[0]) for radar in event for n in (6, 1e9)
    ]
    check(
        f"groups of more than six cells above 13 km that night: {larger[1] - larger[0]} at Topeka, "
        f"{larger[3] - larger[2]} at Tulsa",
        larger[0] == larger[1] and larger[2] == larger[3],
    )
    e = np.concatenate([event["KTWX"], event["KINX"]])
    count, top, low = (e["height"] > 13.7).sum(), e["height"].max(), e["elevation"].min()
    check(
        f"{count} echoes above 13.7 km, highest {top:.1f} km; the lowest beam points {low:.1f} degrees up",
        (count, round(top, 1), round(low, 1)) == (113, 23.5, 6.2),
    )
    size = np.percentile(cross_section(e[np.isfinite(e["strength"])]), [50, 5, 95])
    check(
        f"median echo as strong as one object of {size[0]:.0f} cm2 (range {size[1]:.0f} to {size[2]:.0f})",
        [round(x) for x in size] == [7, 2, 29],
    )
    chance = np.array([float(r["chance_of_echo"]) for r in rows("heavy_pieces.csv")])
    none = np.prod(1 - chance)
    check(
        f"heavy pieces: {len(chance)} crossings of a beam, {chance.sum():.1f} echoes expected, none in one of"
        f" {1 / none:.0f} such cases",
        (len(chance), round(chance.sum(), 1), round(none, 2)) == (42, 1.3, 0.25),
    )


# ---------------------------------------------------------------- Figures


def figures(event, late, profile):
    import logging

    import matplotlib

    matplotlib.use("Agg")
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    import matplotlib.pyplot as plt

    ink, warm, grey, pale = "#173757", "#c8501e", "#6b6b6b", "#c9c9c9"
    colours = {"Tulsa": ink, "Topeka": warm, "Kansas City": grey}
    plt.rcParams.update(
        {
            "font.family": "cmr10",
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
            "font.size": 9.5,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
        }
    )

    def save(fig, name):
        (HERE / "figures").mkdir(exist_ok=True)
        empty = {"CreationDate": None, "Creator": None, "Producer": None}
        fig.savefig(HERE / "figures" / name, bbox_inches="tight", pad_inches=0.03, metadata=empty)
        print(f"figures/{name} written")

    def minutes(e):
        return (e["time"] - BREAKUP) / 60

    def east(e):
        return east_of_track(e["latitude"], e["longitude"])

    late = late[(late["latitude"] > 37.6) & (minutes(late) > 18) & (minutes(late) < 105)]
    on = np.abs(drift(late)) < 8
    fig = plt.figure(figsize=(5.84, 3.6))
    a = fig.add_axes([0, 0, 0.42, 1])
    b = fig.add_axes([0.57, 0.565, 0.43, 0.435])
    c = fig.add_axes([0.57, 0, 0.43, 0.435])
    for x, y in (((-99, -94.6), (37, 37)), ((-99, -95.3), (40, 40)), ((-94.6, -94.6), (36.5, 39.1))):
        a.plot(x, y, color=pale, lw=0.8, zorder=0)
    a.text(-97.5, 37.06, "Kansas", fontsize=8.5, color=grey)
    a.text(-97.5, 36.94, "Oklahoma", fontsize=8.5, color=grey, va="top")
    a.plot(TRACK[:, 1], TRACK[:, 0], color="black", lw=0.8)
    a.plot(TRACK[-1, 1], TRACK[-1, 0], "*", ms=9, color="black")
    b.plot(minutes(late[~on]), east(late[~on]), "o", ms=1.4, mew=0, color=pale)
    for place, e, size, radar, step in (
        ("Tulsa", event["KINX"], 2.4, "KINX", 0.13),
        ("Topeka", event["KTWX"], 2.4, "KTWX", -0.13),
        ("Kansas City", late[on], 1.6, "KEAX", 0.13),
    ):
        mark = {"marker": "o", "ls": "", "ms": size, "mew": 0, "color": colours[place]}
        a.plot(e["longitude"], e["latitude"], **mark)
        b.plot(minutes(e), east(e), label=place, **mark)
        c.plot(minutes(e), e["height"], **mark)
        latitude, longitude, _ = RADARS[radar]
        a.plot(longitude, latitude, "^", ms=5.5, mew=0, color=colours[place])
        side = "left" if step > 0 else "right"
        name = place.replace(" ", "\n")
        a.text(longitude + step, latitude, name, ha=side, va="center", fontsize=8.5, linespacing=1.05)
    a.set(xlim=(-97.6, -93.4), ylim=(35.1, 40.2), xticks=(-97, -96, -95, -94), yticks=range(36, 41))
    a.set_xticklabels([rf"{n}$\degree$W" for n in (97, 96, 95, 94)])
    a.set_yticklabels([rf"{n}$\degree$N" for n in range(36, 41)])
    a.set_aspect(1 / np.cos(np.radians(37.6)), anchor="NW")
    b.set(xlim=(0, 106), ylim=(-45, 160), xticks=range(0, 101, 20), yticks=range(0, 151, 50))
    b.set_ylabel("km east of the track")
    b.tick_params(labelbottom=False)
    tight = {"handletextpad": 0, "columnspacing": 0.5, "borderpad": 0}
    b.legend(loc="lower right", ncol=3, frameon=False, fontsize=8.5, **tight)
    rest = resting_places()[1][np.flatnonzero(RELEASE == 0)[0]]
    level = np.linspace(0, 25, 101)
    for ratio, y in ((0.3, 10.5), (1, 8), (3, 10)):
        arrival = 300 + (fall_time(np.interp(ratio, RATIO, rest)) - fall_time(level)) / np.sqrt(ratio)
        c.plot(arrival / 60, level, color="black", lw=0.7, zorder=0)
        c.text(np.interp(y, level, arrival / 60) - 4, y, f"{ratio}", ha="right", va="center", fontsize=8.5)
    c.set(xlim=(0, 106), ylim=(0, 25), xticks=range(0, 101, 20), yticks=range(0, 26, 5))
    c.set(xlabel="minutes after the break-up", ylabel="height (km)")
    for axis, title in ((a, "(a) Map"), (b, "(b) Drift"), (c, "(c) Height")):
        axis.set_title(title, loc="left", fontsize=9.5)
    for axis in (b, c):
        axis.spines[["top", "right"]].set_visible(False)
    print()
    save(fig, "echoes.pdf")

    fig, (a, b) = plt.subplots(1, 2, figsize=(5.8, 2.3), sharey=True, gridspec_kw={"wspace": 0.1})
    fig.subplots_adjust(0, 0, 1, 1)
    for axis, title, *balloons in (
        (a, "(a) Kansas", ("KTOP", "Topeka", 21, 11.5, "right"), ("KSGF", "Springfield", 37, 13.2, "left")),
        (b, "(b) Oklahoma", ("KOUN", "Norman", 53, 7.5, "left"), ("KSGF", "Springfield", 21, 7.5, "right")),
    ):
        for (station, name, x, y, side), dashes in zip(balloons, ("-", (0, (4, 2)))):
            axis.plot(BALLOONS[station][1], BALLOONS[station][0], color="black", lw=0.7, ls=dashes)
            axis.text(x, y, name, ha=side, va="center", fontsize=8.5)
        for place, height, wind, low, top in profile:
            if (place == "Tulsa") == (axis is b):
                axis.plot((low, top), (height, height), color=colours[place], lw=1.2)
                axis.plot(
                    wind, height, "D" if place == "Topeka" else "o", ms=4.5, mew=0, color=colours[place]
                )
        axis.set(xlim=(-3, 72), ylim=(0, 22), xticks=range(0, 71, 10), yticks=range(0, 21, 5))
        axis.set_xlabel("wind toward the east (m/s)")
        axis.set_title(title, loc="left", fontsize=9.5)
        axis.spines[["top", "right"]].set_visible(False)
    a.set_ylabel("height (km)")
    save(fig, "wind.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--figures", action="store_true", help="redraw the figures")
    arguments = parser.parse_args()
    archive = np.load(DATA / "high_echoes_1997-01.npz")
    nights = sorted(name[:-6] for name in archive.files if name.endswith("_cells"))
    high = {night: echoes(archive, night, 13, 30, 150) for night in nights}
    kansas_city = np.load(DATA / "kansas_city_echoes_1997-01.npz")
    section_data(archive, kansas_city, high)
    event = section_high({night: (moving(e), turns) for night, (e, turns) in high.items()})
    late, line = section_kansas_city(kansas_city)
    profile = section_wind(archive, event, line)
    section_sinking(event, line)
    section_release(event)
    section_other(archive, event)
    if arguments.figures:
        figures(event, late, profile)
    failed = results.count(False)
    print(f"\n{len(results) - failed} of {len(results)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
