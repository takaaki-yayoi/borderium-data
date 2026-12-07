#!/usr/bin/env python3
"""build_data.py の出力から、年ごとの「どこからどこへ」をまとめた events.json を作る。

使い方:
    .venv/bin/python -I build_events.py

events.json:
    {"transitions": [
        {"year": 1948,              # この年の1月1日に、前の年から変わった
         "changed": 3233,           # 変化した粒の数
         "lat": 25.1, "lon": 78.0,  # 変化した場所の中心 (自動再生のカメラ用)
         "pairs": [{"from": 12, "to": 80, "count": 2410, "lat": 23.0, "lon": 79.5}, ...]},
        ...]}
    pairs は粒の多い順。from / to は countries.json のインデックス。
    年を戻すときは from と to を入れ替えて使う。
"""
from __future__ import annotations

import json
import struct
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "Borderium" / "Resources" / "Data"

MAX_PAIRS = 6     # 1つの遷移で残す組の数
MIN_COUNT = 12    # これより少ない粒の組は出さない (約 1.6 万 km² 未満の細かい変化)


def to_lonlat(v: np.ndarray) -> tuple[float, float]:
    v = v / np.linalg.norm(v)
    lat = float(np.degrees(np.arcsin(np.clip(v[1], -1, 1))))
    lon = float(np.degrees(np.arctan2(v[0], v[2])))
    return round(lat, 2), round(lon, 2)


def main():
    xyz = np.frombuffer((OUT / "points.bin").read_bytes(), dtype="<f4").reshape(-1, 3)
    raw = (OUT / "transitions.bin").read_bytes()
    assert raw[:4] == b"BDRM"
    _, n, first_year, year_count, total = struct.unpack_from("<5I", raw, 4)
    pos = 24
    counts = np.frombuffer(raw, dtype="<u4", count=year_count - 1, offset=pos)
    pos += 4 * (year_count - 1)
    pos += 2 * n + (2 if n % 2 else 0)  # 最初の年の所有国 (使わない)
    idx = np.frombuffer(raw, dtype="<u4", count=total, offset=pos); pos += 4 * total
    t_from = np.frombuffer(raw, dtype="<u2", count=total, offset=pos); pos += 2 * total + (2 if total % 2 else 0)
    t_to = np.frombuffer(raw, dtype="<u2", count=total, offset=pos)

    out = []
    off = 0
    for k, c in enumerate(counts.tolist()):
        sl = slice(off, off + c)
        off += c
        if c == 0:
            continue
        gi, fa, tb = idx[sl], t_from[sl], t_to[sl]
        pairs = []
        keys, inv, cnt = np.unique(np.stack([fa, tb], axis=1), axis=0, return_inverse=True, return_counts=True)
        inv = inv.reshape(-1)
        for j in np.argsort(-cnt):
            if cnt[j] < MIN_COUNT or len(pairs) >= MAX_PAIRS:
                break
            lat, lon = to_lonlat(xyz[gi[inv == j]].mean(axis=0))
            pairs.append({"from": int(keys[j][0]), "to": int(keys[j][1]), "count": int(cnt[j]),
                          "lat": lat, "lon": lon})
        if not pairs:
            continue
        # カメラの向け先: 一番大きい組を中心に、近くの組だけ重みを付けて平均する
        main_v = xyz[gi[inv == np.argmax(cnt)]].mean(axis=0)
        main_v /= np.linalg.norm(main_v)
        near = xyz[gi] @ main_v > np.cos(np.radians(30))
        lat, lon = to_lonlat(xyz[gi[near]].mean(axis=0))
        out.append({"year": first_year + k + 1, "changed": int(c), "lat": lat, "lon": lon, "pairs": pairs})

    (OUT / "events.json").write_text(json.dumps({"transitions": out}, ensure_ascii=False, indent=1))
    print(f"events.json: {len(out)} transitions, {(OUT / 'events.json').stat().st_size / 1000:.1f} KB")


if __name__ == "__main__":
    main()
