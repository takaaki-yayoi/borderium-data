#!/usr/bin/env python3
"""アプリと同じ砂粒のデータから、アプリアイコン用の地球を描く。

使い方:
    .venv/bin/python -I render_icon.py --year 1948 --lat 20 --lon 45 --out icon.png

year-1 → year の遷移の途中 (流れている粒がある状態) を、アプリのシェーダーと同じ式で描く。
"""
from __future__ import annotations

import argparse
import json
import struct
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFilter

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "Borderium" / "Resources" / "Data"
K_RADIUS = 1.004


def load():
    xyz = np.frombuffer((DATA / "points.bin").read_bytes(), dtype="<f4").reshape(-1, 3).astype(np.float64)
    raw = (DATA / "transitions.bin").read_bytes()
    assert raw[:4] == b"BDRM"
    _, n, first_year, year_count, total = struct.unpack_from("<5I", raw, 4)
    pos = 24
    counts = np.frombuffer(raw, dtype="<u4", count=year_count - 1, offset=pos).astype(int)
    pos += 4 * (year_count - 1)
    base = np.frombuffer(raw, dtype="<u2", count=n, offset=pos).copy()
    pos += 2 * n + (2 if n % 2 else 0)
    idx = np.frombuffer(raw, dtype="<u4", count=total, offset=pos); pos += 4 * total
    t_from = np.frombuffer(raw, dtype="<u2", count=total, offset=pos); pos += 2 * total + (2 if total % 2 else 0)
    t_to = np.frombuffer(raw, dtype="<u2", count=total, offset=pos); pos += 2 * total + (2 if total % 2 else 0)
    fwd = np.frombuffer(raw, dtype="<i4", count=total, offset=pos)
    meta = json.loads((DATA / "countries.json").read_text())
    palette = np.array([c["color"] for c in meta["countries"]])
    offsets = np.concatenate([[0], np.cumsum(counts)])
    return xyz, base, first_year, offsets, idx, t_from, t_to, fwd, palette


def hash11(x: np.ndarray) -> np.ndarray:
    """シェーダーの hash11 と同じではないが、粒ごとに決まった 0..1 の値"""
    x = (x.astype(np.uint64) * np.uint64(2654435761)) & np.uint64(0xFFFFFFFF)
    x ^= x >> np.uint64(15)
    x = (x * np.uint64(2246822519)) & np.uint64(0xFFFFFFFF)
    x ^= x >> np.uint64(13)
    return (x & np.uint64(0xFFFFFF)).astype(np.float64) / float(0xFFFFFF)


def slerp(a, b, t):
    d = np.clip((a * b).sum(1), -1, 1)
    w = np.arccos(d)[:, None]
    s = np.sin(w)
    s = np.where(s < 1e-6, 1, s)
    out = np.where(w < 1e-4, a + (b - a) * t[:, None],
                   (np.sin((1 - t[:, None]) * w) * a + np.sin(t[:, None] * w) * b) / s)
    return out / np.linalg.norm(out, axis=1, keepdims=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, default=1948, help="year-1 → year の遷移の途中を描く")
    ap.add_argument("--lat", type=float, default=20)
    ap.add_argument("--lon", type=float, default=45)
    ap.add_argument("--fill", type=float, default=0.86, help="画像の幅に対する地球の直径")
    ap.add_argument("--flow", type=float, default=0.55, help="変化する粒のうち、飛んでいる途中の割合")
    ap.add_argument("--grain", type=float, default=1.0, help="粒の大きさの倍率")
    ap.add_argument("--sat", type=float, default=1.25, help="色の彩度の倍率")
    ap.add_argument("--stride", type=float, default=1.0, help="粒を 1/stride に間引いて、そのぶん大きく描く")
    ap.add_argument("--arc", type=str, default="",
                    help="流れの帯 'lat1,lon1,lat2,lon2': 1 の国の粒が 2 へ弧を描いて流れる")
    ap.add_argument("--arc-height", type=float, default=0.25, help="弧の高さ (地球の半径に対して)")
    ap.add_argument("--arc-count", type=int, default=260, help="弧の粒の数")
    ap.add_argument("--arc-width", type=float, default=0.035, help="弧の太さ (rad)")
    ap.add_argument("--offset", type=str, default="0,0", help="地球の中心をずらす 'x,y' (画像の幅に対する割合、右・上が正)")
    ap.add_argument("--size", type=int, default=1024)
    ap.add_argument("--out", type=Path, default=Path("icon.png"))
    a = ap.parse_args()

    xyz, owners, first_year, offsets, idx, t_from, t_to, fwd, palette = load()
    k = a.year - first_year - 1  # 遷移 k: year-1 → year
    for j in range(k):
        sl = slice(offsets[j], offsets[j + 1])
        owners[idx[sl]] = t_to[sl]

    n = len(xyz)
    pos = xyz * K_RADIUS
    color_owner = owners.astype(int).copy()
    glow = np.zeros(n)
    size = np.ones(n)
    alpha = np.ones(n)

    # 遷移の途中: 一部の粒は飛んでいて、残りは出発前か到着済み (--flow 0 なら year の状態)
    sl = slice(offsets[k], offsets[k + 1])
    if a.flow <= 0:
        color_owner[idx[sl]] = t_to[sl]
        sl = slice(0, 0)
    gi, to, src = idx[sl].astype(int), t_to[sl].astype(int), fwd[sl]
    h = hash11(gi)
    phase = h * (1 + a.flow) - a.flow * 0.5  # <0: 到着済み, 0..1: 飛行中, >1: 出発前
    phase = 1.0 - phase
    arrived = phase >= 1
    moving = (phase > 0) & (phase < 1)
    color_owner[gi[arrived | moving]] = to[arrived | moving]
    m = np.where(moving)[0]
    x = phase[m]
    e = x * x * (3 - 2 * x)
    home = xyz[gi[m]]
    flow = src[m] >= 0
    p = np.empty((len(m), 3))
    if flow.any():
        f = xyz[src[m][flow]]
        dirv = slerp(f, home[flow], e[flow])
        ang = np.arccos(np.clip((f * home[flow]).sum(1), -1, 1))
        lift = np.sin(np.pi * e[flow]) * (0.012 + 0.35 * ang)
        p[flow] = dirv * (K_RADIUS + lift)[:, None]
        glow[gi[m][flow]] = 0.6 * np.sin(np.pi * x[flow])
        size[gi[m][flow]] = 1 + 0.4 * np.sin(np.pi * x[flow])
    if (~flow).any():
        hh = hash11(gi[m][~flow] + 7)
        side = np.cross(home[~flow], np.stack([0.3 * hh, np.ones_like(hh), 0.2 * np.ones_like(hh)], 1))
        side /= np.linalg.norm(side, axis=1, keepdims=True)
        start = home[~flow] * (K_RADIUS + 0.35 + 0.25 * hh)[:, None] + side * (0.08 * (hh - 0.5))[:, None]
        xf = x[~flow]
        p[~flow] = start + (home[~flow] * K_RADIUS - start) * (xf * xf)[:, None]
        alpha[gi[m][~flow]] = np.clip(xf / 0.25, 0, 1)
        glow[gi[m][~flow]] = 0.5 * (1 - xf)
        size[gi[m][~flow]] = 1 + 0.3 * (1 - xf)
    pos[gi[m]] = p

    # 間引き: 残す粒だけにする
    keep = hash11(np.arange(n) + 99) < 1.0 / a.stride
    land_n = int(keep.sum())

    # 流れの帯: 1 の地点の国の色の粒が、弧を描いて 2 へ向かう
    if a.arc:
        la1, lo1, la2, lo2 = (np.radians(float(v)) for v in a.arc.split(","))
        def unit(la_, lo_):
            return np.array([np.cos(la_) * np.sin(lo_), np.sin(la_), np.cos(la_) * np.cos(lo_)])
        A, B = unit(la1, lo1), unit(la2, lo2)
        src_owner = int(color_owner[np.argmax(xyz @ A)])
        c_ = a.arc_count
        rng = np.random.default_rng(7)
        t = np.sort(rng.uniform(0, 1, c_) ** 0.85)
        dirv = slerp(np.repeat(A[None], c_, 0), np.repeat(B[None], c_, 0), t)
        # 帯の幅: 進行方向に垂直に少しばらつかせる (出発直後と着地前は細く)
        side = np.cross(dirv, np.cross(A, B))
        side /= np.linalg.norm(side, axis=1, keepdims=True)
        spread = rng.normal(0, 1, c_) * a.arc_width * (0.35 + 0.65 * np.sin(np.pi * t))
        dirv = dirv + side * spread[:, None]
        dirv /= np.linalg.norm(dirv, axis=1, keepdims=True)
        hgt = K_RADIUS + np.sin(np.pi * t) * a.arc_height + rng.normal(0, 0.01, c_) * np.sin(np.pi * t)
        pos = np.concatenate([pos, dirv * hgt[:, None]])
        color_owner = np.concatenate([color_owner, np.full(c_, src_owner)])
        glow = np.concatenate([glow, 0.35 + 0.4 * np.sin(np.pi * t)])
        size = np.concatenate([size, 1.15 + 0.35 * np.sin(np.pi * t)])
        alpha = np.concatenate([alpha, np.ones(c_)])
        keep = np.concatenate([keep, np.ones(c_, bool)])
        n += c_

    # カメラ (正射影)。lon = atan2(x, z), lat = asin(y)
    la, lo = np.radians(a.lat), np.radians(a.lon)
    fw = np.array([np.cos(la) * np.sin(lo), np.sin(la), np.cos(la) * np.cos(lo)])
    east = np.array([np.cos(lo), 0, -np.sin(lo)])
    north = np.cross(fw, east)

    S = a.size * 2  # 2倍で描いて縮める
    R = S * a.fill / 2
    ox, oy = (float(v) for v in a.offset.split(","))
    cx, cy = S / 2 + ox * S, S / 2 - oy * S
    img = np.zeros((S, S, 3))
    img[:] = (0.012, 0.016, 0.035)

    yy, xx = np.mgrid[0:S, 0:S].astype(np.float64)
    u = (xx + 0.5 - cx) / R
    v = (yy + 0.5 - cy) / R
    r2 = u * u + v * v
    # 光の輪 (球の外側)
    rr = np.sqrt(r2)
    halo = np.clip(1 - (rr - 1) / 0.12, 0, 1) ** 3 * (rr > 1) * 0.55
    img += np.array([0.25, 0.45, 0.9])[None, None] * halo[..., None]
    # 海
    inside = r2 <= 1
    ndv = np.sqrt(np.clip(1 - r2, 0, 1))
    deep, shallow = np.array([0.010, 0.020, 0.045]), np.array([0.025, 0.060, 0.115])
    ocean = deep + (shallow - deep) * ndv[..., None]
    ocean += np.array([0.10, 0.22, 0.45]) * ((1 - ndv) ** 3 * 0.9)[..., None]
    img = np.where(inside[..., None], ocean, img)

    # 粒: 奥から順に描く
    sx = pos @ east
    sy = pos @ north
    depth = pos @ fw
    nrm = pos / np.linalg.norm(pos, axis=1, keepdims=True)
    facing = np.clip(nrm @ fw, 0, 1)
    vis = ((depth > 0) | (sx * sx + sy * sy > K_RADIUS ** 2)) & keep
    base = palette[color_owner]
    # 色を少し鮮やかに
    gray = base.mean(1, keepdims=True)
    base = np.clip(gray + (base - gray) * a.sat, 0, 1)
    jit = 0.72 + 0.5 * hash11(np.arange(n) + 1013904223)
    col = base * jit[:, None] + glow[:, None] * (base * 0.6 + 0.25)
    col *= (0.35 + 0.65 * np.sqrt(facing))[:, None]
    col = np.clip(col, 0, 1)

    spacing = np.sqrt(4 * np.pi * 0.29 / land_n)  # 陸の面積 / 粒の数 から見た粒の間隔 (rad)
    rad = float(R * spacing * 1.7 / 2 * a.grain)

    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    layer = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    dr = ImageDraw.Draw(layer)
    order = np.argsort(depth)
    for i in order:
        if not vis[i] or alpha[i] <= 0.01:
            continue
        x0, y0 = cx + sx[i] * R, cy - sy[i] * R
        rr_ = rad * size[i]
        c = tuple(int(c * 255) for c in col[i]) + (int(alpha[i] * 255),)
        dr.ellipse([x0 - rr_, y0 - rr_, x0 + rr_, y0 + rr_], fill=c)
    # 飛んでいる粒にうっすら光
    glow_layer = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    gd = ImageDraw.Draw(glow_layer)
    for i in np.where(glow > 0.05)[0]:
        if not vis[i]:
            continue
        x0, y0 = cx + sx[i] * R, cy - sy[i] * R
        rr_ = rad * 3
        c = tuple(int(c * 255) for c in col[i]) + (int(90 * glow[i]),)
        gd.ellipse([x0 - rr_, y0 - rr_, x0 + rr_, y0 + rr_], fill=c)
    glow_layer = glow_layer.filter(ImageFilter.GaussianBlur(rad * 2))
    im = im.convert("RGBA")
    im.alpha_composite(glow_layer)
    im.alpha_composite(layer)
    im = im.convert("RGB").resize((a.size, a.size), Image.LANCZOS)
    im.save(a.out)
    print(f"{a.out}: year {a.year - 1}→{a.year}, {len(m)} grains in flight, {land_n} land grains")


if __name__ == "__main__":
    main()
