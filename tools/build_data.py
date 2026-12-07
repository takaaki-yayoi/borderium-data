#!/usr/bin/env python3
"""CShapes 2.0 から、ボーダリウムの砂粒データを作る。

使い方:
    ./fetch_data.sh
    .venv/bin/python -I build_data.py [--n 100000] [--colonies empire|territory]

出力 (../Borderium/Resources/Data/):
    points.bin       砂粒の位置。単位ベクトル Float32×3 × N
    transitions.bin  1886年の所有国 + 年ごとの差分 (後述)
    countries.json   国テーブル (インデックス → コード、名前、存在した年、色)
    events.json      年ごとの「どこからどこへ」(build_events.py が作る)

transitions.bin の形式 (すべてリトルエンディアン):
    char[4]  "BDRM"
    u32      version (=1)
    u32      N (粒の数)
    u32      firstYear
    u32      yearCount
    u32      totalChanges (全遷移の変化した粒の合計)
    u32[yearCount-1]  遷移 k (firstYear+k → firstYear+k+1) で変化した粒の数
    u16[N]   firstYear の所有国インデックス (N が奇数なら 2 バイト詰める)
    u32[total]  変化した粒のインデックス (遷移ごとに連続)
    u16[total]  変化前の所有国 (年 t)
    u16[total]  変化後の所有国 (年 t+1)
    i32[total]  順方向の出発点: 年 t に「変化後の国」に属していた最寄りの粒。-1 は上空から降る
    i32[total]  逆方向の出発点: 年 t+1 に「変化前の国」に属していた最寄りの粒。-1 は上空から降る
    (u16 の配列は、長さが奇数なら 2 バイト詰めて 4 バイト境界に揃える)

年ごとの所有国の配列をそのまま全部持つと 134年 × N × 2 バイト (N=10万で約 27MB) になる。
変化する粒はわずかなので、最初の年と差分だけを持ち、アプリ側で復元する。
"""
from __future__ import annotations

import argparse
import colorsys
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np
import shapely
from scipy.spatial import cKDTree
from shapely.geometry import MultiPolygon, Polygon

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "cshapes_2_gw.topojson"
OUT = HERE.parent / "Borderium" / "Resources" / "Data"

FIRST_YEAR = 1886
LAST_YEAR = 2019
UNCLAIMED = 0  # 無所属 (どの領域にも属さない)

# 出発点が遠すぎるとき (大圏距離, 度) は、地球を半周する弧にせず上空から降らせる
MAX_FLOW_DEG = 35.0


# ---------------------------------------------------------------- TopoJSON
def load_topojson(path: Path):
    topo = json.loads(path.read_text())
    tf = topo.get("transform")
    arcs = []
    for arc in topo["arcs"]:
        a = np.array(arc, dtype=np.float64)
        if tf:  # 量子化されている場合はデルタ符号を戻す
            a = np.cumsum(a, axis=0) * tf["scale"] + tf["translate"]
        arcs.append(a)

    def ring(idx_list):
        parts = []
        for i in idx_list:
            a = arcs[i] if i >= 0 else arcs[~i][::-1]
            parts.append(a if not parts else a[1:])
        return np.concatenate(parts)

    def polygon(rings):
        rs = [ring(r) for r in rings]
        return Polygon(rs[0], rs[1:])

    feats = []
    for g in next(iter(topo["objects"].values()))["geometries"]:
        if g["type"] == "Polygon":
            geom = polygon(g["arcs"])
        elif g["type"] == "MultiPolygon":
            geom = MultiPolygon([polygon(p) for p in g["arcs"]])
        else:
            continue
        geom = shapely.make_valid(geom)
        feats.append((geom, g["properties"]))
    return feats


def display_code(p: dict, mode: str) -> int:
    """その領域を何色で塗るか (どの国の砂とするか) を gwcode で返す。"""
    if mode == "territory":
        return int(p["gwcode"])
    # empire: 植民地・保護領・委任統治領・占領地は、主権を持つ国 (owner) の砂とする
    owner = p["owner"]
    if p["status"] in ("independent", "N/A") or owner in ("0", "1"):
        # owner 0 (ダンツィヒ, 国際連盟) と 1 (西イリアン, 国連暫定統治) は独立扱い
        return int(p["gwcode"])
    return int(owner)


# ---------------------------------------------------------------- 粒のサンプリング
def lonlat_to_xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.sin(lo), np.sin(la), np.cos(la) * np.cos(lo)], axis=1)
    # 座標系: y が北極、経度 0 が +z (手前)、東経 90 度が +x


def sample_points(tree: shapely.STRtree, n: int, rng: np.random.Generator):
    """陸地 (全期間の全領域の和集合) から、球面上で一様に n 点を取る。"""
    keep_lon, keep_lat, pairs_pt, pairs_geom = [], [], [], []
    have = 0
    while have < n:
        m = 400_000
        z = rng.uniform(-1, 1, m)  # z 一様 = 緯度方向の cos 補正
        lat = np.degrees(np.arcsin(z))
        lon = rng.uniform(-180, 180, m)
        pts = shapely.points(lon, lat)
        pi, gi = tree.query(pts, predicate="intersects")
        inside = np.unique(pi)
        take = inside[: n - have]
        remap = -np.ones(m, dtype=np.int64)
        remap[take] = np.arange(have, have + len(take))
        sel = remap[pi] >= 0
        pairs_pt.append(remap[pi[sel]])
        pairs_geom.append(gi[sel])
        keep_lon.append(lon[take])
        keep_lat.append(lat[take])
        have += len(take)
        print(f"  sampled {have}/{n}")
    lon = np.concatenate(keep_lon)
    lat = np.concatenate(keep_lat)
    return lon, lat, np.concatenate(pairs_pt), np.concatenate(pairs_geom)


def sort_spatially(lon, lat):
    """GPU のキャッシュと見た目のため、粒を経緯度のタイル順に並べる。"""
    key = (np.floor((lat + 90) / 5) * 1000 + np.floor((lon + 180) / 5)).astype(np.int64)
    return np.argsort(key, kind="stable")


# ---------------------------------------------------------------- 色
def assign_colors(codes: list[int], edges: set[tuple[int, int]], rng: np.random.Generator):
    """隣接したことのある国どうしがなるべく違う色相になるよう、貪欲法で色相を選ぶ。"""
    nb = defaultdict(set)
    for a, b in edges:
        nb[a].add(b)
        nb[b].add(a)
    hues_n = 36
    hue_of: dict[int, int] = {}
    usage = np.zeros(hues_n)
    order = sorted(codes, key=lambda c: (-len(nb[c]), c))
    for c in order:
        used = [hue_of[x] for x in nb[c] if x in hue_of]
        best, best_score = 0, -1e9
        for h in range(hues_n):
            if used:
                d = min(min(abs(h - u), hues_n - abs(h - u)) for u in used)
            else:
                d = hues_n // 2
            score = d * 10 - usage[h] * 0.5 + rng.uniform(0, 0.1)
            if score > best_score:
                best, best_score = h, score
        hue_of[c] = best
        usage[best] += 1
    colors = {}
    for c in codes:
        h = hue_of[c] / hues_n
        # 落ち着いた発光色: 彩度は控えめ、明度は高め。国ごとに少しだけ明るさをずらす
        jitter = ((c * 2654435761) % 1000) / 1000.0
        l = 0.58 + 0.10 * jitter
        s = 0.55 + 0.15 * (1 - jitter)
        r, g, b = colorsys.hls_to_rgb(h, l, s)
        colors[c] = [round(r, 4), round(g, 4), round(b, 4)]
    return colors


def year_ranges(years: list[int]) -> list[list[int]]:
    out = []
    for y in sorted(years):
        if out and out[-1][1] == y - 1:
            out[-1][1] = y
        else:
            out.append([y, y])
    return out


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100_000)
    ap.add_argument("--colonies", choices=["empire", "territory"], default="empire")
    ap.add_argument("--seed", type=int, default=20261204)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    print("loading", DATA)
    feats = load_topojson(DATA)
    geoms = [g for g, _ in feats]
    props = [p for _, p in feats]
    print(f"  {len(feats)} country-periods")
    tree = shapely.STRtree(geoms)

    print("sampling points")
    lon, lat, pp, pg = sample_points(tree, args.n, rng)
    order = sort_spatially(lon, lat)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    lon, lat = lon[order], lat[order]
    pp = inv[pp]
    xyz = lonlat_to_xyz(lon, lat).astype(np.float32)
    n = len(xyz)

    # 国テーブル: 0 は無所属。それ以外は表示コードごとに 1 つ
    names_ja = {int(k): v for k, v in json.loads((HERE / "names_ja.json").read_text()).items()}
    names_en = {}
    for p in props:
        names_en[int(p["gwcode"])] = p["country_name"]
    disp = np.array([display_code(p, args.colonies) for p in props])
    codes = sorted(set(disp.tolist()))
    code_index = {c: i + 1 for i, c in enumerate(codes)}
    geom_owner = np.array([code_index[c] for c in disp], dtype=np.uint16)
    # 重なりがあるときは面積の小さい領域を優先する (飛び地・小国が大国に塗りつぶされないように)
    area = np.array([g.area for g in geoms])
    prio = np.argsort(-area[pg], kind="stable")
    pp, pg = pp[prio], pg[prio]

    years = list(range(FIRST_YEAR, LAST_YEAR + 1))
    owners = np.zeros((len(years), n), dtype=np.uint16)
    for yi, y in enumerate(years):
        d = f"{y}-01-01"
        active = np.array([p["start"] <= d <= p["end"] for p in props])
        m = active[pg]
        o = np.zeros(n, dtype=np.uint16)
        o[pp[m]] = geom_owner[pg[m]]  # 後に書いたもの (面積の小さいもの) が勝つ
        owners[yi] = o
    print("owners computed")

    # 隣接グラフ (全年の和)
    kd = cKDTree(xyz)
    spacing = math.sqrt(4 * math.pi * 0.27 / n)
    dist, nbr = kd.query(xyz, k=8, distance_upper_bound=spacing * 4)
    edges = set()
    for yi in range(len(years)):
        o = owners[yi]
        for k in range(1, 8):
            valid = nbr[:, k] < n
            a = o[valid]
            b = o[nbr[valid, k]]
            diff = (a != b) & (a != 0) & (b != 0)
            for x, z in set(zip(a[diff].tolist(), b[diff].tolist())):
                edges.add((min(x, z), max(x, z)))
    print(f"  {len(edges)} adjacency edges")
    colors = assign_colors(list(code_index.values()), edges, rng)

    # 遷移と出発点
    cos_max = math.cos(math.radians(MAX_FLOW_DEG))
    counts, t_idx, t_from, t_to, t_fwd, t_rev = [], [], [], [], [], []

    def nearest_sources(changed, target_owner, owners_at):
        """changed の各粒について、owners_at で target_owner[i] に属する最寄りの粒を返す。"""
        src = np.full(len(changed), -1, dtype=np.int32)
        for b in np.unique(target_owner):
            sel = np.nonzero(target_owner == b)[0]
            pool = np.nonzero(owners_at == b)[0]
            if len(pool) == 0:
                continue  # その国はまだ (もう) 無い → 上空から降る
            _, j = cKDTree(xyz[pool]).query(xyz[changed[sel]])
            cand = pool[j]
            dots = np.einsum("ij,ij->i", xyz[cand], xyz[changed[sel]])
            src[sel] = np.where(dots >= cos_max, cand, -1)
        return src

    for yi in range(len(years) - 1):
        a, b = owners[yi], owners[yi + 1]
        changed = np.nonzero(a != b)[0].astype(np.uint32)
        counts.append(len(changed))
        t_idx.append(changed)
        t_from.append(a[changed])
        t_to.append(b[changed])
        t_fwd.append(nearest_sources(changed, b[changed], a))
        t_rev.append(nearest_sources(changed, a[changed], b))
    total = int(sum(counts))
    print(f"  {total} changes over {len(counts)} transitions")

    # 国ごとの存在年
    present = defaultdict(list)
    for yi, y in enumerate(years):
        for c in np.unique(owners[yi]).tolist():
            present[c].append(y)

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "points.bin").write_bytes(xyz.tobytes())

    def pad16(arr):
        bts = arr.astype("<u2").tobytes()
        return bts + (b"\0\0" if len(arr) % 2 else b"")

    with open(OUT / "transitions.bin", "wb") as f:
        f.write(b"BDRM")
        f.write(struct.pack("<5I", 1, n, FIRST_YEAR, len(years), total))
        f.write(np.array(counts, dtype="<u4").tobytes())
        f.write(pad16(owners[0]))
        f.write(np.concatenate(t_idx).astype("<u4").tobytes())
        f.write(pad16(np.concatenate(t_from)))
        f.write(pad16(np.concatenate(t_to)))
        f.write(np.concatenate(t_fwd).astype("<i4").tobytes())
        f.write(np.concatenate(t_rev).astype("<i4").tobytes())

    status_of = defaultdict(set)
    for p, c in zip(props, disp):
        status_of[int(c)].add(p["status"])
    table = [{
        "index": 0, "code": 0, "name": "無所属", "nameEn": "Unclaimed",
        "years": year_ranges(present[0]), "color": [0.32, 0.33, 0.36],
    }]
    for c in codes:
        i = code_index[c]
        table.append({
            "index": i, "code": c,
            "name": names_ja.get(c, names_en.get(c, str(c))),
            "nameEn": names_en.get(c, str(c)),
            "years": year_ranges(present[i]),
            "color": colors[i],
        })
    meta = {
        "source": "CShapes 2.0 (Schvitz et al. 2022), CC BY-NC-SA 4.0",
        "colonies": args.colonies,
        "snapshot": "January 1 of each year",
        "firstYear": FIRST_YEAR, "lastYear": LAST_YEAR, "points": n,
        "countries": table,
    }
    (OUT / "countries.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1))

    # 報告用
    sizes = {p.name: p.stat().st_size for p in OUT.iterdir()}
    print("output:", {k: f"{v/1e6:.2f} MB" for k, v in sizes.items()},
          f"total {sum(sizes.values())/1e6:.2f} MB")
    unclaimed = [(y, int((owners[i] == 0).sum())) for i, y in enumerate(years) if y in (1886, 1900, 1919, 1960, 2019)]
    print("unclaimed grains:", unclaimed)
    fall = sum(int((x < 0).sum()) for x in t_fwd)
    print(f"fall-from-sky (fwd): {fall} / {total}")
    for y in (1918, 1946, 1947, 1959, 1960, 1990, 1991):
        k = y - FIRST_YEAR
        print(f"  {y}->{y+1}: {counts[k]} grains, fall {int((t_fwd[k] < 0).sum())}")
    print("largest transitions:", sorted(((c, FIRST_YEAR + k) for k, c in enumerate(counts)), reverse=True)[:8])

    # 年ごとの「どこからどこへ」(キャプションと自動再生用)
    import build_events
    build_events.main()


if __name__ == "__main__":
    main()
