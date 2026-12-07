# Borderium data

Processed border data and preprocessing scripts used by **Borderium** (ボーダリウム - 国境の地球儀), an iOS app that shows how the world's political borders changed from 1886 to 2019 as colored sand grains on a globe.

This data is an adaptation of **CShapes 2.0** and is released under the same license, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). See [LICENSE](LICENSE).

日本語の説明は[下](#日本語)にあります。

## Source

CShapes 2.0, International Conflict Research (ICR), ETH Zurich — https://icr.ethz.ch/data/cshapes/
License: CC BY-NC-SA 4.0

Schvitz, Guy, Luc Girardin, Seraina Rüegger, Nils B. Weidmann, Lars-Erik Cederman, and Kristian Skrede Gleditsch. 2022. "Mapping the International System, 1886–2017: The CShapes 2.0 Dataset." *Journal of Conflict Resolution* 66(1): 144–161.

The input file is `cshapes_2_gw.topojson` from the CShapes 2.0 R package (Gleditsch & Ward country codes; it includes the `status` and `owner` columns).

## Changes made to the source data

- Borders are taken as of January 1 of each year, 1886–2019.
- Dependent territories (colonies, protectorates, mandates, occupied areas) are assigned to their sovereign owner (`owner`).
- 100,000 points are sampled uniformly on the sphere over all land that appears in any year. Each point is assigned the country that held it in each year (point-in-polygon).
- Only the first year and the year-to-year changes are stored. For each change, a nearby source grain is computed for the sand animation.
- Japanese country names were added by hand (`tools/names_ja.json`).
- The app icon (`icon/icon-1024.png`) is rendered from the grains as of January 1, 1948, so it is also an adaptation under the same license.

## Files

| Path | Contents |
| --- | --- |
| `Borderium/Resources/Data/points.bin` | Grain positions: unit vectors, Float32 × 3 × N (little-endian) |
| `Borderium/Resources/Data/transitions.bin` | Owner of each grain in 1886 and the year-to-year changes. The format is described at the top of `tools/build_data.py` |
| `Borderium/Resources/Data/countries.json` | Country table: index → code, names (English and Japanese), years, color |
| `Borderium/Resources/Data/events.json` | For each year, which countries changed to which, with locations. Described at the top of `tools/build_events.py` |
| `icon/icon-1024.png` | App icon rendered from the data |
| `tools/` | Scripts that build the files above from CShapes 2.0 |

The folder layout matches the app's source tree, so the scripts run without changes.

## Rebuilding

```sh
cd tools
./fetch_data.sh                      # downloads CShapes 2.0 into tools/data/
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python build_data.py       # writes points.bin, transitions.bin, countries.json, events.json
```

With the versions in `requirements.txt` and the default options, the output is byte-for-byte identical to the files in this repository.

Options: `--n` (number of grains, default 100000), `--colonies empire|territory` (default `empire`), `--seed` (default 20261204).

To render the icon:

```sh
.venv/bin/python render_icon.py --year 1948 --flow 0 --sat 1.1 --stride 5 --lat 15 --lon 30 --fill 0.88 --out icon-1024.png
```

## Notes

The borders and names follow the research dataset and do not assert or recognize any territorial claim. Land that belongs to no country is shown in gray. Antarctica is not included.

---

## 日本語

iOS アプリ「ボーダリウム - 国境の地球儀」が使っている、加工済みの国境データと、それを作るスクリプトです。

このデータは **CShapes 2.0** (ETH Zurich ICR) を加工したもので、元データと同じ [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/deed.ja) で公開します。

### 加工の内容

- 1886年から2019年まで、各年の1月1日時点の国境を使う
- 植民地などの従属地域は、主権を持つ国 (`owner`) に割り当てる
- どこかの年に陸地だった範囲から、球面上で一様に10万点を取り、各年にその点を治めていた国を求める
- 最初の年と、年ごとの変化だけを持つ。変化ごとに、砂が流れ出す近くの粒を求めておく
- 日本語の国名は手で付けた (`tools/names_ja.json`)
- アプリアイコン (`icon/icon-1024.png`) も、1948年1月1日時点の砂粒から描いているので、同じライセンスの対象

### 作り直し方

上の「Rebuilding」の手順で、`tools/data/` に CShapes 2.0 を取ってきて `build_data.py` を実行すると、このリポジトリのファイルとバイト単位で同じものができます。

### ご注意

国境や国名は研究用データにもとづく表示で、特定の領有を主張・承認するものではありません。どの国にも属さない土地は灰色で表しています。南極は含みません。
