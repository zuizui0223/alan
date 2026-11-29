"""Plot the transformed seed-set contrasts in the Lu et al. study on a common axis."""
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt


def load(name):
    with (Path(__file__).parent / "lu" / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def panel(ax, points, positions, names):
    for (est, low, high), y, name in zip(points, positions, names, strict=True):
        color = "#11676b" if name.startswith("P.") else "#97462d"
        symbol = "o" if name.startswith("P.") else "s"
        ax.hlines(y, low, high, color=color, linewidth=2)
        ax.plot(est, y, symbol, color=color, ms=6, zorder=3)
        ax.text(est, y+.16, f"{est:+.3f}", ha="center", va="bottom",
                color=color, weight="bold", fontsize=9)
    ax.set_yticks(positions, names, fontstyle="italic", fontsize=10)
    ax.set_xlim(-.22, .55)
    ax.set_ylim(-.6, 2)
    ax.axvline(0, lw=1, color="#5b686b", linestyle=(0, (3, 3)), zorder=0)
    ax.set_xticks([-.2, 0, .2, .4], ["−0.2", "0", "+0.2", "+0.4"])
    ax.grid(axis="x", color="#e2e7e8", lw=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=4)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#cbd2d3")


def main():
    mpl.rcParams.update({"font.family": ["Noto Sans CJK JP", "sans-serif"],
                         "svg.fonttype": "none", "svg.hashsalt": "alan-m2-lu-access"})
    dark = [r for r in load("dark_access_contrasts.csv") if r["contrast"] == "night_access_average_gain"]
    lit = [r for r in load("day_access_light_sensitivity.csv") if r["outcome"] == "Seed set"]
    names = [r["species"] for r in dark]
    assert names == [r["species"] for r in lit]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.95))
    fig.subplots_adjust(left=.132, right=.97, top=.72, bottom=.30, wspace=.50)
    fig.text(.03, .92, "夜の訪花が種子形成に寄与するか、昼の訪花が照明の効果を変えるか",
             fontsize=15.3, weight="bold", color="#183c43")
    panels = [(dark, ["estimate", "t4_sensitivity_low", "t4_sensitivity_high"],
               "暗区で夜の訪花を許した効果"),
              (lit, ["open_minus_night_light_response", "outer_t4_sensitivity_low", "outer_t4_sensitivity_high"],
               "昼も開放したときの照明効果の変化")]
    for ax, (rows, keys, title) in zip(axes, panels, strict=True):
        vals = [[float(row[k]) for k in keys] for row in rows]
        panel(ax, vals, [1.35, .10], names)
        ax.set_title(title, fontsize=11, loc="left", color="#183c43", pad=7, weight="bold")
    fig.text(.03, .176, "両図の横軸は、胚珠あたり種子形成率の逆正弦平方根変換尺度。", fontsize=9.8, color="#344c53")
    fig.text(.03, .112, "左は、昼の訪花を許す場合と排除する場合を等重みにした夜間訪花の効果。右は、昼夜開放の明暗差から夜のみ開放の明暗差を引いた値。",
             fontsize=8.7, color="#344c53")
    fig.text(.03, .052, "横線は t（自由度4）を用いた感度分析。左は原表から復元した標準誤差、右は処理間の相関が不明なため、可能な区間の外側を表示。",
             fontsize=8.7, color="#344c53")
    out = Path(__file__).parent / "lu_day_night_seed.svg"
    fig.savefig(out, metadata={"Date":None})
    plt.close(fig)
    lines = out.read_text(encoding="utf-8").splitlines()
    out.write_text("\n".join(line.rstrip() for line in lines)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
