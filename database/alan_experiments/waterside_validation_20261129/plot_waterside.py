"""Make the two-panel freshwater figure from the digitised treatment contrasts."""
import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter


def read_rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def panel(ax, rows, fields, names, ylabels):
    ink = "#24343c"
    for j, row in enumerate(rows):
        yy = len(rows) - j - 1
        a, b = [float(row[key]) for key in fields]
        ax.plot([a, b], [yy, yy], color="#a6b3b9", linewidth=1.6, zorder=1)
        for k, (val, color, marker) in enumerate(zip((a, b), ("#167680", "#a14331"), ("o", "s"))):
            ax.scatter(val, yy, s=48, marker=marker, c=color, zorder=3,
                       label=names[k] if j == 0 else None)
            ax.annotate(f"{val:.3g}", (val, yy), xytext=(0, 9 if k == 0 else -13),
                        textcoords="offset points", ha="center", va="center",
                        fontsize=9, color=color, weight="bold")
    ax.set_xscale("log")
    ax.set_xlim(.04, 12)
    ax.set_ylim(-.54, len(rows) - .4)
    ax.set_yticks(range(len(rows)), ylabels[::-1], color=ink)
    ticks = [.05, .1, .25, .5, 1, 2, 5, 10]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter(["0.05", "0.1", "0.25", "0.5", "1", "2", "5", "10"]))
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.axvline(1, linewidth=1.2, linestyle=(0, (3, 3)), color="#465d65", zorder=0)
    ax.grid(axis="x", color="#e3e9eb", linewidth=.7)
    ax.set_axisbelow(True)
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#c4ced2")
    ax.tick_params(length=0, pad=5, labelsize=9)
    ax.set_xlabel("照明区／暗区（対数目盛）", fontsize=10, labelpad=10, color=ink)
    ax.legend(loc="upper left", bbox_to_anchor=(0, 1.24), ncol=1, frameon=False,
              handletextpad=.5, borderaxespad=0, fontsize=9)


def draw(data, out):
    # Native text remains selectable in the repository SVG.
    mpl.rcParams.update({"font.family": ["Noto Sans CJK JP", "sans-serif"],
                         "svg.fonttype": "none", "svg.hashsalt": "alan-water-20261129",
                         "axes.unicode_minus": False})
    uk = read_rows(data / "devon_fitted_responses.csv")[1:]
    nl = read_rows(data / "friesland_period_responses.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.9, 4.7))
    fig.subplots_adjust(left=.086, right=.965, bottom=.245, top=.65, wspace=.39)
    fig.text(.035, .94, "夜間照明下の昆虫とコウモリの採餌応答", fontsize=19, weight="bold", color="#203c43")
    fig.text(.035, .875, "点は暗区に対する応答比。破線の左は減少、右は増加を示す。", fontsize=10, color="#41565e")
    for ax, title in zip(axes, ["英国デヴォン　湖・貯水池5地点", "オランダ・フリースラント　運河1地点"]):
        ax.text(0, 1.38, title, transform=ax.transAxes, fontsize=11.5, weight="bold", color="#203c43")
    panel(axes[0], uk, ["caddisfly_emergence_RR", "daubenton_buzzes_RR"],
          ["トビケラ羽化数", "採餌バズを含む通過の数"],
          [r["lux_mean"] + " lx" for r in uk])
    panel(axes[1], nl, ["insect_catch_RR_vs_bracketing_dark", "buzz_percent_fig3_RR_vs_bracketing_dark"],
          ["粘着トラップの昆虫捕獲数", "通過音に占める採餌バズの割合"],
          ["第1期", "第2期"])
    fig.text(.035, .1, "英国は公表モデルの図から読んだ推定値。オランダは照明前後の暗期の平均を基準とした。",
             fontsize=9.2, color="#41565e")
    fig.text(.035, .055, "採餌バズは捕獲を試みた際の音声。捕食成功は未測定。両研究とも、資源と採餌の応答差の区間は推定できない。",
             fontsize=9.2, color="#41565e")
    fig.savefig(out, format="svg", metadata={"Date": None}, facecolor="white")
    lines = out.read_text(encoding="utf-8").splitlines()
    out.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_svg", type=Path)
    args = parser.parse_args()
    draw(Path(__file__).resolve().parent, args.output_svg)
