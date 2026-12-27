"""Plot the independently restarted runs from a verified Windkessel report."""
import argparse
from functools import lru_cache
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

from audit_windkessel import REPORT
from verify_windkessel import verify

INK = "#172F45"
DIM = "#4C6576"
GRAY = "#DAE3EA"
TEAL = "#00796B"
RED = "#B0412E"
BLUE = "#305D9B"
PURPLE = "#744F98"
GOLD = "#976000"
LINES = (("loose_shift", RED, "放宽负载检查"), ("legacy", BLUE, "原设置"),
         ("shift", GOLD, "初压平移"), ("split", PURPLE, "组合更新及分流校正"),
         ("combined", TEAL, "组合更新"))


def plate(cases, history, font):
    rows = {(r["network"], r["strategy"]): r for r in cases}
    size, w, h = 2, 1600, 1180
    im = Image.new("RGB", (size*w, size*h), "white")
    draw = ImageDraw.Draw(im)

    @lru_cache(None)
    def face(pt):
        return ImageFont.truetype(str(font), pt*size)

    def text(x, y, label, pt=21, color=INK, anchor="lm"):
        draw.text((x*size, y*size), label, font=face(pt), fill=color, anchor=anchor)

    def line(a, b, color=GRAY, width=1):
        draw.line(tuple(round(i*size) for i in (*a, *b)), color, width*size)

    def dot(x, y, color, r=6):
        draw.ellipse(((x-r)*size, (y-r)*size, (x+r)*size, (y+r)*size), "white", color, 3*size)

    text(64, 57, "三元 Windkessel    |    达到压力目标后，误差还会变化", 38)
    text(65, 113, "ADAN17 独立冷启动复跑     /     纵轴为脉压相对误差     /     空心点标出标定程序接受参数的周期", 23, DIM)
    x0, x1, top, bottom = 134, 1170, 185, 604

    def xy(k, e):
        return x0+(x1-x0)*(k-18)/30, bottom-(bottom-top)*(e-.3)/.8

    for j in range(3, 12):
        y = xy(18, j/10)[1]
        text(x0-21, y, f"{j/10:.1f}%", 19, DIM, "rm")
        if j != 10:
            line((x0, y), (x1, y))
        else:
            for x in range(x0, x1-6, 16):
                line((x, y), (x+8, y), RED, 2)
    for k in range(18, 49, 3):
        x = xy(k, 0)[0]
        line((x, bottom), (x, bottom+6), DIM)
        text(x, bottom+26, str(k), 19, DIM, "mm")
    line((x0, top), (x0, bottom), DIM)
    line((x0, bottom), (x1, bottom), DIM)
    text(x1+35, bottom+26, "周期", 19, DIM)
    text(1232, 172, "设置", 20, DIM)
    text(1534, 172, "第 48 周期", 20, DIM, "rm")
    for j, (key, color, note) in enumerate(LINES):
        group = [r for r in history if r["network"] == "adan17" and r["strategy"] == key
                 and 18 <= int(r["cycle"]) <= 48]
        group.sort(key=lambda r: int(r["cycle"]))
        points = [xy(int(r["cycle"]), 100*float(r["error_pulse"])) for r in group]
        for a, b in zip(points, points[1:]):
            line(a, b, color, 3)
        accepted = int(rows["adan17", key]["cold"])
        dot(*points[accepted-18], color)
        y = 231+j*72
        line((1218, y), (1254, y), color, 4)
        text(1269, y, note, 19)
        text(1537, y, f'{100*float(group[-1]["error_pulse"]):.3f}%', 19, color, "rm")
    miss = int(rows["adan17", "loose_shift"]["first_miss"])
    x, y = xy(miss, 1.)
    line((x, y-5), (x+30, y-40), RED, 2)
    text(x+42, y-41, f"第 {miss} 周期首次超过 1%", 22, RED)
    text(1231, 574, "组合更新采用初压平移与 Broyden。", 18, DIM)
    line((62, 682), (1535, 682))
    text(64, 739, "各网络的标定步数", 28)
    text(65, 791, "原设置为 100%，包含标定内的独立冷启动。", 20, DIM)
    for x, key, color in [(66, "原设置", BLUE), (245, "组合更新", TEAL)]:
        line((x, 839), (x+34, 839), color, 7)
        text(x+46, 839, key, 19)
    for j, (key, display) in enumerate((("cca", "CCA"), ("uta", "UTA"), ("adan17", "ADAN17"),
                                        ("xiao20", "Xiao20"))):
        a, b = (int(rows[key, k]["tuning_steps"]) for k in ("legacy", "combined"))
        y = 895+54*j
        text(64, y, display, 20)
        line((205, y-7), (205+360, y-7), BLUE, 9)
        line((205, y+7), (205+360*b/a, y+7), TEAL, 9)
        text(737, y, f"{100*(b/a-1):+.1f}%", 21, TEAL, "rm")
    line((804, 727), (804, 1084))
    text(858, 739, "末端分流的最大相对误差", 28)
    text(858, 791, "独立复跑末周期，按每个出口的目标份额归一化。", 20, DIM)
    for x, note, anchor in [(858, "网络", "lm"), (1186, "原设置", "rm"), (1350, "组合更新", "rm"),
                             (1536, "再校正分流", "rm")]:
        text(x, 862, note, 20, DIM, anchor)
    line((858, 892), (1535, 892))
    for i, (network, label) in enumerate((("adan17", "ADAN17"), ("xiao20", "Xiao20"))):
        y = 936+i*85
        text(858, y, label, 22)
        for name, x, color in (("legacy", 1186, BLUE), ("combined", 1350, TEAL), ("split", 1536, PURPLE)):
            value = float(rows[network, name]["final_split_error"])
            text(x, y, f"{value*100:.4f}%", 22, color, "rm")
    line((62, 1102), (1535, 1102))
    text(65, 1140, "步数反映数值工作量，实际用时还受单步成本影响。四组均为软件验证算例。", 20, DIM)
    return im.resize((w, h), Image.Resampling.LANCZOS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=REPORT)
    parser.add_argument("--font", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=REPORT.parent/"windkessel.png")
    args = parser.parse_args()
    _, tables = verify(args.directory)
    plate(tables["cases"], tables["holdout"], args.font).save(args.output)
