#!/usr/bin/env python3
"""Build results/report_addendum_free_surface.pdf (one A4 page, Chinese).

Requires pymupdf.  Text content mirrors ../VALIDATION.md.  Two fonts are mixed on
purpose: a built-in CJK face for Chinese/Greek/math glyphs, and a base-14 Latin
face for ASCII words and numbers (the built-in CJK faces render ASCII full width).

Usage:  python3 mk_addendum.py [out.pdf]
"""
import sys
import pymupdf

CJK, LAT = "china-s", "times-roman"
W, H = pymupdf.paper_size("a4")
ML, MR, MT = 52, 52, 54
TEXTW = W - ML - MR
NO_START = "。，、；：）】》”」！？%…"

BLOCKS = [
    ("title", "附录 A　自由液面演化的补充验证与估算（2026-12-22 追加）"),
    ("note", "本页是 report.pdf 的补充页，回答“搅拌过程中液面为什么几乎看不到变化”。"
             "完整数据与复现命令见仓库 simulation/VALIDATION.md。"),

    ("h", "A.1　生产算例中液面实际移动了多少"),
    ("p", "末转（20.07 转，t = 0.1506 s）：液面中心 84.0 mm，杯壁 84.4 mm，高差 0.41 mm；"
          "液面高度场范围 84~86 mm（±1 mm）；第 1 转（t = 0.0072 s）中心与杯壁同为 84.0 mm。"
          "即液面确实在动、方向也对（杯壁高于中心，并有四瓣起伏），但幅度只有 0.4 mm，"
          "而网格 Δx = 2 mm —— 高差仅为格子的 1/5，俯视高度图按 2 mm 量化后看起来就是“不变”。"),

    ("h", "A.2　物理上应该动多少"),
    ("p", "转动流场的自由液面平衡形态是抛物面，深度 Δh ≈ uθ²/(2g)（刚体旋转近似），"
          "其中 uθ 为近液面处的周向速度、g 为重力加速度。"
          "取 y = 75 mm 高度实测的周向平均值 uθ ≈ 0.43 m/s，得 Δh ≈ 9 mm；"
          "按自由涡近似约 5 mm。液面响应的惯性时间为 √(H/g) ≈ 0.09 s ≈ 12 转，"
          "H 为水深。"),

    ("h", "A.3　为什么 20 转里没长出来"),
    ("p", "（1）时间不够：0.15 s 只有 1.6 个液面响应时间；末段动能仍以约 3%/转 上升"
          "（最后 3.5 转由 2373 增至 2619 mJ），流场尚未进入稳态，而抛物面是稳态特征。\n"
          "（2）速率外推：壁面与中心的高差在 0.14 s 内由 0 增至 0.41 mm（约 2.9 mm/s，且仍在加速）；"
          "线性外推到 5~9 mm 需 2~3 s，即 300~400 转（考虑旋流仍在加速，实际约 100~300 转）。\n"
          "（3）挡筋（物理原因）：杯壁 4 条竖筋把刀片层以上的周向平均速度压到 0.43~1.10 m/s，"
          "仅为刀尖速度 25 m/s 的 1.7%~4.4%；挡筋的作用正是消除“整体旋转—空心涡—深抛物面”。\n"
          "（4）分辨率：0.4 mm 不足 1 格，在高度图与动画中不可见。\n"
          "据此，原报告第 5.3 节中“预计壁面再上升 2~3 mm”的估计偏保守：按 A.2 的平衡值，"
          "最终抬升量级应为 5~9 mm，只是需要数秒（约百转）的计算时间。"),

    ("h", "A.4　数值验证（封闭方盒，Δx = 2 mm、Δt = 4.79 μs，与生产算例相同）"),
    ("p", "（a）均匀体积力：g = +9.81 / −9.81 / 0 m/s² 各算 20000 步（0.096 s），"
          "液面高度依次为 31.006 / 31.006 / 31.000 mm，高度极差不超过 0.014 mm，速度低于 1 mm/s，"
          "体积漂移 +0.02%。均匀体积力不使水平液面变形，这与解析解一致 —— 因此“液面几乎不变”"
          "本身不是数值缺陷，缺的是已经解析出来的、沿半径变化的离心压力。\n"
          "（b）体力项符号（已修正）：原代码写作 +3wρ(e·y)g，等价于重力朝上"
          "（实测 dρ/dy = +1.5e-7 /mm）；修正为 −3wρ(e·y)g 后 dρ/dy = −1.5e-7 /mm。"
          "因 Fr = ω²R/g ≈ 5.4e3、格点加速度 gΔt²/Δx = 1.1e-7，该符号对扭矩、速度与液面结果"
          "均无可测影响（上表 ±g 两行统计一致）。\n"
          "（c）界面模型的适用边界：倾斜液面（48 mm 内高差 8 mm）在第 8000 步后出现液／气直接相邻的"
          "非闭合处，界面质量输运产生非有限值并发散。三态界面模型要求液面缓变（相邻列高差远小于 1 格）；"
          "本生产算例的液面斜率约 0.02 mm/格，远离该边界，属于安全区间。"),

    ("h", "A.5　要看到明显液面变化的可行做法"),
    ("p", "① 算更久：不少于 100~300 转（本机 63 ms/步，100 转约 2.7 h，300 转约 8 h；"
          "换更多核或 GPU 版可缩短一个量级）；\n"
          "② 换求解器复核：OpenFOAM interFoam（VOF + 表面张力 + 静水耦合）+ k-ω SST + 滑移网格/MRF；\n"
          "③ 仅作展示：按 A.2 的平衡抛物面叠加到后处理中，并标注“平衡形态估计”；\n"
          "④ 补充算例：开盖（顶部对大气开放）时中心凹陷会明显得多，可作为定性对照。"),
]


def is_ascii(ch):
    return ord(ch) < 128


def tokens(text):
    """unbreakable tokens: one non-ASCII char, or one ASCII word / number"""
    out, buf = [], ""
    for ch in text:
        if is_ascii(ch):
            if ch == " ":
                if buf:
                    out.append(buf)
                    buf = ""
                out.append(" ")
            else:
                buf += ch
        else:
            if buf:
                out.append(buf)
                buf = ""
            out.append(ch)
    if buf:
        out.append(buf)
    return out


def _wrap_para(text, size):
    lines, cur, curw = [], [], 0.0
    for tok in tokens(text):
        w = pymupdf.get_text_length(tok, fontname=LAT if is_ascii(tok[0]) else CJK, fontsize=size)
        if cur and curw + w > TEXTW:
            if tok in NO_START and len(cur) > 1:
                cur, carry = cur[:-1], cur[-1]      # keep punctuation off the margin
                lines.append(cur)
                cur, curw = [carry, tok], 0.0
                for t in cur:
                    curw += pymupdf.get_text_length(t, fontname=LAT if is_ascii(t[0]) else CJK, fontsize=size)
                continue
            lines.append(cur)
            cur, curw = [tok], w
        else:
            cur.append(tok)
            curw += w
    if cur:
        lines.append(cur)
    return lines


def layout(text, size):
    """greedy line breaking; returns lines, each a list of (string, font) runs"""
    out = []
    for para in text.split("\n"):
        for ln in _wrap_para(para, size):
            runs, buf, latin = [], "", None
            for tok in ln:
                la = ord(tok[0]) < 128
                if tok == " ":
                    if buf:
                        runs.append((buf, LAT if latin else CJK))
                    runs.append((" ", LAT))
                    buf, latin = "", None
                    continue
                if latin is None or la == latin:
                    buf += tok
                    latin = la
                else:
                    runs.append((buf, LAT if latin else CJK))
                    buf, latin = tok, la
            if buf:
                runs.append((buf, LAT if latin else CJK))
            out.append(runs)
    return out


def main(out):
    doc = pymupdf.open()
    page = doc.new_page(width=W, height=H)
    y = MT
    for kind, text in BLOCKS:
        if kind == "title":
            size, lead, gap = 14, 21, 9
        elif kind == "h":
            size, lead, gap = 10.6, 18, 6
        elif kind == "note":
            size, lead, gap = 8.4, 13.5, 14
        else:
            size, lead, gap = 9.0, 14.6, 8
        for runs in layout(text, size):
            x = ML
            for s, font in runs:
                if not s:
                    continue
                page.insert_text((x, y), s, fontname=font, fontsize=size)
                x += pymupdf.get_text_length(s, fontname=font, fontsize=size)
            y += lead
        y += gap
    x = ML
    for tf in layout("破壁机 8000 r/min 搅拌仿真　补充页（2026-12-22）", 7.6):
        for s, font in tf:
            if not s:
                continue
            page.insert_text((x, H - 38), s, fontname=font, fontsize=7.6,
                             color=(0.45, 0.45, 0.45))
            x += pymupdf.get_text_length(s, fontname=font, fontsize=7.6)
    page.insert_text((W - MR - 26, H - 38), "A-1", fontname=LAT, fontsize=7.6,
                     color=(0.45, 0.45, 0.45))
    doc.save(out, deflate=True, garbage=3)
    print("wrote", out, "| last baseline y =", round(y, 1), "of", H)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "../results/report_addendum_free_surface.pdf")
