"""Title card and closing card for the animation."""
import numpy as np, sys, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
for f in ('Regular', 'Bold', 'Medium'):
    fm.fontManager.addfont(f'/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-{f}.otf')
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Source Han Sans CN']
plt.rcParams['axes.unicode_minus'] = False
sys.path.insert(0, '/home/user/work/post')
import frames as FR
from snap import read
from analysis import cyl

def intro(snap, out):
    d = read(snap); c = cyl(d)
    fig = plt.figure(figsize=(13.2, 7.4), dpi=100)
    ax = fig.add_axes([0.03, 0.08, 0.46, 0.80], projection='3d')
    FR.draw3d(ax, d, c, 0.0, azimuth=-58, elev=22)
    fig.text(0.52, 0.82, '破壁机 8000 r/min\n搅拌过程瞬态仿真', fontsize=30, weight='bold', va='top')
    fig.text(0.52, 0.60, '三维自由液面格子 Boltzmann 模拟　|　20 转 = 0.150 s', fontsize=13, color='0.3')
    lines = [
        '杯体：内径 160 mm，杯高 112.5 mm，杯壁 4 条竖筋（凸入 6.8 mm）',
        '水体：1.52 L 清水（20 °C），初始水位 85.5 mm',
        '刀片：knife1（4 臂，Ø59.75 mm）+ knife2（4 臂，Ø38 mm），同轴',
        '转速：8000 r/min（ω = 837.76 rad/s），自杯口俯视逆时针',
        '刀尖速度：25.0 m/s / 15.9 m/s；Re = 4.8×$10^5$',
        '网格：2 mm（61.6 万单元格），Δt = 4.79 μs，1566 步/转',
    ]
    for i, s in enumerate(lines):
        fig.text(0.52, 0.50-0.052*i, '·  '+s, fontsize=11.5, color='0.15')
    fig.text(0.52, 0.10, 'Arena.ai Agent Mode　|　fslbm 求解器', fontsize=10, color='0.45')
    fig.savefig(out, dpi=100); plt.close(fig)

def endcard(snap, out, summ):
    d = read(snap); c = cyl(d)
    fig = plt.figure(figsize=(13.2, 7.4), dpi=100)
    ax = fig.add_axes([0.03, 0.06, 0.44, 0.80], projection='3d')
    FR.draw3d(ax, d, c, d['ang'], azimuth=-58, elev=22)
    fig.text(0.50, 0.85, '结果摘要（第 15–20 转平均）', fontsize=22, weight='bold', va='top')
    tq = summ['torque']; fl = summ['flow']
    lines = [
        f'刀片平均扭矩　{tq["tq_mean"]:.2f} N·m　（脉动 ±{tq["tq_std"]:.2f}）',
        f'输入功率　{tq["p_mean"]/1e3:.2f} kW　　功率数 Np ≈ 1.2',
        f'单位体积功率　{tq["p_mean"]/1.5249:.0f} W/L',
        f'体积平均速度 {fl["umean"]:.2f} m/s，脉动 {fl["urms"]:.2f} m/s，最大 {fl["umax"]:.1f} m/s',
        '流态：径向出流 + 中心下沉 + 杯壁上升的单环大循环',
        '净旋流仅约 1%–3% 转速（杯壁竖筋耗散周向动量）',
        f'自由液面：壁面上升 {fl["h_wall"]-84:.1f} mm，中心基本水平',
    ]
    for i, s in enumerate(lines):
        fig.text(0.50, 0.72-0.075*i, s, fontsize=13.5)
    fig.text(0.50, 0.10, '详细分析见 report.pdf　|　扭矩不确定度 −30%/+40%（网格分辨率限制）', fontsize=10, color='0.45')
    fig.savefig(out, dpi=100); plt.close(fig)

if __name__ == '__main__':
    snap = sys.argv[1]
    intro(snap, '/home/user/work/frames/intro.png')
    S = json.load(open('/home/user/work/run/summary.json'))
    endcard(snap, '/home/user/work/frames/end.png', S)
    print('cards ok')
