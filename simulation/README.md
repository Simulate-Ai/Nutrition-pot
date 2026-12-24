# 破壁机 8000 r/min 搅拌过程瞬态仿真

本目录包含 `Git-1.stp`（杯体 + 水 + 空气 + knife1/knife2 双层刀片 + axi 轴）在 **8000 r/min**
工况下搅拌过程的完整瞬态数值模拟：求解器源码、由 CAD 生成算例的工具、后处理脚本，以及
**仿真动画** 和 **仿真报告**。

| 交付物 | 位置 |
|---|---|
| 仿真报告（PDF，7 页，中文） | `results/report.pdf` |
| 自由液面补充页（PDF，1 页，追加于报告之外） | `results/report_addendum_free_surface.pdf` |
| 仿真动画（MP4，15 s，12 fps） | `results/blender_8000rpm.mp4` |
| 报告插图 | `results/figures/fig_*.png` |
| 计算日志（含每 200 步的扭矩/动能） | `results/run.log` |
| 扭矩/动能时间序列（t, rev, KE, umax, vol, torque, power） | `results/torque.csv` |
| 定量结果摘要 | `results/summary.json` |
| 自由液面验证与"液面为何几乎不变"的分析 | `VALIDATION.md` |

## 主要结论（详见报告）

- 刀片驱动形成 **径向出流 + 中心下沉 + 杯壁上升** 的单环大循环；循环流量约 11 L/s，混合时间 0.4–0.6 s。
- 体积平均速度 1.43 m/s，湍流脉动 0.51 m/s（约刀尖速度的 2%），最高速度 19.5 m/s；
  单位体积功率 1.45 kW/L。
- 杯壁 4 条竖筋把刀片层以上的周向平均速度抑制到 0.4–1.3 m/s（1.7%–5% 刀尖速度），
  自由液面起伏 ≤ 1.2 mm，不会出现无挡板容器中的剧烈抛物面/空心涡。
  注意：按实测周向速度估计，液面**平衡**抬升量级为 5–9 mm，而 0.15 s（20 转）内只长到
  0.41 mm，液面仍在缓慢抬升中；详见 `VALIDATION.md` 与报告补充页。
- 平均刀片扭矩 2.64 N·m，功率 2.21 kW，功率数 Np ≈ 1.22；考虑网格分辨率，建议按 1.5–3 kW 使用
  （不确定度 −30%/+40%）。

## 方法概要

- 自研三维 **自由液面格子 Boltzmann 求解器**（`src/fslbm.cpp`）：D3Q27/BGK、
  Körner–Thürey 自由液面（液/界面/气三态、显式质量输运、气相反反弹重构）、
  Smagorinsky 亚格子模型、几何壁面半步反弹、刀片用 Latt–Chopard 移动壁条件。
- 刀片由 CAD 精确有符号距离场在旋转坐标系中每步体素化，**真实 8000 r/min**（0.23°/步，1566 步/转），
  不使用 MRF/冻结转子近似；扭矩由壁面动量交换积分得到。
- 网格 2 mm（616 448 单元格），Δt = 4.79 μs，模拟 20 转 = 0.150 s，2 线程约 25 min。

## 复现流程

```bash
# 1) 编译求解器
cd src && make

# 2) 由 Git-1.stp 生成算例（需 cadquery-ocp / numpy / scipy）
python3 ../tools/tess.py            # 三角面片 -> mesh.npz
python3 ../tools/cup.py             # 杯壁/杯盖/轴 面片 -> walls.npz
python3 ../tools/prep_blender.py 2.0 case.bin

# 3) 瞬态计算（输出日志与快照）
./fslbm case.bin steps=31500 log=200 voxel=1 omega=837.758 nu=1.0e-6 \
        name=snap snap=500,1000,1500,... save=prod.state

# 4) 后处理、绘图与动画
python3 ../post/summary.py 12      # 扭矩统计 + 能量收支
python3 ../post/render_all.py      # 逐帧渲染，再用 ffmpeg 合成 MP4
python3 ../finalize_report.py      # 生成报告插图并编译 PDF
python3 ../post/mk_addendum.py     # 自由液面补充页（需 pymupdf）

# 5) 自由液面验证算例（封闭方盒，与生产算例同样的 Δx/Δt）
python3 ../tools/mk_valbox.py /tmp/box.bin
./fslbm /tmp/box.bin steps=20000 log=20000 blade=0 g=9.81 name=/tmp/box snap=20000
```

> 说明：`tools/` 与 `post/` 中的脚本以 `/home/user/work` 作为工作目录前缀
> （`geo/` 存放网格中间文件，`cases/` 存放算例，`run/` 存放快照与日志）。
> 在其他机器上复现时，把脚本中的该前缀替换为你的工作目录即可；求解器本身完全通过命令行参数配置。

## 物理与数值限制

- 单相等温不可压，未包含空化、气泡、飞溅液滴与表面张力；气相不求解流动（定压边界）。
- 2 mm 网格远大于边界层厚度（约 20 µm）与 Kolmogorov 尺度（约 5 µm），属于粗网格大涡模拟：
  大尺度流态、循环结构与液面形态可靠，扭矩/功率/湍流统计量为量级估计（−30%/+40%）。
- 模拟 0.150 s（20 转），液体整体旋流与液面仍在缓慢调整中，未达到完全稳态。
- 自由液面：三态界面模型要求液面缓变（相邻列高差 ≪ 1 格），不能处理陡变/破碎液面；
  均匀体积力不会使水平液面变形（封闭方盒验证：g = +9.81/−9.81/0 三种取值下液面高度差
  0.006 mm）。因此本算例中"液面几乎不变"是**流场尚未发展 + 网格分辨率**的叠加结果，
  而不是液面被数值方法"按住"。验证过程与数据见 `VALIDATION.md`。
