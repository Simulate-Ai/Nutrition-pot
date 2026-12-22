"""Render all animation frames from the snapshots, then encode the MP4."""
import numpy as np, glob, os, sys, subprocess, json
sys.path.insert(0, '/home/user/work/post')
import frames as FR

OUTD = '/home/user/work/frames'
os.makedirs(OUTD, exist_ok=True)
SUBS = os.environ.get('SUBSET', '')

snaps = sorted(glob.glob('/home/user/work/run/snap_*.bin'))
# development: every 500 steps ; slow motion: the dense window
dev = [s for s in snaps if int(os.path.basename(s).split('_')[1].split('.')[0]) % 500 == 0]
dense = [s for s in snaps if int(os.path.basename(s).split('_')[1].split('.')[0]) % 500 != 0]
print('dev', len(dev), 'dense', len(dense))
labels = []
allf = dev + dense
n = len(allf)
for i, f in enumerate(allf):
    step = int(os.path.basename(f).split('_')[1].split('.')[0])
    rev = step/1565.5
    if i < len(dev):
        lab = f'起动与演化过程：第 {rev:.1f} 转' if rev < 12 else f'准稳态段：第 {rev:.1f} 转'
    else:
        lab = f'末转慢动作：第 {rev:.2f} 转（每 25 个时间步一帧）'
    FR.frame(f, '/home/user/work/run/tq.txt', f'{OUTD}/f{i:04d}.png', i+1, n, lab)
    if (i+1) % 10 == 0:
        print('frame', i+1, '/', n, flush=True)
print('rendered', n)
