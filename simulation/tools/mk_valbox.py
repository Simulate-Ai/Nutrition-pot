#!/usr/bin/env python3
"""Generate the closed-box validation case used in ../VALIDATION.md.

    python3 mk_valbox.py out.bin           # flat interface at y = 35 mm
    python3 mk_valbox.py out.bin --tilt 8  # interface tilted by +-8 mm over 48 mm

Only the Python standard library is needed.  The grid, dx and dt are identical to
the production blender case (dx = 2 mm, dt = 4.7946 us), so the result can be
compared cell-for-cell with the blender run.
"""
import argparse
import struct

NX, NY, NZ = 24, 36, 24          # 48 x 70 x 48 mm box, 20 736 cells
DX = 2.0                         # mm
H0 = 35.0                        # mean surface height, mm


def write(path, tilt=0.0):
    fl = bytearray(NX * NY * NZ)
    ph = [0.0] * (NX * NY * NZ)
    half = NZ * DX / 2.0
    for k in range(NZ):
        z = (k + 0.5) * DX - half
        ytop = H0 + tilt * z / half
        for j in range(NY):
            y = (j + 0.5) * DX
            for i in range(NX):
                c = (k * NY + j) * NX + i
                if i in (0, NX - 1) or k in (0, NZ - 1) or j in (0, NY - 1):
                    continue                       # wall (flag 0)
                if y < ytop - DX:
                    fl[c] = 3                      # liquid
                    ph[c] = 1.0
                elif y < ytop:
                    fl[c] = 2                      # interface, half full
                    ph[c] = 0.5
                else:
                    fl[c] = 1                      # gas
    with open(path, 'wb') as f:
        f.write(b'FSLBM01\0')
        f.write(struct.pack('<4i', NX, NY, NZ, 0))          # grid + 0 wall records
        f.write(struct.pack('<4d', DX, 0.0, 0.0, 0.0))      # dx, org
        f.write(struct.pack('<3i4d', 2, 2, 2, 0.25, 0.0, 0.0, 0.0))  # unused blade SDF
        f.write(bytes(fl))
        f.write(struct.pack('<%df' % len(ph), *ph))
        f.write(struct.pack('<8f', *([9.0] * 8)))
    return sum(ph)


def read_snap(path):
    """return (t, dx, oy, phi, flags) of a SNAP01 snapshot"""
    with open(path, 'rb') as f:
        assert f.read(8) == b'SNAP01\0\0'
        nx, ny, nz, _ = struct.unpack('<4i', f.read(16))
        t, ang, dx, ox, oy, oz = struct.unpack('<6d', f.read(48))
        n = nx * ny * nz
        f.seek(n * 16, 1)                                   # ux, uy, uz, rho
        phi = struct.unpack('<%df' % n, f.read(n * 4))
        fl = f.read(n)
    return nx, ny, nz, t, dx, oy, phi, fl


def heights(path):
    """column-integrated liquid height per z column (mm), x-averaged"""
    nx, ny, nz, t, dx, oy, phi, fl = read_snap(path)
    out = []
    for k in range(1, nz - 1):
        hs = []
        for i in range(1, nx - 1):
            if fl[(k * ny + 1) * nx + i] == 0:
                continue
            hs.append(sum(phi[(k * ny + j) * nx + i] for j in range(1, ny - 1)) * dx)
        out.append(sum(hs) / len(hs) if hs else float('nan'))
    return t, out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--tilt', type=float, default=0.0)
    ap.add_argument('--check', default='')
    a = ap.parse_args()
    print('sum(phi) =', write(a.out, a.tilt))
    if a.check:
        t, h = heights(a.check)
        print('t = %.4f s  height[min %.3f  max %.3f  mean %.3f] mm'
              % (t, min(h), max(h), sum(h) / len(h)))
