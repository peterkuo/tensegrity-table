// Custom Tensegrity Table icon: gallery stone backdrop, lower & upper floating matte-black plates,
// opposing brushed-aluminium cantilevered C-brackets, and 4 taut steel tension cables with brass ferrules.
import { deflateSync, crc32 } from 'node:zlib';
import { mkdirSync, rmSync, writeFileSync } from 'node:fs';

function number(n) {
  const b = Buffer.alloc(4);
  b.writeUInt32BE(n);
  return b;
}

function chunk(type, data) {
  const input = Buffer.concat([Buffer.from(type), data]);
  return Buffer.concat([number(data.length), input, number(crc32(input))]);
}

function clamp(v, lo, hi) {
  return v < lo ? lo : v > hi ? hi : v;
}

function lerp(a, b, t) {
  return a + (b - a) * t;
}

function smoothstep(e0, e1, x) {
  const t = clamp((x - e0) / (e1 - e0), 0, 1);
  return t * t * (3 - 2 * t);
}

function segDist(px, py, ax, ay, bx, by) {
  const vx = bx - ax;
  const vy = by - ay;
  const wx = px - ax;
  const wy = py - ay;
  const len2 = vx * vx + vy * vy || 1e-9;
  const t = clamp((wx * vx + wy * vy) / len2, 0, 1);
  const dx = wx - t * vx;
  const dy = wy - t * vy;
  const dist = Math.hypot(dx, dy);
  const len = Math.sqrt(len2);
  const nx = -vy / len;
  const ny = vx / len;
  return { dist, side: wx * nx + wy * ny, t };
}

function rrectDist(px, py, cx, cy, hx, hy, r) {
  const qx = Math.abs(px - cx) - hx + r;
  const qy = Math.abs(py - cy) - hy + r;
  return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - r;
}

function blendMetal(bg, sInfo, radius, aa) {
  const cov = 1 - smoothstep(radius - aa, radius + aa, sInfo.dist);
  if (cov <= 0) return bg;
  const u = clamp(sInfo.side / radius, -1, 1);
  const nz = Math.sqrt(Math.max(0, 1 - u * u));
  const spec = Math.pow(clamp(nz * 0.86 - u * 0.45, 0, 1), 6) * 0.52;
  const lum = 0.68 + 0.18 * nz - 0.10 * u - Math.pow(Math.abs(u), 2.3) * 0.30 + spec;
  return [
    lerp(bg[0], clamp(lum * 244, 42, 255), cov),
    lerp(bg[1], clamp(lum * 247, 45, 255), cov),
    lerp(bg[2], clamp(lum * 252, 50, 255), cov)
  ];
}

function blendCable(bg, sInfo, radius, aa, highlightGold) {
  const cov = 1 - smoothstep(radius - aa, radius + aa, sInfo.dist);
  if (cov <= 0) return bg;
  const c = highlightGold ? [212, 168, 78] : [76, 82, 92];
  return [lerp(bg[0], c[0], cov), lerp(bg[1], c[1], cov), lerp(bg[2], c[2], cov)];
}

mkdirSync('icons', { recursive: true });
for (const n of [180, 192, 512]) {
  rmSync('icons/app-' + n + '.png', { force: true });
  const data = Buffer.alloc((n * 3 + 1) * n);
  const aa = 1.2 / n;

  for (let py = 0; py < n; py++) {
    const rowOff = py * (n * 3 + 1);
    data[rowOff] = 0;
    for (let px = 0; px < n; px++) {
      const u = (px + 0.5) / n;
      const v = (py + 0.5) / n;

      // Gallery warm stone gradient
      const rad = Math.hypot(u - 0.48, v - 0.42);
      const g = clamp(1 - rad * 0.42, 0.72, 1);
      let col = [236 * g + 10, 233 * g + 10, 226 * g + 10];

      // Desk shadow below lower base
      const shD = rrectDist(u, v, 0.50, 0.865, 0.30, 0.025, 0.02);
      const sh = (1 - smoothstep(-0.01, 0.055, shD)) * 0.22;
      col = [col[0] * (1 - sh), col[1] * (1 - sh), col[2] * (1 - sh)];

      // 3 perimeter stabilizing steel cables
      const rWire = Math.max(0.0045, 1.35 / n);
      col = blendCable(col, segDist(u, v, 0.25, 0.21, 0.25, 0.80), rWire, aa, false);
      col = blendCable(col, segDist(u, v, 0.43, 0.22, 0.43, 0.79), rWire * 0.9, aa, false);
      col = blendCable(col, segDist(u, v, 0.75, 0.21, 0.75, 0.80), rWire, aa, false);

      // Central short load-bearing suspension tendon (gold-accented steel cable in center gap!)
      col = blendCable(col, segDist(u, v, 0.50, 0.39, 0.50, 0.61), rWire * 1.35, aa, true);

      // Lower C-bracket rising on left -> overhanging center at v = 0.39
      const rStrut = 0.020;
      col = blendMetal(col, segDist(u, v, 0.33, 0.80, 0.31, 0.36), rStrut, aa);
      col = blendMetal(col, segDist(u, v, 0.31, 0.36, 0.50, 0.39), rStrut * 0.92, aa);

      // Upper inverted C-bracket descending on right -> hanging below center at v = 0.61
      col = blendMetal(col, segDist(u, v, 0.67, 0.20, 0.69, 0.64), rStrut, aa);
      col = blendMetal(col, segDist(u, v, 0.69, 0.64, 0.50, 0.61), rStrut * 0.92, aa);

      // Lower & Upper Matte-Black Triangular Plates (side elevation perspective)
      for (const cy of [0.815, 0.188]) {
        const pD = rrectDist(u, v, 0.50, cy, 0.31, 0.036, 0.012);
        const pCov = 1 - smoothstep(-aa, aa, pD);
        if (pCov > 0) {
          const topSheen = smoothstep(cy + 0.005, cy - 0.028, v);
          const lum = lerp(24, 48, topSheen);
          col = [lerp(col[0], lum, pCov), lerp(col[1], lum + 1, pCov), lerp(col[2], lum + 4, pCov)];
        }
      }

      const off = rowOff + 1 + px * 3;
      data[off] = Math.round(clamp(col[0], 0, 255));
      data[off + 1] = Math.round(clamp(col[1], 0, 255));
      data[off + 2] = Math.round(clamp(col[2], 0, 255));
    }
  }

  const png = Buffer.concat([
    Buffer.from('89504e470d0a1a0a', 'hex'),
    chunk('IHDR', Buffer.concat([number(n), number(n), Buffer.from([8, 2, 0, 0, 0])])),
    chunk('IDAT', deflateSync(data)),
    chunk('IEND', Buffer.alloc(0))
  ]);
  writeFileSync('icons/app-' + n + '.png', png, { flag: 'wx' });
}
