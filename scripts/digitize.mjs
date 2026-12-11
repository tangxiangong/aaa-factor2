// ImageMagick emits packed RGB from the arXiv v1 source image:
// convert aaafig.png -alpha off -depth 8 RGB:- | node scripts/digitize.mjs
import fs from 'node:fs';
const pixels = fs.readFileSync(0);
const width = 2333;
if (pixels.length !== width * 1750 * 3) throw Error('unexpected raster dimensions');
const n = 1024;
const tau = 2 * Math.PI;
const cx = (1551 + 2111) / 2;
const cy = (141 + 699) / 2;
const sx = (2111 - 1551) / 20;
const sy = (699 - 141) / 20;
const scan = Array.from({length: n}, (_, i) => {
  const theta = tau * i / n;
  const maximum = theta < 0.4 || theta > tau - 0.4 ? 4.2 : 5.2;
  for (let r = maximum; r >= 2.2; r -= 0.005) {
    const x = Math.round(cx + sx * r * Math.cos(theta));
    const y = Math.round(cy - sy * r * Math.sin(theta));
    const k = 3 * (y * width + x);
    if (Math.max(...pixels.subarray(k, k + 3)) < 70) return r;
  }
  throw Error('no boundary pixel on ray ' + i);
});
const symmetric = scan.map((r, i) => (r + scan[(n - i) % n]) / 2);
for (let k = 0; k <= 24; k++) {
  const coefficient = symmetric.reduce((sum, r, i) => sum + r * Math.cos(k * tau * i / n), 0)
    * (k ? 2 : 1) / n;
  console.log(coefficient.toPrecision(17));
}
