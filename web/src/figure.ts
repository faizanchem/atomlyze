// Publication-quality 2D line figures (P1). Presentation only: values arrive computed
// and are drawn exactly; no smoothing, decimation or scientific transformation here.
//
// Figures are laid out at their physical print size in points (1 pt = 1/72 in), so
// font sizes and line widths are true at the chosen journal column width.

import { rgbOverWhite, tiff } from './tiff';

/** `colour` picks a palette slot (default: series index) so related curves can share it;
 *  `markers` are x positions drawn as dashed vertical lines (e.g. the HOMO). */
export interface FigureSeries { label: string; x: number[]; y: number[]; sticks?: [number, number][]; id?: string; colour?: number; markers?: number[]; dashed?: boolean; labels?: [number, number, string][] }
export interface Axis { quantity: string; unit: string }
export interface FigureOptions { width: WidthPreset; title: boolean; legend: boolean }
export type WidthPreset = 'single' | 'onehalf' | 'double';

// Common journal column widths (cm): ACS/RSC/Elsevier single ≈ 8.3–8.5, 1.5 ≈ 11.4–14,
// double ≈ 17.1–17.8. The middle of each range is used.
export const WIDTHS_CM: Record<WidthPreset, number> = { single: 8.5, onehalf: 11.4, double: 17.4 };
export const DEFAULT_FIGURE: FigureOptions = { width: 'single', title: false, legend: true };
const ASPECT = 0.72;                       // height / width
const PT_PER_CM = 72 / 2.54;
const FONT = "Arial, Helvetica, 'Liberation Sans', 'Nimbus Sans', sans-serif";
const TICK_PT = 7, LABEL_PT = 8, TITLE_PT = 9;
const INK = '#000000';
// Okabe & Ito (2008) colour-blind-safe palette, black first; dashes keep series distinct
// in greyscale print and beyond the palette length.
const COLOURS = ['#000000', '#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9'];
const DASHES = ['', '3 1.5', '1 1', '4 1.5 1 1.5'];
const SUPERSCRIPT: Record<string, string> = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };

export const escapeXml = (text: string) => text.replace(/[&<>"']/g, c => `&#${c.charCodeAt(0)};`);

/** Round-number ticks (1, 2, 5 × 10ⁿ) covering [min, max] with about `target` intervals. */
export function niceTicks(min: number, max: number, target = 5): { ticks: number[]; step: number } {
  if (!(Number.isFinite(min) && Number.isFinite(max))) throw Error('Invalid axis range');
  if (max <= min) max = min + (Math.abs(min) || 1);
  // The 1–2–5 step whose interval count is closest to the target (smaller step on ties).
  const magnitude = 10 ** Math.floor(Math.log10((max - min) / target));
  const step = [0.5, 1, 2, 5, 10, 20].map(m => m * magnitude)
    .reduce((best, s) => Math.abs((max - min) / s - target) < Math.abs((max - min) / best - target) ? s : best);
  const ticks: number[] = [];
  for (let i = Math.ceil(min / step - 1e-9); i * step <= max + step * 1e-9; i++) ticks.push(Number((i * step).toPrecision(12)));
  return { ticks, step };
}

/** Decimal places that print every tick of `step` exactly. */
function decimals(step: number): number {
  for (let d = 0; d <= 10; d++) if (Math.abs(Math.round(step * 10 ** d) - step * 10 ** d) < 1e-6) return d;
  return 10;
}

/** Power of ten moved into the unit when tick labels would otherwise be long. */
function powerOf(maxAbs: number): number {
  if (!maxAbs) return 0;
  const exponent = Math.floor(Math.log10(maxAbs));
  return exponent >= 4 || exponent <= -3 ? exponent : 0;
}

const superscript = (n: number) => String(n).split('').map(c => SUPERSCRIPT[c]).join('');
const unitLabel = (axis: Axis, power: number) => {
  const unit = power ? `10${superscript(power)}${axis.unit ? ' ' + axis.unit : ''}` : axis.unit;
  return unit ? `${axis.quantity} (${unit})` : axis.quantity;
};

let figureCount = 0;

/** Flow legend entries (line sample + label) into rows no wider than `maxWidth` points. */
function legendLayout(labels: string[], maxWidth: number) {
  const items: { x: number; row: number }[] = [];
  const rowWidths = [0];
  for (const label of labels) {
    const width = 17 + TICK_PT * 0.56 * label.length + 10;
    if (rowWidths[rowWidths.length - 1] + width > maxWidth && rowWidths[rowWidths.length - 1] > 0) rowWidths.push(0);
    items.push({ x: rowWidths[rowWidths.length - 1], row: rowWidths.length - 1 });
    rowWidths[rowWidths.length - 1] += width;
  }
  return { items, rowWidths: rowWidths.map(w => w - 10), rows: rowWidths.length };
}

/** `x`/`y` map data to viewBox coordinates; `viewWidth` is the viewBox width in points. */
export interface Figure { svg: string; widthCm: number; heightCm: number; viewWidth: number; x: (v: number) => number; y: (v: number) => number }

/**
 * A framed, ticked line figure. `yFromZero` anchors intensities at zero; otherwise the
 * y range is padded from the data. Every point of every series is drawn.
 */
export function lineFigure(series: FigureSeries[], xAxis: Axis, yAxis: Axis, title: string,
  description: string, options: FigureOptions, yFromZero = true, legendAbove = false, reverseX = false, reverseY = false): Figure {
  if (!series.length || series.some(s => s.x.length !== s.y.length || !s.x.length
      || ![...s.x, ...s.y, ...(s.sticks ?? []).flat()].every(Number.isFinite))) throw Error('Invalid plot data');
  const widthCm = WIDTHS_CM[options.width], heightCm = widthCm * ASPECT;
  const W = widthCm * PT_PER_CM, H = heightCm * PT_PER_CM;
  const xs = series.flatMap(s => s.x);
  let x0 = Math.min(...xs), x1 = Math.max(...xs);
  if (x1 === x0) { x0 -= Math.abs(x0) * 0.05 || 1; x1 += Math.abs(x1) * 0.05 || 1; }
  const ys = series.flatMap(s => [...s.y, ...(s.sticks ?? []).map(p => p[1])]);
  let y0 = Math.min(...ys), y1 = Math.max(...ys);
  if (yFromZero) { y0 = Math.min(0, y0); y1 = Math.max(0, y1); }
  if (y1 === y0) y1 = y0 + (Math.abs(y0) || 1);
  const pad = (y1 - y0) * 0.05;
  y1 += pad; if (!yFromZero || y0 < 0) y0 -= pad;
  const xTicks = niceTicks(x0, x1), yTicks = niceTicks(y0, y1);
  const xPower = powerOf(Math.max(Math.abs(x0), Math.abs(x1))), yPower = powerOf(Math.max(Math.abs(y0), Math.abs(y1)));
  const xDec = decimals(xTicks.step / 10 ** xPower), yDec = decimals(yTicks.step / 10 ** yPower);
  const yLabels = yTicks.ticks.filter(v => v >= y0 - 1e-12 && v <= y1 + 1e-12).map(v => (v / 10 ** yPower).toFixed(yDec));
  // Margins sized from the font and the longest tick label (Arial digits ≈ 0.56 em).
  const left = LABEL_PT * 1.6 + TICK_PT * 0.56 * Math.max(...yLabels.map(l => l.length)) + 8;
  const legendRows = legendAbove ? legendLayout(series.map(s => s.label), W - 16).rows : 0;
  const right = W - 8, top = (options.title ? TITLE_PT * 2.2 : 0) + 8 + legendRows * (TICK_PT + 3), bottom = H - (TICK_PT + LABEL_PT * 1.4 + 10);
  // A reversed axis (e.g. IR wavenumbers) runs from high values on the left to low on the right.
  const X = (v: number) => left + ((reverseX ? x1 - v : v - x0) / (x1 - x0)) * (right - left);
  // A reversed y axis (IR peaks pointing down, as in transmittance spectra) has zero at the top.
  const Y = (v: number) => reverseY ? top + ((v - y0) / (y1 - y0)) * (bottom - top) : bottom - ((v - y0) / (y1 - y0)) * (bottom - top);
  const f = (v: number) => v.toFixed(2);
  const major = 3, minor = 1.6;
  let axes = '';
  // One minor tick between major ticks on the x axis.
  const half = xTicks.step / 2;
  for (let i = Math.ceil(x0 / half - 1e-9); i * half <= x1 + 1e-9; i++) if (i % 2) axes += `<line x1="${f(X(i * half))}" x2="${f(X(i * half))}" y1="${f(bottom)}" y2="${f(bottom - minor)}"/>`;
  for (const v of xTicks.ticks.filter(v => v >= x0 - 1e-9 && v <= x1 + 1e-9)) {
    axes += `<line x1="${f(X(v))}" x2="${f(X(v))}" y1="${f(bottom)}" y2="${f(bottom - major)}"/>`;
    axes += `<text x="${f(X(v))}" y="${f(bottom + TICK_PT + 3)}" text-anchor="middle" stroke="none">${(v / 10 ** xPower).toFixed(xDec).replace('-', '−')}</text>`;
  }
  yTicks.ticks.filter(v => v >= y0 - 1e-12 && v <= y1 + 1e-12).forEach((v, i) => {
    axes += `<line x1="${f(left)}" x2="${f(left + major)}" y1="${f(Y(v))}" y2="${f(Y(v))}"/>`;
    axes += `<text x="${f(left - 3)}" y="${f(Y(v) + TICK_PT * 0.35)}" text-anchor="end" stroke="none">${yLabels[i].replace('-', '−')}</text>`;
  });
  let plots = '', legend = '';
  const entries: { label: string; style: string }[] = [];
  series.forEach((s, n) => {
    const slot = s.colour ?? n;
    const colour = COLOURS[slot % COLOURS.length], dash = s.dashed ? '3 2' : DASHES[Math.floor(slot / COLOURS.length) % DASHES.length];
    const style = `stroke="${colour}"${dash ? ` stroke-dasharray="${dash}"` : ''}`;
    if (s.x.length === 1) plots += `<circle cx="${f(X(s.x[0]))}" cy="${f(Y(s.y[0]))}" r="1.5" fill="${colour}" stroke="none"/>`;
    else plots += `<path${s.id ? ` id="${escapeXml(s.id)}"` : ''} d="${s.x.map((v, i) => `${i ? 'L' : 'M'}${f(X(v))},${f(Y(s.y[i]))}`).join('')}" fill="none" stroke-width="1" stroke-linejoin="round" ${style}/>`;
    for (const position of s.markers ?? []) plots += `<line x1="${f(X(position))}" x2="${f(X(position))}" y1="${f(top)}" y2="${f(bottom)}" stroke="${colour}" stroke-width="0.5" stroke-dasharray="2 1.5"/>`;
    for (const [position, height] of s.sticks ?? []) plots += `<line x1="${f(X(position))}" x2="${f(X(position))}" y1="${f(Y(Math.min(Math.max(y0, 0), y1)))}" y2="${f(Y(height))}" stroke="${colour}" stroke-width="0.5"/>`;
    for (const [position, height, text] of s.labels ?? []) plots += `<text x="${f(X(position))}" y="${f(Y(height) + ((height < 0) !== reverseY ? TICK_PT : -2))}" text-anchor="middle" font-size="${f(TICK_PT * 0.85)}" fill="${INK}" stroke="none">${escapeXml(text)}</text>`;
    entries.push({ label: s.label, style });
  });
  if (options.legend && series.length > 1) {
    const rowHeight = TICK_PT + 3, inset = 6;
    if (legendAbove) {
      // Centred rows above the frame, used when every inside corner would cover data.
      const layout = legendLayout(entries.map(e => e.label), W - 16);
      layout.items.forEach(({ x, row }, n) => {
        const offset = (W - layout.rowWidths[row]) / 2, ly = top - (legendRows - row) * rowHeight + TICK_PT * 0.3;
        legend += `<line x1="${f(offset + x)}" x2="${f(offset + x + 14)}" y1="${f(ly - TICK_PT * 0.35)}" y2="${f(ly - TICK_PT * 0.35)}" stroke-width="1" ${entries[n].style}/><text x="${f(offset + x + 17)}" y="${f(ly)}">${escapeXml(entries[n].label)}</text>`;
      });
    } else {
      // Inside corner whose box crosses the fewest drawn segments (curves, sticks, markers).
      const boxWidth = 30 + TICK_PT * 0.6 * Math.max(...entries.map(e => e.label.length));
      const boxHeight = entries.length * rowHeight + 4;
      const segments: number[][] = [];
      for (const s of series) {
        for (let i = 1; i < s.x.length; i++) segments.push([X(s.x[i - 1]), Y(s.y[i - 1]), X(s.x[i]), Y(s.y[i])]);
        for (const [position, height] of s.sticks ?? []) segments.push([X(position), Y(0), X(position), Y(height)]);
        for (const position of s.markers ?? []) segments.push([X(position), top, X(position), bottom]);
      }
      const box = (r: number, t: number) => [r - boxWidth - inset, t, r, t + boxHeight + inset];
      const crossings = ([bx0, by0, bx1, by1]: number[]) => segments.filter(([ax, ay, cx, cy]) =>
        Math.max(ax, cx) >= bx0 && Math.min(ax, cx) <= bx1 && Math.max(ay, cy) >= by0 && Math.min(ay, cy) <= by1).length;
      const corners = [[right, top], [left + boxWidth + 2 * inset, top], [right, bottom - boxHeight - inset], [left + boxWidth + 2 * inset, bottom - boxHeight - inset]];
      const scored = corners.map(c => ({ c, n: crossings(box(c[0], c[1])) }));
      const best = scored.reduce((a, b) => b.n < a.n ? b : a);
      if (best.n > 0 && !legendAbove) return lineFigure(series, xAxis, yAxis, title, description, options, yFromZero, true, reverseX, reverseY);
      const [anchorRight, anchorTop] = best.c;
      entries.forEach((e, n) => {
        const ly = anchorTop + inset + n * rowHeight;
        legend += `<line x1="${f(anchorRight - 22)}" x2="${f(anchorRight - 8)}" y1="${f(ly - TICK_PT * 0.35)}" y2="${f(ly - TICK_PT * 0.35)}" stroke-width="1" ${e.style}/><text x="${f(anchorRight - 25)}" y="${f(ly)}" text-anchor="end">${escapeXml(e.label)}</text>`;
      });
    }
  }
  const id = `figure-${++figureCount}`;
  if (y0 < 0 && y1 > 0) plots += `<line x1="${f(left)}" x2="${f(right)}" y1="${f(Y(0))}" y2="${f(Y(0))}" stroke="${INK}" stroke-width="0.4"/>`;
  const clip = `<clipPath id="${id}-area"><rect x="${f(left)}" y="${f(top)}" width="${f(right - left)}" height="${f(bottom - top)}"/></clipPath>`;
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${widthCm}cm" height="${f(heightCm)}cm" viewBox="0 0 ${f(W)} ${f(H)}" role="img" aria-labelledby="${id}-title" aria-describedby="${id}-desc" font-family="${FONT}" font-size="${TICK_PT}"><title id="${id}-title">${escapeXml(title)}</title><desc id="${id}-desc">${escapeXml(description)}</desc><defs>${clip}</defs><rect width="100%" height="100%" fill="#ffffff"/>`
    + (options.title ? `<text x="${f((left + right) / 2)}" y="${f(TITLE_PT * 1.4)}" text-anchor="middle" font-size="${TITLE_PT}" fill="${INK}">${escapeXml(title)}</text>` : '')
    + `<g clip-path="url(#${id}-area)">${plots}</g><g stroke="${INK}" stroke-width="0.6" fill="${INK}">${axes}<rect x="${f(left)}" y="${f(top)}" width="${f(right - left)}" height="${f(bottom - top)}" fill="none"/></g>`
    + `<g fill="${INK}">${legend}<text x="${f((left + right) / 2)}" y="${f(H - 4)}" text-anchor="middle" font-size="${LABEL_PT}">${escapeXml(unitLabel(xAxis, xPower))}</text><text transform="translate(${f(LABEL_PT * 1.1)} ${f((top + bottom) / 2)}) rotate(-90)" text-anchor="middle" font-size="${LABEL_PT}">${escapeXml(unitLabel(yAxis, yPower))}</text></g></svg>`;
  return { svg, widthCm, heightCm, viewWidth: W, x: X, y: Y };
}

// --- Export ------------------------------------------------------------------------

export function save(blob: Blob, name: string) {
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a'); link.href = url; link.download = name; link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

const CRC_TABLE = Array.from({ length: 256 }, (_, n) => {
  let c = n;
  for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
  return c >>> 0;
});
function crc32(bytes: Uint8Array): number {
  let c = 0xffffffff;
  for (const b of bytes) c = CRC_TABLE[(c ^ b) & 0xff] ^ (c >>> 8);
  return (c ^ 0xffffffff) >>> 0;
}

/** Insert a pHYs chunk (pixels per metre) after IHDR so the PNG states its resolution. */
export function withResolution(png: Uint8Array, dpi: number): Uint8Array<ArrayBuffer> {
  const signature = [137, 80, 78, 71, 13, 10, 26, 10];
  if (!signature.every((b, i) => png[i] === b) || String.fromCharCode(...png.subarray(12, 16)) !== 'IHDR') throw Error('Not a PNG');
  const afterHeader = 8 + 8 + 13 + 4;
  const chunk = new Uint8Array(21), view = new DataView(chunk.buffer);
  const perMetre = Math.round(dpi / 0.0254);
  view.setUint32(0, 9); chunk.set([...'pHYs'].map(c => c.charCodeAt(0)), 4);
  view.setUint32(8, perMetre); view.setUint32(12, perMetre); chunk[16] = 1;   // unit: metre
  view.setUint32(17, crc32(chunk.subarray(4, 17)));
  const out = new Uint8Array(png.length + chunk.length);
  out.set(png.subarray(0, afterHeader)); out.set(chunk, afterHeader); out.set(png.subarray(afterHeader), afterHeader + chunk.length);
  return out;
}

async function rasterise(figure: Figure, dpi: number): Promise<HTMLCanvasElement> {
  const url = URL.createObjectURL(new Blob([figure.svg], { type: 'image/svg+xml' }));
  try {
    const img = new Image();
    await new Promise<void>((resolve, reject) => {
      const timer = setTimeout(() => { img.src = ''; reject(Error('Timed out')); }, 10_000);
      img.onload = () => { clearTimeout(timer); resolve(); };
      img.onerror = () => { clearTimeout(timer); reject(Error('Unreadable SVG')); };
      img.src = url;
    });
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(figure.widthCm / 2.54 * dpi); canvas.height = Math.round(figure.heightCm / 2.54 * dpi);
    const ctx = canvas.getContext('2d'); if (!ctx) throw Error('No 2D context');
    ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
    return canvas;
  } finally { URL.revokeObjectURL(url); }
}

export type RasterFormat = 'png' | 'tiff';

/** Rasterise the figure SVG at `dpi` for its physical size: PNG with pHYs, or LZW TIFF
 * (RGB, resolution in pixels per inch) for journals that ask for TIFF. */
export async function figureRaster(figure: Figure, dpi: number, format: RasterFormat): Promise<Blob> {
  const canvas = await rasterise(figure, dpi);
  if (format === 'tiff') {
    const pixels = canvas.getContext('2d')!.getImageData(0, 0, canvas.width, canvas.height).data;
    return new Blob([tiff(canvas.width, canvas.height, rgbOverWhite(pixels), dpi)], { type: 'image/tiff' });
  }
  const blob = await new Promise<Blob | null>(resolve => canvas.toBlob(resolve, 'image/png'));
  if (!blob) throw Error('Encoding failed');
  return new Blob([withResolution(new Uint8Array(await blob.arrayBuffer()), dpi)], { type: 'image/png' });
}
