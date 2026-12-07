// Baseline TIFF 6.0 writer for figure rasters (P1c): 8-bit RGB, LZW compression (lossless),
// resolution in pixels per inch. Format: Adobe, TIFF Revision 6.0 (1992), sections 2-8 and
// 13 (LZW, with the code-width switch one code early as TIFF readers expect).

const ROWS_PER_STRIP_BYTES = 64 * 1024;

/** LZW-encode one strip: MSB-first codes of 9-12 bits, starting with Clear and ending with EOI. */
export function lzw(data: Uint8Array): Uint8Array {
  const out: number[] = [];
  let buffer = 0, bits = 0, width = 9;
  const emit = (code: number) => {
    buffer = (buffer << width) | code; bits += width;
    while (bits >= 8) { bits -= 8; out.push((buffer >>> bits) & 0xff); }
    buffer &= (1 << bits) - 1;
  };
  let table = new Map<number, number>();
  let next = 258;
  emit(256);
  if (!data.length) { emit(257); if (bits) out.push((buffer << (8 - bits)) & 0xff); return Uint8Array.from(out); }
  let prefix = data[0];
  for (let i = 1; i < data.length; i++) {
    const byte = data[i], key = prefix * 256 + byte;
    const found = table.get(key);
    if (found !== undefined) { prefix = found; continue; }
    emit(prefix);
    table.set(key, next++);
    if (next === 4094) { emit(256); table = new Map(); next = 258; width = 9; }
    else if (next === 1 << width) width++;
    prefix = byte;
  }
  emit(prefix);
  // The decoder adds one more entry when it reads this last code, so EOI uses the width
  // that applies after that entry.
  if (next + 1 === 1 << width && width < 12) width++;
  emit(257);
  if (bits) out.push((buffer << (8 - bits)) & 0xff);
  return Uint8Array.from(out);
}

/** A complete little-endian TIFF from packed RGB rows (width x height x 3 bytes). */
export function tiff(width: number, height: number, rgb: Uint8Array, dpi: number): Uint8Array<ArrayBuffer> {
  if (rgb.length !== width * height * 3 || width < 1 || height < 1) throw Error('Invalid raster');
  const rowBytes = width * 3;
  const rowsPerStrip = Math.max(1, Math.floor(ROWS_PER_STRIP_BYTES / rowBytes));
  const strips: Uint8Array[] = [];
  for (let row = 0; row < height; row += rowsPerStrip)
    strips.push(lzw(rgb.subarray(row * rowBytes, Math.min(height, row + rowsPerStrip) * rowBytes)));
  const entries = 13, n = strips.length;
  const ifdOffset = 8;
  const ifdSize = 2 + entries * 12 + 4;
  let extra = ifdOffset + ifdSize;
  const bitsOffset = extra; extra += 6;
  const xResOffset = extra; extra += 8;
  const yResOffset = extra; extra += 8;
  const offsetsOffset = extra; extra += n > 1 ? 4 * n : 0;
  const countsOffset = extra; extra += n > 1 ? 4 * n : 0;
  const dataStart = extra;
  const total = dataStart + strips.reduce((s, b) => s + b.length, 0);
  const bytes = new Uint8Array(total), view = new DataView(bytes.buffer);
  bytes.set([0x49, 0x49]); view.setUint16(2, 42, true); view.setUint32(4, ifdOffset, true);
  let p = ifdOffset;
  view.setUint16(p, entries, true); p += 2;
  const entry = (tag: number, type: number, count: number, value: number, short = false) => {
    view.setUint16(p, tag, true); view.setUint16(p + 2, type, true); view.setUint32(p + 4, count, true);
    if (short) view.setUint16(p + 8, value, true); else view.setUint32(p + 8, value, true);
    p += 12;
  };
  const SHORT = 3, LONG = 4, RATIONAL = 5;
  let offset = dataStart;
  const stripOffsets = strips.map(s => { const o = offset; offset += s.length; return o; });
  entry(256, LONG, 1, width);
  entry(257, LONG, 1, height);
  entry(258, SHORT, 3, bitsOffset);
  entry(259, SHORT, 1, 5, true);                       // LZW
  entry(262, SHORT, 1, 2, true);                       // RGB
  entry(273, LONG, n, n > 1 ? offsetsOffset : stripOffsets[0]);
  entry(277, SHORT, 1, 3, true);                       // samples per pixel
  entry(278, LONG, 1, rowsPerStrip);
  entry(279, LONG, n, n > 1 ? countsOffset : strips[0].length);
  entry(282, RATIONAL, 1, xResOffset);
  entry(283, RATIONAL, 1, yResOffset);
  entry(284, SHORT, 1, 1, true);                       // chunky (RGBRGB...)
  entry(296, SHORT, 1, 2, true);                       // resolution unit: inch
  view.setUint32(p, 0, true);                          // no further IFD
  for (let k = 0; k < 3; k++) view.setUint16(bitsOffset + 2 * k, 8, true);
  for (const at of [xResOffset, yResOffset]) { view.setUint32(at, Math.round(dpi), true); view.setUint32(at + 4, 1, true); }
  if (n > 1) strips.forEach((s, k) => { view.setUint32(offsetsOffset + 4 * k, stripOffsets[k], true); view.setUint32(countsOffset + 4 * k, s.length, true); });
  strips.forEach((s, k) => bytes.set(s, stripOffsets[k]));
  return bytes;
}

/** RGB bytes of an RGBA canvas, composited over white (figures have a white background). */
export function rgbOverWhite(rgba: Uint8ClampedArray): Uint8Array {
  const rgb = new Uint8Array((rgba.length / 4) * 3);
  for (let i = 0, j = 0; i < rgba.length; i += 4, j += 3) {
    const a = rgba[i + 3] / 255;
    rgb[j] = Math.round(rgba[i] * a + 255 * (1 - a));
    rgb[j + 1] = Math.round(rgba[i + 1] * a + 255 * (1 - a));
    rgb[j + 2] = Math.round(rgba[i + 2] * a + 255 * (1 - a));
  }
  return rgb;
}
