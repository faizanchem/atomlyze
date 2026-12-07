// Presentation of core-computed points only. No alignment or scientific transformations.
import { exportDpi, figureOptions, onFigureOptionsChange } from './figure-controls';
import { type Figure, type RasterFormat, figureRaster, lineFigure, save } from './figure';

interface Point { frame: number; time: number; rmsd: number }
const get = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const svgNS = 'http://www.w3.org/2000/svg';

export class RmsdPlot {
  private points: Point[] = [];
  private first = 0;
  private last = 0;
  private revision = 0;
  private figure: Figure | null = null;
  private readonly panel = get('rmsd-plot');
  private readonly host = get('rmsd-chart');
  private readonly selected = get<HTMLInputElement>('rmsd-frame');
  private readonly start = get<HTMLInputElement>('rmsd-first');
  private readonly end = get<HTMLInputElement>('rmsd-last');
  private readonly message = get('rmsd-plot-status');
  private readonly png = get<HTMLButtonElement>('rmsd-png');
  private readonly tiff = get<HTMLButtonElement>('rmsd-tiff');

  constructor() {
    this.selected.addEventListener('input', () => this.inspect(Number(this.selected.value)));
    get('rmsd-apply').addEventListener('click', () => {
      const first = Number(this.start.value), last = Number(this.end.value);
      if (!this.start.value || !this.end.value || !Number.isInteger(first) || !Number.isInteger(last)
          || first < 0 || last < first || last >= this.points.length) {
        this.start.setAttribute('aria-invalid', 'true'); this.end.setAttribute('aria-invalid', 'true');
        this.message.textContent = 'Choose a valid first and last frame, in ascending order.'; return;
      }
      this.first = first; this.last = last; this.render();
    });
    get('rmsd-reset').addEventListener('click', () => {
      if (!this.points.length) return;
      this.first = 0; this.last = this.points.length - 1; this.render();
    });
    get('rmsd-svg').addEventListener('click', () => {
      if (this.figure) save(new Blob([this.figure.svg], {type: 'image/svg+xml;charset=utf-8'}), 'atomlyze-rmsd.svg');
    });
    this.png.addEventListener('click', () => void this.exportRaster('png', this.png));
    this.tiff.addEventListener('click', () => void this.exportRaster('tiff', this.tiff));
    onFigureOptionsChange('rmsd', () => this.render());
    this.host.addEventListener('click', event => {
      const svg = this.host.querySelector('svg');
      const figure = this.figure;
      if (!svg || !figure || !this.points.length) return;
      const bounds = svg.getBoundingClientRect();
      const start = figure.x(this.points[this.first].time), end = figure.x(this.points[this.last].time);
      const fraction = end === start ? 0 : Math.max(0, Math.min(1, ((event.clientX - bounds.left) * figure.viewWidth / bounds.width - start) / (end - start)));
      const target = this.points[this.first].time * (1 - fraction) + this.points[this.last].time * fraction;
      let lo = this.first, hi = this.last;
      while (lo < hi) { const mid = Math.floor((lo + hi) / 2); if (this.points[mid].time < target) lo = mid + 1; else hi = mid; }
      if (lo > this.first && target - this.points[lo - 1].time < this.points[lo].time - target) lo--;
      this.inspect(lo);
    });
  }

  clear() {
    this.revision++; this.points = []; this.figure = null; this.host.replaceChildren();
    this.panel.hidden = true; this.message.textContent = ''; get('rmsd-point').textContent = '';
  }

  show(csv: string) {
    this.clear();
    // The CSV is produced by the Python core adapter, never arbitrary user HTML.
    const rows = csv.trim().split('\n');
    if (rows.shift() !== 'frame,time_fs,rmsd_angstrom') throw Error('Invalid plot data');
    const points = rows.map(row => {
      const values = row.split(',').map(Number);
      if (values.length !== 3 || !values.every(Number.isFinite)) throw Error('Invalid plot data');
      return {frame: values[0], time: values[1], rmsd: values[2]};
    });
    if (!points.length || points.length > 100_000 || points.some((p, i) => p.frame !== i || p.time < 0 || p.rmsd < 0 || (i > 0 && p.time < points[i - 1].time))) throw Error('Invalid plot data');
    this.points = points; this.first = 0; this.last = points.length - 1;
    this.panel.hidden = false; this.render();
  }

  private render() {
    if (!this.points.length) return;
    this.revision++;
    this.start.removeAttribute('aria-invalid'); this.end.removeAttribute('aria-invalid');
    const times: number[] = [], values: number[] = [];
    for (let i = this.first; i <= this.last; i++) { times.push(this.points[i].time); values.push(this.points[i].rmsd); }
    // Every point is drawn; no decimation, smoothing or interpolation of values.
    this.figure = lineFigure([{ label: 'RMSD', x: times, y: values, id: 'rmsd-curve' }], { quantity: 'Time', unit: 'fs' }, { quantity: 'RMSD', unit: 'Å' },
      'Aligned RMSD', `Reference frame 0 · equal weights · frames ${this.first}–${this.last}. Time in femtoseconds; RMSD in angstroms. Lines connect calculated samples.`,
      figureOptions('rmsd'));
    this.host.innerHTML = this.figure.svg;
    this.start.value = String(this.first); this.end.value = String(this.last);
    this.start.max = this.end.max = String(this.points.length - 1);
    this.selected.min = String(this.first); this.selected.max = String(this.last);
    this.selected.disabled = this.first === this.last;
    this.message.textContent = `${this.last - this.first + 1} frames displayed. Image exports use this range; CSV keeps all frames.`;
    this.inspect(this.first);
  }

  private inspect(index: number) {
    if (!Number.isInteger(index) || index < this.first || index > this.last || !this.points.length) return;
    const p = this.points[index]; this.selected.value = String(index);
    get('rmsd-point').textContent = `Frame ${p.frame} · Time ${p.time} fs · RMSD ${p.rmsd} Å`;
    this.host.querySelector('#rmsd-marker')?.remove();
    const marker = document.createElementNS(svgNS, 'circle');
    if (!this.figure) return;
    // On-screen inspection marker only; never part of the exported figure.
    marker.id = 'rmsd-marker'; marker.setAttribute('cx', String(this.figure.x(p.time))); marker.setAttribute('cy', String(this.figure.y(p.rmsd)));
    marker.setAttribute('r', '2.5'); marker.setAttribute('fill', '#D55E00');
    this.host.querySelector('svg')?.append(marker);
  }

  private async exportRaster(format: RasterFormat, button: HTMLButtonElement) {
    if (!this.figure || button.disabled) return;
    const revision = this.revision;
    button.disabled = true;
    try {
      const blob = await figureRaster(this.figure, exportDpi('rmsd'), format);
      if (revision === this.revision) save(blob, `atomlyze-rmsd.${format === 'tiff' ? 'tif' : 'png'}`);
    } catch {
      if (revision === this.revision) this.message.textContent = `${format.toUpperCase()} export failed locally. Try SVG export instead.`;
    } finally { button.disabled = false; }
  }
}
