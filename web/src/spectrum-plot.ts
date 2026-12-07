// Presentation of core-computed spectrum curves only; no scientific transformations here.
import { figureOptions, onFigureOptionsChange, exportDpi } from './figure-controls';
import { type Axis, type Figure, type FigureSeries, type RasterFormat, figureRaster, lineFigure, save } from './figure';

export type Series = FigureSeries & { sticks: [number, number][] };
const get = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const tick = (v: number) => Number(v.toPrecision(4)).toString();

export class SpectrumPlot {
  private figure: Figure | null = null;
  private draw: (() => Figure) | null = null;
  private revision = 0;
  private name = 'atomlyze-spectrum';
  private readonly panel = get('spectrum-plot');
  private readonly host = get('spectrum-chart');
  private readonly png = get<HTMLButtonElement>('spectrum-png');
  private readonly tiff = get<HTMLButtonElement>('spectrum-tiff');
  private readonly message = get('spectrum-status');

  constructor() {
    get('spectrum-svg').addEventListener('click', () => {
      if (this.figure) save(new Blob([this.figure.svg], { type: 'image/svg+xml;charset=utf-8' }), `${this.name}.svg`);
    });
    this.png.addEventListener('click', () => void this.exportRaster('png', this.png));
    this.tiff.addEventListener('click', () => void this.exportRaster('tiff', this.tiff));
    onFigureOptionsChange('spectrum', () => this.render());
  }

  clear() { this.revision++; this.figure = null; this.draw = null; this.host.replaceChildren(); this.panel.hidden = true; this.message.textContent = ''; }

  show(series: Series[], title: string, xAxis: Axis, yAxis: Axis, name: string, stickMode: boolean, heading = 'Spectrum', noun: [string, string] = ['spectrum curve', 'spectrum curves'], reverseX = false, reverseY = false) {
    this.clear();
    get('spectrum-plot-heading').textContent = heading;
    if (!series.length || series.some(s => s.x.length !== s.y.length || s.x.length < 2)) throw Error('Invalid plot data');
    this.name = name;
    const plotted = series.map(s => ({ ...s, sticks: stickMode ? s.sticks : [] }));
    const xs = series.flatMap(s => [s.x[0], s.x[s.x.length - 1]]);
    const peak = Math.max(...plotted.flatMap(s => [...s.y, ...s.sticks.map(p => p[1])]));
    const description = `${series.length} ${series.length === 1 ? 'curve' : 'curves'} from ${tick(Math.min(...xs))} to ${tick(Math.max(...xs))} ${xAxis.unit}; maximum ${tick(peak)} ${yAxis.unit}.`;
    this.draw = () => lineFigure(plotted, xAxis, yAxis, title, description, figureOptions('spectrum'), true, false, reverseX, reverseY);
    this.render();
    this.panel.hidden = false;
    this.message.textContent = `${series.length} ${noun[series.length === 1 ? 0 : 1]} displayed. CSV contains every point.`;
  }

  private render() {
    if (!this.draw) return;
    this.revision++;
    this.figure = this.draw();
    this.host.innerHTML = this.figure.svg;
  }

  private async exportRaster(format: RasterFormat, button: HTMLButtonElement) {
    if (!this.figure || button.disabled) return;
    const revision = this.revision;
    button.disabled = true;
    try {
      const blob = await figureRaster(this.figure, exportDpi('spectrum'), format);
      if (revision === this.revision) save(blob, `${this.name}.${format === 'tiff' ? 'tif' : 'png'}`);
    } catch {
      if (revision === this.revision) this.message.textContent = `${format.toUpperCase()} export failed locally. Try SVG export instead.`;
    } finally { button.disabled = false; }
  }
}
