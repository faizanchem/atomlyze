// Presentation adapter for the self-hosted 3Dmol.js renderer (loaded only for this tool).
// Structures arrive already validated by the Python core; measurements use measure.ts.
import { angle, dihedral, distance, type Point } from './measure';
import { WIDTHS_CM, type Figure, lineFigure, save, withResolution } from './figure';
import { exportDpi, figureOptions } from './figure-controls';
import { rgbOverWhite, tiff } from './tiff';

export interface ViewerFrame { label: string; energy: number | null; atoms: [string, Point][] }
export interface ViewerMode { number: number; frequency_cm1: number; symmetry: string; ir: number | null; displacements: Point[] }
export interface ViewerModel { renderer_format: string; text: string; atoms: [string, Point][]; source_format: string;
  frames?: ViewerFrame[]; frame?: number; modes?: ViewerMode[]; mode_atoms?: [string, Point][]; note?: string; spectra?: ViewerSpectrum[]; details?: string[] }
export interface ViewerSpectrum { kind: 'ir' | 'raman' | 'vcd'; x: number[]; y: number[] }
// Axes as the IR/Raman/VCD tool draws them by default (IR decreasing with peaks down).
const SPECTRUM_STYLE = {
  ir: { name: 'IR', y: { quantity: 'ε', unit: 'L mol⁻¹ cm⁻¹' }, reverse: true },
  raman: { name: 'Raman', y: { quantity: 'Raman activity', unit: 'Å⁴ amu⁻¹' }, reverse: false },
  vcd: { name: 'VCD', y: { quantity: 'Δε', unit: 'L mol⁻¹ cm⁻¹' }, reverse: false },
} as const;
const HARTREE_KJ_MOL = 2625.4996394799;   // CODATA 2018
const xyzText = (atoms: [string, Point][], comment: string, vectors?: Point[]) =>
  `${atoms.length}\n${comment}\n` + atoms.map(([e, p], i) => [e, ...p, ...(vectors ? vectors[i] : [])].join(' ')).join('\n') + '\n';
const get = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
// Okabe-Ito colour-blind-safe pair for signed or paired isosurfaces.
const BLUE = '#0072B2', VERMILLION = '#D55E00';
/** Most recent measurements kept in the list, scene and CSV (bounded, never silent). */
export const HISTORY_LIMIT = 20;

interface Measurement {
  key: string; type: 'distance' | 'angle' | 'dihedral'; atoms: string; value: string; unit: 'angstrom' | 'degree';
  text: string; position: Point; line?: [Point, Point];
}
// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Viewer = any;

export class MoleculeViewer {
  private viewer: Viewer = null;
  private model: ViewerModel | null = null;
  private picked: number[] = [];
  private history: Measurement[] = [];
  private dropped = 0;
  private guides: Viewer[] = [];
  private residueMapped = 0;
  private residuePalette: Record<string, number> = {};
  private renderedAtoms = 0;
  private volumes: { cube: string; sign: 1 | -1; color: string }[] = [];
  private surfaces: unknown[] = [];
  private tap: { id: number; x: number; y: number; time: number } | null = null;
  private frames: ViewerFrame[] = [];
  private frameIndex = 0;
  private player: number | undefined;
  private lastTap: { x: number; y: number; time: number } | null = null;
  private readonly panel = get('viewer-panel');
  private readonly host = get('viewer-canvas');
  private readonly result = get('viewer-result');

  constructor() {
    for (const id of ['viewer-style', 'viewer-color', 'viewer-labels', 'viewer-annotation']) get(id).addEventListener('change', () => this.restyle());
    get('viewer-background').addEventListener('change', () => {
      const custom = get<HTMLSelectElement>('viewer-background').value === 'custom';
      get('viewer-background-custom-field').hidden = !custom;
      get<HTMLInputElement>('viewer-background-custom').disabled = !custom;
      this.restyle();
    });
    for (const event of ['input', 'change']) get('viewer-background-custom').addEventListener(event, () => this.restyle());
    get('viewer-reset').addEventListener('click', () => { if (this.viewer) { this.viewer.zoomTo(); this.viewer.render(); } });
    get('viewer-atoms').addEventListener('input', () => { this.picked = []; this.result.textContent = 'Enter atom numbers, then choose Measure.'; this.restyle(); });
    get('viewer-measure').addEventListener('click', () => this.measureTyped());
    get('viewer-xyz').addEventListener('click', () => this.downloadXyz());
    get('viewer-png').addEventListener('click', () => void this.screenshot('png'));
    get('viewer-tiff').addEventListener('click', () => void this.screenshot('tiff'));
    this.host.addEventListener('keydown', event => this.keyView(event));
    // Observe before the renderer's bubbling handlers; leave drag/pinch to it.
    this.host.addEventListener('touchstart', event => this.touchStart(event), { capture: true, passive: true });
    this.host.addEventListener('touchmove', event => this.touchMove(event), { capture: true, passive: true });
    this.host.addEventListener('touchend', event => this.touchEnd(event), { capture: true, passive: false });
    this.host.addEventListener('touchcancel', () => this.resetTaps(), { capture: true, passive: true });
    // A second contact outside the viewport must also invalidate the gesture.
    document.addEventListener('touchstart', event => { if (event.touches.length > 1) this.resetTaps(); }, { capture: true, passive: true });
    window.addEventListener('blur', () => this.resetTaps());
    document.addEventListener('visibilitychange', () => this.resetTaps());
    get('viewer-clear').addEventListener('click', () => this.clearSelection('Selection cleared. Recorded measurements are kept.'));
    get('viewer-history-clear').addEventListener('click', () => {
      this.resetHistory();
      this.result.textContent = 'Measurements cleared.';
      this.restyle();
    });
    get('viewer-history-csv').addEventListener('click', () => this.downloadHistory());
    // Frames of an output or trajectory, and normal-mode animation.
    get('viewer-frame').addEventListener('input', () => { this.stopPlaying(); this.setFrame(Number(get<HTMLInputElement>('viewer-frame').value) - 1); });
    get('viewer-play').addEventListener('click', () => this.togglePlay());
    get('viewer-mode').addEventListener('change', () => this.showMode());
    get('viewer-ir-plot').addEventListener('click', event => this.pickIr(event));
    get('viewer-spectrum').addEventListener('change', () => this.drawIr());
    for (const id of ['viewer-amplitude', 'viewer-arrows']) get(id).addEventListener('input', () => { if (get<HTMLSelectElement>('viewer-mode').value) this.showMode(); });
    get('viewer-pick').addEventListener('change', () => {
      this.pickStatus();
      // Recorded measurements have their own Clear button and are kept here.
      if (!this.picking()) this.clearSelection('Atom picking off. Selection cleared; recorded measurements are kept.');
    });
  }

  private picking() { return get<HTMLInputElement>('viewer-pick').checked; }

  private pickStatus() {
    get('viewer-pick-status').textContent = this.picking()
      ? 'Atom picking is on: click 2 atoms for a distance, 3 for an angle or 4 for a dihedral. The next click after a dihedral starts a new selection.'
      : 'Atom picking is off: clicks only move the view. Atom numbers can still be entered to measure.';
  }

  private clearSelection(message: string) {
    this.picked = [];
    get<HTMLInputElement>('viewer-atoms').value = '';
    this.result.textContent = message;
    this.restyle();
  }

  clear() {
    this.resetTaps();
    this.stopPlaying(); this.frames = []; this.frameIndex = 0;
    get('viewer-frames').hidden = true; get('viewer-modes').hidden = true;
    get<HTMLSelectElement>('viewer-mode').replaceChildren(new Option('None: show the structure', ''));
    get('viewer-energy-plot').replaceChildren(); get('viewer-ir-plot').replaceChildren(); this.irFigure = null;
    get<HTMLInputElement>('viewer-atoms').value = '';
    this.viewer?.clear?.(); this.viewer = null; this.model = null; this.picked = []; this.guides = [];
    this.volumes = []; this.surfaces = [];
    // Atom numbers refer to the replaced structure, so its measurements go too.
    this.resetHistory();
    this.residueMapped = 0; this.renderedAtoms = 0;
    get('viewer-color-note').hidden = true; get('viewer-color-note').textContent = '';
    get('viewer-details').replaceChildren(); get('viewer-details').hidden = true;
    this.host.replaceChildren(); this.panel.hidden = true; this.result.textContent = '';
  }

  async show(model: ViewerModel) {
    this.clear();
    this.panel.hidden = false;
    const $3Dmol = await import('3dmol/build/3Dmol.es6-min.js');
    this.model = model;
    this.viewer = $3Dmol.createViewer(this.host, { backgroundColor: 'white', antialias: true });
    this.viewer.addModel(model.text, model.renderer_format, { keepH: true });
    const atoms: { resn?: string }[] = this.viewer.selectedAtoms({});
    this.renderedAtoms = atoms.length;
    this.residuePalette = $3Dmol.residues.amino;
    this.residueMapped = atoms.filter(atom => atom.resn !== undefined && Object.hasOwn(this.residuePalette, atom.resn)).length;
    // Picking is gated per click so the in-memory preference survives model replacement.
    this.viewer.setClickable({}, true, (atom: { serial: number; index: number }) => { if (this.picking()) this.pick(atom.index); });
    this.restyle();
    this.viewer.zoomTo(); this.viewer.render();
    get('viewer-summary').textContent = `${model.atoms.length} atoms from ${model.source_format.toUpperCase()} · coordinates in Å.${model.note ? ` ${model.note[0].toUpperCase()}${model.note.slice(1)}.` : ''} Enter atom numbers (1 = first atom) or turn on atom picking to measure.`;
    const details = model.details ?? [];
    get('viewer-details').replaceChildren(...details.map(d => Object.assign(document.createElement('li'), { textContent: `${d}.` })));
    get('viewer-details').hidden = !details.length;
    this.pickStatus();
    this.setupMotion(model);
  }

  /** Frame slider with an energy profile, and the list of normal modes. */
  private setupMotion(model: ViewerModel) {
    this.frames = model.frames ?? [];
    this.frameIndex = model.frame ?? 0;
    get('viewer-frames').hidden = this.frames.length < 2;
    if (this.frames.length > 1) {
      const slider = get<HTMLInputElement>('viewer-frame');
      slider.max = String(this.frames.length); slider.value = String(this.frameIndex + 1);
      this.frameStatus();
    }
    const modes = model.modes ?? [];
    get('viewer-modes').hidden = !modes.length;
    get<HTMLSelectElement>('viewer-mode').replaceChildren(new Option('None: show the structure', ''), ...modes.map(m => new Option(
      `${m.number}: ${m.frequency_cm1 < 0 ? `${Math.abs(m.frequency_cm1).toFixed(1)}i (imaginary)` : m.frequency_cm1.toFixed(1)} cm⁻¹${m.symmetry ? ` · ${m.symmetry}` : ''}${m.ir === null ? '' : ` · IR ${m.ir.toFixed(1)} km/mol`}`, String(m.number))));
    this.listSpectra();
    this.drawIr();
  }

  /** The IR, Raman or VCD spectrum of the modes (computed in Python, as the
   *  spectrum tool draws it); clicking a band animates the nearest mode, which is marked. */
  private irFigure: Figure | null = null;
  private listSpectra() {
    const spectra = this.model?.spectra ?? [], choice = get<HTMLSelectElement>('viewer-spectrum');
    const kept = choice.value;
    choice.replaceChildren(...spectra.map(s => new Option(SPECTRUM_STYLE[s.kind].name, s.kind, false, s.kind === kept)));
    get('viewer-spectrum-field').hidden = spectra.length < 2;
  }
  private drawIr() {
    const plot = get('viewer-ir-plot'), spectra = this.model?.spectra ?? [];
    const spectrum = spectra.find(s => s.kind === get<HTMLSelectElement>('viewer-spectrum').value) ?? spectra[0];
    if (!spectrum) { plot.replaceChildren(); this.irFigure = null; return; }
    const style = SPECTRUM_STYLE[spectrum.kind];
    const number = Number(get<HTMLSelectElement>('viewer-mode').value);
    const mode = this.model?.modes?.find(m => m.number === number);
    this.irFigure = lineFigure([{ label: style.name, x: spectrum.x, y: spectrum.y, markers: mode && mode.frequency_cm1 > 0 ? [mode.frequency_cm1] : [] }],
      { quantity: 'Wavenumber', unit: 'cm⁻¹' }, style.y, `${style.name} spectrum of the modes`,
      `Calculated ${style.name} spectrum (Gaussian bands, FWHM 15 cm⁻¹); select a band to animate its mode`, { width: 'single', title: false, legend: false }, true, false, style.reverse, style.reverse);
    plot.innerHTML = this.irFigure.svg;
  }

  private pickIr(event: MouseEvent) {
    const figure = this.irFigure, svg = get('viewer-ir-plot').querySelector('svg'), modes = this.model?.modes ?? [];
    if (!figure || !svg) return;
    const box = svg.getBoundingClientRect();
    const sx = (event.clientX - box.left) * figure.viewWidth / box.width;
    const real = modes.filter(m => m.frequency_cm1 > 0);
    if (!real.length) return;
    const nearest = real.reduce((best, m) => Math.abs(figure.x(m.frequency_cm1) - sx) < Math.abs(figure.x(best.frequency_cm1) - sx) ? m : best);
    get<HTMLSelectElement>('viewer-mode').value = String(nearest.number);
    this.showMode();
  }

  private frameStatus() {
    const frame = this.frames[this.frameIndex];
    const energies = this.frames.map(f => f.energy);
    const known = energies.filter((e): e is number => e !== null);
    const lowest = known.length ? Math.min(...known) : null;
    get('viewer-frame-label').firstChild!.textContent = `Frame ${this.frameIndex + 1} of ${this.frames.length}`;
    get('viewer-frame-status').textContent = `${frame.label}` + (frame.energy === null || lowest === null ? '' : ` · E = ${frame.energy.toFixed(6)} Eh · ΔE = ${((frame.energy - lowest) * HARTREE_KJ_MOL).toFixed(2)} kJ/mol`);
    const plot = get('viewer-energy-plot');
    if (known.length < 2 || lowest === null) { plot.replaceChildren(); return; }
    const points = energies.map((e, i) => [i + 1, e] as const).filter((p): p is readonly [number, number] => p[1] !== null);
    const figure = lineFigure([{ label: 'Energy', x: points.map(p => p[0]), y: points.map(p => (p[1] - lowest) * HARTREE_KJ_MOL), markers: [this.frameIndex + 1] }],
      { quantity: 'Frame', unit: '' }, { quantity: 'ΔE', unit: 'kJ mol⁻¹' }, 'Energy along the frames', 'Relative electronic energy of each frame', { width: 'single', title: false, legend: false }, false);
    plot.innerHTML = figure.svg;
  }

  private setFrame(index: number) {
    if (!this.viewer || !this.model || !this.frames[index]) return;
    get<HTMLSelectElement>('viewer-mode').value = '';
    this.viewer.stopAnimate?.();
    this.frameIndex = index;
    const frame = this.frames[index];
    this.replaceModel(xyzText(frame.atoms, frame.label), frame.atoms);
    this.frameStatus();
  }

  /** Swap the drawn coordinates (same atoms) and keep the view; measurements refer to the old ones. */
  private replaceModel(text: string, atoms: [string, Point][]) {
    const v = this.viewer; if (!v || !this.model) return;
    v.removeAllModels();
    v.addModel(text, 'xyz', { keepH: true });
    this.model = { ...this.model, renderer_format: 'xyz', text, atoms };
    this.picked = [];
    if (this.history.length) { this.resetHistory(); this.result.textContent = 'Measurements cleared: the coordinates changed.'; }
    this.viewer.setClickable({}, true, (atom: { index: number }) => { if (this.picking()) this.pick(atom.index); });
    this.restyle();
  }

  private togglePlay() {
    if (this.player !== undefined) { this.stopPlaying(); return; }
    if (this.frames.length < 2) return;
    get('viewer-play').textContent = 'Stop'; get('viewer-play').setAttribute('aria-pressed', 'true');
    this.player = window.setInterval(() => {
      const next = (this.frameIndex + 1) % this.frames.length;
      get<HTMLInputElement>('viewer-frame').value = String(next + 1);
      this.setFrame(next);
    }, 250);
  }

  private stopPlaying() {
    if (this.player !== undefined) window.clearInterval(this.player);
    this.player = undefined;
    get('viewer-play').textContent = 'Play frames'; get('viewer-play').setAttribute('aria-pressed', 'false');
  }

  /** Animate the chosen normal mode (displacements scaled so the largest atom moves 1 unit). */
  private showMode() {
    const v = this.viewer, model = this.model; if (!v || !model) return;
    this.stopPlaying();
    v.stopAnimate?.();
    const number = Number(get<HTMLSelectElement>('viewer-mode').value);
    const mode = model.modes?.find(m => m.number === number);
    this.drawIr();
    if (!mode || !model.mode_atoms?.length) {
      const frame = this.frames[this.frameIndex];
      if (frame) this.replaceModel(xyzText(frame.atoms, frame.label), frame.atoms);
      else this.restyle();
      return;
    }
    const atoms = model.mode_atoms;
    this.replaceModel(xyzText(atoms, `mode ${mode.number}`, mode.displacements), atoms);
    const amplitude = Number(get<HTMLInputElement>('viewer-amplitude').value) || 0.8;
    const arrows = get<HTMLInputElement>('viewer-arrows').checked ? { radius: 0.05, color: '#E69F00', mid: 0.85 } : undefined;
    v.getModel().vibrate(12, amplitude, true, arrows);
    v.animate({ loop: 'backAndForth', reps: 0, interval: 60 });
    v.render();
    this.result.textContent = `Mode ${mode.number}: ${mode.frequency_cm1 < 0 ? `${Math.abs(mode.frequency_cm1).toFixed(1)}i cm⁻¹ (imaginary)` : `${mode.frequency_cm1.toFixed(1)} cm⁻¹`}${mode.symmetry ? `, ${mode.symmetry}` : ''}. Displacements are drawn to scale relative to each other, not in absolute units.`;
  }

  /** Show a structure with an orbital (Gaussian cube, bohr) as +/- isosurfaces. */
  async showOrbital(model: ViewerModel, cube: string, isovalue: number) {
    await this.showVolumes(model, [{ cube, sign: 1, color: BLUE }, { cube, sign: -1, color: VERMILLION }], isovalue);
  }

  /** Show two positive densities (hole blue, electron vermillion) at the same isovalue. */
  async showDensities(model: ViewerModel, hole: string, electron: string, isovalue: number) {
    await this.showVolumes(model, [{ cube: hole, sign: 1, color: BLUE }, { cube: electron, sign: 1, color: VERMILLION }], isovalue);
  }

  private async showVolumes(model: ViewerModel, volumes: { cube: string; sign: 1 | -1; color: string }[], isovalue: number) {
    await this.show(model);
    this.volumes = volumes;
    this.setIsovalue(isovalue);
    // Isosurfaces extend beyond the atoms: fit the structure, then leave a margin.
    this.viewer.zoomTo(); this.viewer.zoom(0.85); this.viewer.render();
  }

  /** Redraw every isosurface at its signed isovalue (a.u.); colour-blind-safe blue/vermillion. */
  setIsovalue(isovalue: number) {
    const v = this.viewer; if (!v || !this.volumes.length || !(isovalue > 0)) return;
    for (const surface of this.surfaces) v.removeShape(surface);
    this.surfaces = this.volumes.map(({ cube, sign, color }) => v.addVolumetricData(cube, 'cube', { isoval: sign * isovalue, color, opacity: 0.85 }));
    v.render();
  }

  private resetTaps() { this.tap = null; this.lastTap = null; }

  private touchStart(event: TouchEvent) {
    if (!this.viewer || !this.model || this.panel.hidden || event.touches.length !== 1) {
      this.resetTaps(); return;
    }
    const touch = event.touches[0];
    this.tap = { id: touch.identifier, x: touch.clientX, y: touch.clientY, time: event.timeStamp };
  }

  private touchMove(event: TouchEvent) {
    const touch = event.touches[0], tap = this.tap;
    if (!tap || event.touches.length !== 1 || touch.identifier !== tap.id || Math.hypot(touch.clientX - tap.x, touch.clientY - tap.y) > 10) this.resetTaps();
  }

  private touchEnd(event: TouchEvent) {
    const tap = this.tap, touch = event.changedTouches[0];
    this.tap = null;
    if (!this.viewer || !this.model || this.panel.hidden || !tap || event.touches.length !== 0 || event.changedTouches.length !== 1 || touch.identifier !== tap.id || event.timeStamp < tap.time || event.timeStamp - tap.time > 350 || Math.hypot(touch.clientX - tap.x, touch.clientY - tap.y) > 10) {
      this.resetTaps(); return;
    }
    const previous = this.lastTap;
    const current = { x: touch.clientX, y: touch.clientY, time: event.timeStamp };
    if (previous && event.timeStamp > previous.time && event.timeStamp - previous.time < 500 && Math.hypot(current.x - previous.x, current.y - previous.y) <= 40) {
      this.resetTaps();
      this.viewer.zoomTo(); this.viewer.render();
      if (event.cancelable) event.preventDefault();
    } else this.lastTap = current;
  }

  private keyView(event: KeyboardEvent) {
    const v = this.viewer;
    if (!v || !this.model || this.panel.hidden || event.defaultPrevented || event.altKey || event.ctrlKey || event.metaKey) return;
    const rotations: Record<string, [number, string]> = {
      ArrowLeft: [10, 'y'], ArrowRight: [-10, 'y'],
      ArrowUp: [10, 'x'], ArrowDown: [-10, 'x'],
    };
    if (rotations[event.key]) v.rotate(...rotations[event.key]);
    else if (event.key === '+' || event.key === '=') v.zoom(1.1);
    else if (event.key === '-' || event.key === '_') v.zoom(0.9);
    else if (event.key.toLowerCase() === 'r') v.zoomTo();
    else return;
    event.preventDefault();
    v.render();
  }

  private restyle() {
    const v = this.viewer; if (!v || !this.model) return;
    const style = get<HTMLSelectElement>('viewer-style').value;
    const color = get<HTMLSelectElement>('viewer-color').value;
    const scheme = color === 'rasmol' ? 'rasmol' : color === 'chain' ? 'chain' : 'Jmol';
    const note = get('viewer-color-note');
    note.hidden = color !== 'residue';
    note.textContent = color === 'residue' ? `Amino-acid residue colours: ${this.residueMapped} of ${this.renderedAtoms} rendered atoms mapped. Unmapped atoms retain default element colours; no residue names are inferred.` : '';
    // Use the pinned palette's own entries explicitly: unknown residue names can
    // otherwise collide with lookup-object keys such as 'map'. Atom colour is
    // the renderer's initial element/default colour, unaffected by restyling.
    const base = color === 'residue' ? {
      colorfunc: (atom: { resn?: string; color: number }) => atom.resn !== undefined && Object.hasOwn(this.residuePalette, atom.resn) ? this.residuePalette[atom.resn] : atom.color,
    } : color === 'spectrum' ? { color: 'spectrum' } : { colorscheme: scheme };
    const specs: Record<string, object> = {
      stick: { stick: { radius: 0.15, ...base } },
      'ball-and-stick': { stick: { radius: 0.12, ...base }, sphere: { scale: 0.25, ...base } },
      sphere: { sphere: { ...base } },
      line: { line: { ...base } },
      cartoon: { cartoon: { ...base } },
    };
    v.setStyle({}, specs[style] ?? specs.stick);
    const background = get<HTMLSelectElement>('viewer-background').value;
    v.setBackgroundColor(background === 'custom' ? get<HTMLInputElement>('viewer-background-custom').value : background);
    v.removeAllLabels();
    for (const guide of this.guides) v.removeShape(guide);
    this.guides = [];
    if (get<HTMLInputElement>('viewer-labels').checked) {
      this.model.atoms.forEach(([element, xyz], i) => v.addLabel(`${element}${i + 1}`, { position: { x: xyz[0], y: xyz[1], z: xyz[2] }, fontSize: 11, backgroundOpacity: 0.6 }));
    }
    if (get<HTMLInputElement>('viewer-annotation').checked) {
      for (const { text, position: [x, y, z], line } of this.history) {
        v.addLabel(text, { position: { x, y, z }, fontSize: 12, fontColor: 'black', backgroundColor: 'mintcream', backgroundOpacity: 0.9, inFront: true });
        if (line) {
          const [a, b] = line;
          this.guides.push(v.addLine({ start: { x: a[0], y: a[1], z: a[2] }, end: { x: b[0], y: b[1], z: b[2] }, color: 'red' }));
        }
      }
    }
    for (const index of this.picked) v.addStyle({ index }, { sphere: { color: '#ad5b13', scale: 0.35 } });
    v.render();
  }

  private pick(index: number) {
    if (!this.model || index < 0 || index >= this.model.atoms.length) return;
    // A new selection starts after four atoms (after a dihedral).
    this.picked = [...(this.picked.length >= 4 ? [] : this.picked), index];
    get<HTMLInputElement>('viewer-atoms').value = this.picked.map(i => i + 1).join(' ');
    this.report(this.picked);
    this.restyle();
  }

  private measureTyped() {
    const text = get<HTMLInputElement>('viewer-atoms').value.trim();
    const numbers = text ? text.split(/[\s,]+/).map(Number) : [];
    if (!this.model || numbers.length < 2 || numbers.length > 4 || !numbers.every(n => Number.isInteger(n) && n >= 1 && n <= this.model!.atoms.length)) {
      this.picked = []; this.restyle();
      this.result.textContent = `Enter 2, 3 or 4 atom numbers between 1 and ${this.model?.atoms.length ?? 0}.`; return;
    }
    this.picked = numbers.map(n => n - 1); this.report(this.picked); this.restyle();
  }

  private report(indices: number[]) {
    if (!this.model) return;
    const points = indices.map(i => this.model!.atoms[i][1]);
    const atoms = indices.map(i => `${this.model!.atoms[i][0]}${i + 1}`).join('–');
    if (points.length < 2) { this.result.textContent = `Selected ${atoms}. Choose more atoms to measure.`; return; }
    // The atom count fixes the measurement type, so the ordered indices identify it.
    const key = indices.join(',');
    const midpoint = (a: Point, b: Point): Point => [a[0] / 2 + b[0] / 2, a[1] / 2 + b[1] / 2, a[2] / 2 + b[2] / 2];
    let measurement: Measurement;
    try {
      if (points.length === 2) {
        const value = distance(points[0], points[1]).toFixed(4);
        measurement = { key, type: 'distance', atoms, value, unit: 'angstrom', text: `Distance ${atoms}: ${value} Å`, position: midpoint(points[0], points[1]), line: [points[0], points[1]] };
      } else if (points.length === 3) {
        const value = angle(points[0], points[1], points[2]).toFixed(2);
        measurement = { key, type: 'angle', atoms, value, unit: 'degree', text: `Angle ${atoms}: ${value}°`, position: points[1] };
      } else {
        const value = dihedral(points[0], points[1], points[2], points[3]).toFixed(2);
        measurement = { key, type: 'dihedral', atoms, value, unit: 'degree', text: `Dihedral ${atoms}: ${value}° (IUPAC sign)`, position: midpoint(points[1], points[2]) };
      }
    } catch (error) { this.result.textContent = error instanceof Error ? error.message : 'Measurement undefined.'; return; }
    this.result.textContent = measurement.text;
    // Re-measuring the same atoms immediately is not a new entry.
    if (this.history.at(-1)?.key === measurement.key) return;
    this.history.push(measurement);
    if (this.history.length > HISTORY_LIMIT) { this.history.shift(); this.dropped += 1; }
    this.renderHistory();
  }

  private resetHistory() {
    this.history = []; this.dropped = 0;
    this.renderHistory();
  }

  private renderHistory() {
    get('viewer-history-panel').hidden = this.history.length === 0;
    get<HTMLOListElement>('viewer-history').start = this.dropped + 1;
    get('viewer-history').replaceChildren(...this.history.map(({ text }) => Object.assign(document.createElement('li'), { textContent: text })));
    get('viewer-history-note').textContent = `Up to ${HISTORY_LIMIT} recent measurements are kept` + (this.dropped ? `; ${this.dropped} earlier ${this.dropped === 1 ? 'measurement was' : 'measurements were'} removed.` : '.');
  }

  /** The frame on screen (or the structure) as XYZ in Å, in the file's atom order. */
  private downloadXyz() {
    if (!this.model) return;
    const frame = this.frames[this.frameIndex];
    const comment = frame ? `Atomlyze: frame ${frame.label}${frame.energy === null ? '' : `, E = ${frame.energy} Eh`}` : `Atomlyze: structure from ${this.model.source_format.toUpperCase()}`;
    const url = URL.createObjectURL(new Blob([xyzText(frame ? frame.atoms : this.model.atoms, comment)], { type: 'chemical/x-xyz' }));
    const link = document.createElement('a'); link.href = url; link.download = frame ? `atomlyze-frame-${this.frameIndex + 1}.xyz` : 'atomlyze-structure.xyz'; link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  private downloadHistory() {
    const quote = (field: string | number) => `"${String(field).replaceAll('"', '""')}"`;
    const rows = [['number', 'type', 'atoms', 'value', 'unit'], ...this.history.map((m, i) => [i + 1 + this.dropped, m.type, m.atoms, m.value, m.unit])];
    const url = URL.createObjectURL(new Blob([rows.map(row => row.map(quote).join(',')).join('\r\n') + '\r\n'], { type: 'text/csv;charset=utf-8' }));
    const link = document.createElement('a'); link.href = url; link.download = 'atomlyze-measurements.csv'; link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  /** P1b: re-render the current view at the chosen journal width and resolution through
   * 3Dmol's own pixel-ratio path, capped at the graphics card's limit, then restore. */
  private async screenshot(format: 'png' | 'tiff') {
    if (!this.viewer) return;
    const canvas = this.viewer.getCanvas() as HTMLCanvasElement;
    const cssWidth = canvas.clientWidth, cssHeight = canvas.clientHeight;
    if (!cssWidth || !cssHeight) return;
    if (get<HTMLSelectElement>('viewer-fig-width').value === 'screen') {
      // Exactly the pixels on screen (for slides and web pages); no stated print size.
      if (format === 'png') {
        const link = document.createElement('a'); link.href = this.viewer.pngURI(); link.download = 'atomlyze-structure.png'; link.click();
        return;
      }
      const copy = document.createElement('canvas'); copy.width = canvas.width; copy.height = canvas.height;
      const ctx = copy.getContext('2d'); if (!ctx) return;
      ctx.drawImage(canvas, 0, 0);
      save(new Blob([tiff(copy.width, copy.height, rgbOverWhite(ctx.getImageData(0, 0, copy.width, copy.height).data), 96)], { type: 'image/tiff' }), 'atomlyze-structure.tif');
      return;
    }
    const dpi = exportDpi('viewer'), widthCm = WIDTHS_CM[figureOptions('viewer').width];
    const target = Math.round(widthCm / 2.54 * dpi);
    const gl = (canvas.getContext('webgl2') ?? canvas.getContext('webgl')) as WebGLRenderingContext | null;
    const limit = gl ? Math.min(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE), ...gl.getParameter(gl.MAX_VIEWPORT_DIMS)) : 4096;
    // Canvas sizes are truncated to whole pixels, so aim half a pixel above the target width.
    const scale = Math.min((target + 0.5) / cssWidth, limit / cssWidth, limit / cssHeight);
    let pixels: [number, number] = [0, 0];
    let effectiveDpi = dpi;
    const own = Object.getOwnPropertyDescriptor(window, 'devicePixelRatio');
    let blob: Blob;
    try {
      Object.defineProperty(window, 'devicePixelRatio', { configurable: true, get: () => scale });
      this.viewer.resize(); this.viewer.render();
      pixels = [canvas.width, canvas.height];
      effectiveDpi = Math.round(canvas.width / (widthCm / 2.54));
      if (format === 'png') {
        const png = await new Promise<Blob | null>(resolve => canvas.toBlob(resolve, 'image/png'));
        if (!png) throw Error('Encoding failed');
        blob = new Blob([withResolution(new Uint8Array(await png.arrayBuffer()), effectiveDpi)], { type: 'image/png' });
      } else {
        const copy = document.createElement('canvas'); copy.width = canvas.width; copy.height = canvas.height;
        const ctx = copy.getContext('2d'); if (!ctx) throw Error('No 2D context');
        ctx.drawImage(canvas, 0, 0);
        blob = new Blob([tiff(copy.width, copy.height, rgbOverWhite(ctx.getImageData(0, 0, copy.width, copy.height).data), effectiveDpi)], { type: 'image/tiff' });
      }
    } catch {
      this.result.textContent = `${format.toUpperCase()} export failed locally.`;
      return;
    } finally {
      if (own) Object.defineProperty(window, 'devicePixelRatio', own); else delete (window as { devicePixelRatio?: number }).devicePixelRatio;
      this.viewer.resize(); this.viewer.render();
    }
    save(blob, `atomlyze-structure.${format === 'tiff' ? 'tif' : 'png'}`);
    this.result.textContent = `Image saved: ${pixels[0]} × ${pixels[1]} pixels, ${widthCm} cm wide at ${effectiveDpi} dpi`
      + (effectiveDpi < dpi ? ` (your graphics card limits images to ${limit} pixels; choose a smaller width or resolution for ${dpi} dpi).` : '.');
  }
}
