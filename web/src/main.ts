import routes from './routes.json';
import './style.css';
import { RmsdPlot } from './rmsd-plot';
import { SpectrumPlot, type Series } from './spectrum-plot';
import { MoleculeViewer, type ViewerModel } from './viewer';

const element = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const status = element<HTMLParagraphElement>('status');
const output = element<HTMLTextAreaElement>('output');
const diagnostics = element<HTMLPreElement>('diagnostics');
const cancel = element<HTMLButtonElement>('cancel');
const download = element<HTMLButtonElement>('download');
const downloadStructure = element<HTMLButtonElement>('download-structure');
const gaussianGeometry = element<HTMLSelectElement>('gaussian-geometry');
let structureText = '';
let structureBytes: Uint8Array | null = null;   // a binary secondary download (zip)
let worker: Worker | undefined;
let job = 0;
let busy = false;
let downloadText = '';
let downloadName = 'atomlyze.inp';
let resultNote = '';
let irKindShown = 'ir';     // The IR axis direction follows the spectrum type until changed
// Charge and multiplicity are prefilled from the file, or charge 0 and the lowest spin
// for the electron count. A value the user types is kept; 'auto' follows the charge.
let nuclearCharge: number | null = null;
let multiplicitySource: 'auto' | 'file' | 'user' = 'auto';
// "1 file", "2 files": counts in status lines read as sentences.
// Reasons from the readers end without a full stop; the status line adds one.
const reason = (text: string) => text.replace(/\.\s*$/, '');
const plural = (n: number, word: string, many = `${word}s`) => `${n} ${n === 1 ? word : many}`;
const lowestMultiplicity = (charge: number) => Math.abs((nuclearCharge ?? 0) - charge) % 2 === 0 ? 1 : 2;
let downloadBytes: Uint8Array | null = null;
const rmsdPlot = new RmsdPlot();
const spectrumPlot = new SpectrumPlot();
const moleculeViewer = new MoleculeViewer();
const tool = element<HTMLSelectElement>('tool');
const options: Record<string, {title: string; notice: string; accept: string; file: string}> = {
  orca: { title: 'Prepare an ORCA input', notice: '', accept: '.xyz,.mol,.sdf,.pdb,.gjf,.com,.mol2,.log,.out', file: 'Structures (.xyz, .mol, .sdf, .pdb, .gjf, .com, .mol2, .log, .out) in Å · one file, or up to 50 for a ZIP · up to 2 MB per file, 20 MB in total' },
  properties: { title: 'Tabulate ORCA and Gaussian properties', notice: 'Each value is the last one printed in its file; select it to see the line it came from. Missing values stay empty. Polarizabilities and NBO 7 analyses, when a file prints them, get their own tables. Normal termination is not taken as proof of convergence.', accept: '.out,.log,.txt', file: 'Gaussian or ORCA outputs (.log, .out) · up to 50 files · up to 25 MB per file, 100 MB in total' },
  'uv-vis': { title: 'Plot a UV–Vis or ECD spectrum', notice: 'Band areas follow the oscillator or rotatory strengths, so peak heights depend on the band width.', accept: '.log,.out,.csv,.txt,.dat', file: 'Gaussian or ORCA excited-state outputs, and an optional two-column experimental spectrum · up to 20 files · up to 25 MB per file' },
  dos: { title: 'Plot a density of states', notice: 'Each orbital is broadened to unit area, so the curve is in orbitals per eV. Dashed lines mark the HOMO.', accept: '.log,.out,.fchk,.fch,.molden,.input', file: 'Gaussian or ORCA outputs, or one .fchk or Molden file for partial DOS · up to 20 files · up to 25 MB per output and 150 MB for a wavefunction file' },
  'ir-raman': { title: 'Plot an IR, Raman or VCD spectrum', notice: 'Every mode is listed with its IR, Raman and VCD values; imaginary modes are listed but left out of the curve. No frequency scaling is applied unless you choose it.', accept: '.log,.out,.csv,.txt,.dat', file: 'Gaussian or ORCA frequency outputs, and an optional two-column experimental spectrum · up to 20 files · up to 25 MB per file' },
  rmsd: { title: 'Calculate aligned RMSD', notice: 'Every frame is aligned to the first (translation and rotation removed, equal atom weights). Use unwrapped coordinates. ORCA MD trajectories (name_traj.xyz) carry each frame’s time, which is used instead of the time between frames.', accept: '.xyz', file: 'XYZ trajectories with a fixed atom order, UTF-8 or UTF-16 with a byte-order mark · up to 20 files · up to 25 MB per file, 100 MB in total' },
  orbitals: { title: 'View molecular orbitals and densities', notice: 'Positive lobes are blue and negative ones vermilion. The default isovalue is 0.05 a.u., as in Multiwfn.', accept: '.fchk,.fch,.molden,.input', file: 'Gaussian .fchk or Molden file (ORCA: name.molden.input) · one file of up to 150 MB' },
  charges: { title: 'Compute atomic charges and bond orders', notice: 'Hirshfeld, CM5, ESP-fitted (CHELPG, MK), Mulliken, Löwdin and natural (NPA) charges, with Mayer and Wiberg bond orders. Hirshfeld uses Multiwfn’s built-in free atoms; CM5 corrects it to reproduce dipole moments. Expect under a minute for 20 atoms, about 4 minutes for 50 and 20 for 100; CHELPG and MK, which Advanced options can switch off, take a fifth to a third of that time.', accept: '.fchk,.fch,.molden,.input', file: 'Gaussian .fchk or Molden file (ORCA: name.molden.input), plus optional single-atom files for your own Hirshfeld free atoms · up to 20 files · up to 150 MB per file' },
  'hole-electron': { title: 'Analyse hole and electron distributions', notice: 'Print more coefficients for more reliable results: IOp(9/40=3) in Gaussian, a smaller TPrint in ORCA.', accept: '.fchk,.fch,.molden,.input,.log,.out,.json', file: 'Wavefunction (.fchk, .molden, .molden.input) and excited-state output (.log, .out); for ORCA full TD-DFT add name.json from orca_2json · up to 150 MB for the wavefunction and 50 MB for each other file' },
  viewer: { title: 'View structures, trajectories and vibrations in 3D', notice: 'Outputs show every geometry as a frame with its energy, and normal modes as animations when frequencies are present. Download XYZ saves the frame on screen.', accept: '.xyz,.mol,.sdf,.pdb,.gjf,.com,.mol2,.log,.out,.fchk,.fch,.molden,.input', file: 'Structure, output, trajectory or wavefunction (.xyz, .mol, .sdf, .pdb, .gjf, .mol2, .log, .out, .fchk, .molden) · one file of up to 25 MB, or 150 MB for a wavefunction file' },
  'gaussian-input': { title: 'Prepare a Gaussian input', notice: '', accept: '.xyz,.mol,.sdf,.pdb,.gjf,.com,.mol2,.log,.out', file: 'Structures (.xyz, .mol, .sdf, .pdb, .gjf, .com, .mol2, .log, .out) in Å · one file, or up to 50 for a ZIP · up to 2 MB per file, 20 MB in total' },
};
function clearResult() {
  rmsdPlot.clear(); spectrumPlot.clear(); moleculeViewer.clear();
  output.value = ''; diagnostics.textContent = ''; downloadText = ''; downloadBytes = null; download.disabled = true;
  element('table-view').hidden = true; element('properties-table').replaceChildren(); element('polar-table').replaceChildren(); element('table-source').textContent = '';
  structureText = ''; structureBytes = null; downloadStructure.disabled = true;
}
function resetBlocks() {
  gaussianGeometry.replaceChildren(new Option('Process the file to list its geometries', ''));
}
function inputChanged() {
  ++job; finish(); clearResult(); holeResult = null;
  status.textContent = 'Ready.';
}
// Every tool has one /tools/<name>/ URL (routes.json).
type Route = { path: string; tool: string; summary: string; help: string };
const routeTable = routes as Route[];
// Canonical URLs always name the production site, also on staging (which is noindexed by header).
const SITE_ORIGIN = 'https://atomlyze.com';
// The home page's description; scripts/route_pages.py checks it equals index.html's.
const HOME_SUMMARY = 'Prepare ORCA and Gaussian inputs, read their outputs, plot spectra and analyse wavefunctions, all in your browser. Files are never uploaded.';
const primaryRoute = (id: string) => routeTable.find(r => r.tool === id);
const routeFor = (pathname: string) => routeTable.find(r => r.path === (pathname.endsWith('/') ? pathname : pathname + '/'));
function applyHead(route: Route | undefined) {
  const selected = options[tool.value];
  document.title = route ? `${selected.title} · Atomlyze` : 'Atomlyze · Computational chemistry toolkit';
  // Same text as the static page of this route (scripts/route_pages.py).
  const summary = route ? route.summary : HOME_SUMMARY;
  document.querySelector('meta[name="description"]')?.setAttribute('content', summary);
  document.querySelector('meta[property="og:title"]')?.setAttribute('content', document.title);
  document.querySelector('meta[property="og:description"]')?.setAttribute('content', summary);
  let canonical = document.querySelector<HTMLLinkElement>('link[rel="canonical"]');
  if (!canonical) { canonical = document.createElement('link'); canonical.rel = 'canonical'; document.head.append(canonical); }
  canonical.setAttribute('href', SITE_ORIGIN + (route ? route.path : '/'));
}
// `initial` applies the tool's settings even when the static default already matches it.
function showRoute(pathname: string, initial = false) {
  const route = routeFor(pathname);
  const id = route?.tool ?? 'orca';
  if (initial || tool.value !== id) { tool.value = id; tool.dispatchEvent(new CustomEvent('change', { detail: 'route' })); }
  applyHead(route);
}
window.addEventListener('popstate', () => showRoute(location.pathname));
tool.addEventListener('change', event => {
  if ((event as CustomEvent).detail === 'route') return;
  const route = primaryRoute(tool.value);
  if (route && location.pathname !== route.path) history.pushState(null, '', route.path);
  applyHead(route);
});
// Wide screens list the chooser's groups as links to each tool's URL; the chooser stays the single source.
const toolLinks = [...tool.querySelectorAll('optgroup')].map(group => {
  const links = [...group.querySelectorAll('option')].map(option => {
    const link = Object.assign(document.createElement('a'), { href: primaryRoute(option.value)?.path ?? '/', textContent: option.textContent });
    link.dataset.tool = option.value;
    link.addEventListener('click', event => {
      if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
      event.preventDefault();
      if (tool.value !== option.value) { tool.value = option.value; tool.dispatchEvent(new Event('change')); }
    });
    return link;
  });
  const list = document.createElement('ul');
  list.append(...links.map(link => { const item = document.createElement('li'); item.append(link); return item; }));
  element('tool-nav').append(Object.assign(document.createElement('p'), { className: 'nav-group', textContent: group.label }), list);
  return links;
}).flat();
tool.addEventListener('change', () => {
  for (const link of toolLinks) {
    if (link.dataset.tool === tool.value) link.setAttribute('aria-current', 'page'); else link.removeAttribute('aria-current');
  }
  element('tool-group').textContent = (tool.selectedOptions[0].parentElement as HTMLOptGroupElement).label;
});
tool.addEventListener('change', () => {
  inputChanged();
  const selected = options[tool.value];
  element('tool-title').textContent = selected.title;
  // Each tool's section of the user manual (/help/, built from docs/USER-MANUAL.md).
  element<HTMLAnchorElement>('tool-help').href = `/help/#${primaryRoute(tool.value)?.help ?? ''}`;
  // One caveat per line: the full notice text, split at sentence ends only.
  const notes = document.createElement('ul');
  notes.append(...selected.notice.split(/(?<=[.!?])\s+(?=[A-Z(“"])/).map(sentence => Object.assign(document.createElement('li'), { textContent: sentence })));
  element('tool-notice').replaceChildren(notes);
  element('tool-notice').hidden = !selected.notice;
  element('file-label').textContent = selected.file;
  const input = element<HTMLInputElement>('file'); input.value = ''; input.accept = selected.accept;
  element('rmsd-options').hidden = tool.value !== 'rmsd';
  element('gaussian-options').hidden = true;
  const spectrum = ['uv-vis', 'ir-raman', 'dos'].includes(tool.value);
  element('uv-options').hidden = tool.value !== 'uv-vis';
  element('ir-options').hidden = tool.value !== 'ir-raman';
  updateSpectrumFields();
  element('orbital-options').hidden = tool.value !== 'orbitals';
  for (const id of ['orbital-choice', 'orbital-iso', 'orbital-quality', 'orbital-margin']) (element(id) as HTMLInputElement).disabled = tool.value !== 'orbitals';
  element('charge-options').hidden = tool.value !== 'charges';
  element('hole-options').hidden = tool.value !== 'hole-electron';
  for (const id of ['hole-state', 'hole-iso', 'hole-quality', 'hole-margin', 'hole-grid']) (element(id) as HTMLInputElement).disabled = tool.value !== 'hole-electron';
  for (const id of ['charge-grid', 'charge-scaled', 'charge-esp', 'charge-molden']) (element(id) as HTMLInputElement).disabled = tool.value !== 'charges';
  element('dos-options').hidden = tool.value !== 'dos';
  for (const id of ['dos-fwhm', 'dos-shape', 'dos-zero', 'dos-spin', 'dos-min', 'dos-max', 'dos-pdos', 'dos-fragments', 'dos-composition', 'dos-opdos']) (element(id) as HTMLInputElement).disabled = tool.value !== 'dos';
  updateLineShapes();
  const table = tool.value === 'properties' || spectrum;
  downloadStructure.hidden = !['charges', 'hole-electron'].includes(tool.value) && !table;
  downloadStructure.textContent = spectrum ? 'Download spectrum (.csv)' : tool.value === 'hole-electron' ? 'Download cubes and tables (.zip)' : 'Download table (.csv)';
  (input as HTMLInputElement).multiple = table || ['orca', 'gaussian-input', 'rmsd', 'hole-electron', 'charges'].includes(tool.value);
  resetBlocks();
  element<HTMLInputElement>('timestep').disabled = tool.value !== 'rmsd';
  element('orca-options').hidden = tool.value !== 'orca';
  element('orca-advanced').hidden = tool.value !== 'orca';
  for (const id of ['solvent', 'solvation', 'scf', 'opt-convergence', 'orca-keywords', 'orca-blocks']) (element(id) as HTMLInputElement).disabled = tool.value !== 'orca';
  const needsState = ['orca', 'gaussian-input'].includes(tool.value);
  element('orca-state').hidden = !needsState;
  element('state-help').hidden = !needsState;
  element('gaussian-input-options').hidden = tool.value !== 'gaussian-input';
  for (const id of ['g-method', 'g-basis', 'g-keywords', 'g-title', 'g-memory', 'g-processors', 'g-basis-input', 'g-before', 'g-after', 'g-job', 'g-solvent', 'g-dispersion', 'g-solvation', 'g-tight-scf', 'g-tight-opt']) (element(id) as HTMLInputElement).disabled = tool.value !== 'gaussian-input';
  element('orca-method').hidden = tool.value !== 'orca';
  for (const id of ['method', 'job']) element<HTMLSelectElement>(id).disabled = tool.value !== 'orca';
  updateJob();
  for (const id of ['cores', 'memory']) element<HTMLInputElement>(id).disabled = tool.value !== 'orca';
  for (const id of ['charge', 'multiplicity']) element<HTMLInputElement>(id).disabled = !needsState;
  element('generate').textContent = ['orca', 'gaussian-input'].includes(tool.value) ? 'Generate input' : 'Process file';
  element('output-label').textContent = ['orca', 'gaussian-input'].includes(tool.value) ? 'Generated input' : 'Results';
  download.textContent = tool.value === 'orbitals' ? 'Download orbital (.cube)' : spectrum ? 'Download details (.json)' : ['properties', 'charges', 'hole-electron'].includes(tool.value) ? 'Download table (.xlsx)' : tool.value === 'orca' ? 'Download .inp' : tool.value === 'gaussian-input' ? 'Download .gjf' : tool.value === 'rmsd' ? 'Download RMSD (.csv)' : 'Download results (.json)';
});

function updateJob() {
  const md = tool.value === 'orca' && element<HTMLSelectElement>('job').value === 'Molecular dynamics (MD)';
  element('md-options').hidden = !md;
  for (const id of ['md-timestep', 'md-temperature', 'md-steps']) element<HTMLInputElement>(id).disabled = !md;
  const tddft = tool.value === 'orca' && element<HTMLSelectElement>('job').value === 'Excited states (TD-DFT)';
  element('tddft-options').hidden = !tddft;
  for (const id of ['roots', 'triplets', 'full-tddft']) element<HTMLInputElement>(id).disabled = !tddft;
  const gTd = tool.value === 'gaussian-input' && element<HTMLSelectElement>('g-job').value === 'Excited states (TD-DFT)';
  element('g-td-options').hidden = !gTd;
  for (const id of ['g-states', 'g-triplets', 'g-tda']) element<HTMLInputElement>(id).disabled = !gTd;
}
for (const id of ['method', 'job', 'g-job']) element(id).addEventListener('change', () => { inputChanged(); updateJob(); });
for (const id of ['md-timestep', 'md-temperature', 'md-steps']) element(id).addEventListener('input', inputChanged);
// The arrows move the MD and RMSD time steps by 0.5 fs; any other positive value (e.g. 0.25 fs)
// is still accepted, so the step only constrains values on the 0.5 fs grid. The RMSD time step
// must be above zero (its min is 0 so that 0.5, 1, 1.5 … lie on the arrows' grid).
for (const id of ['md-timestep', 'timestep']) element(id).addEventListener('input', () => {
  const field = element<HTMLInputElement>(id);
  field.step = Number.isInteger(Number(field.value) * 2) ? '0.5' : 'any';
  if (id === 'timestep') field.setCustomValidity(field.value !== '' && Number(field.value) <= 0 ? 'Enter a time step greater than 0 fs.' : '');
});
for (const id of ['solvent', 'solvation', 'scf', 'opt-convergence', 'roots', 'triplets', 'full-tddft', 'orca-keywords', 'orca-blocks', 'g-solvent', 'g-solvation', 'g-dispersion', 'g-tight-scf', 'g-tight-opt', 'g-states', 'g-triplets', 'g-tda']) element(id).addEventListener('input', inputChanged);

function finish() {
  worker?.terminate(); worker = undefined; busy = false;
  cancel.disabled = true;
  element<HTMLButtonElement>('generate').disabled = false;
  document.querySelectorAll<HTMLButtonElement>('.probe').forEach(b => b.disabled = false);
}

// Hole-electron: the first run gives every state's indices; a state change only redraws.
type HoleState = { number: number; multiplicity: number | null; spin_squared: number | null; label: string; energy_ev: number; f: number | null; f_recomputed: number | null; norm: number; d: number; sr: number; h: number; h_ct: number | null; t: number | null; delta_sigma: number; pairs: string; ntos: string; hole_centroid: number[]; electron_centroid: number[]; d_vector: number[]; sigma_hole: number[]; sigma_electron: number[]; contributions: [number, string, number, number][] };
type HoleResult = { states: HoleState[]; notes: string[]; tables: Record<string, string>; xlsx: string };
type HoleReply = { error?: string; selected: number; hole_cube: string; electron_cube: string; cube_note: string; model: ViewerModel; zip: string; states?: HoleState[]; notes?: string[]; tables?: Record<string, string>; xlsx?: string };
let holeResult: HoleResult | null = null;

function showHoleResult(result: HoleResult, reply: HoleReply) {
  const choice = element<HTMLSelectElement>('hole-state');
  choice.replaceChildren(...result.states.map(s => new Option(`${s.number} · ${s.label} · ${s.energy_ev.toFixed(3)} eV${s.f === null ? '' : ` · f = ${s.f.toFixed(4)}`}`, String(s.number), false, s.number === reply.selected)));
  // Values that round to zero print without a sign (no "−0.000").
  const fixed = (v: number | null, digits = 3) => v === null ? '—' : (Math.abs(v) < 0.5 * 10 ** -digits ? 0 : v).toFixed(digits).replace('-', '−');
  const header = ['State', 'E (eV)', 'f', 'N', 'D (Å)', 'Sr', 'H (Å)', 't (Å)', 'Δσ (Å)'];
  const lines = result.states.map(s => [`${s.number} ${s.label}`, fixed(s.energy_ev), fixed(s.f, 4), fixed(s.norm, 4), fixed(s.d), fixed(s.sr), fixed(s.h), fixed(s.t), fixed(s.delta_sigma)]);
  const width = header.map((h, k) => Math.max(h.length, ...lines.map(l => l[k].length)));
  const row = (cells: string[]) => cells.map((c, k) => k ? c.padStart(width[k]) : c.padEnd(width[k])).join('  ');
  const chosen = result.states.find(s => s.number === reply.selected)!;
  const vector = (v: number[]) => `(${v.map(x => fixed(x)).join(', ')})`;
  const atoms = chosen.contributions.filter(c => Math.max(Math.abs(c[2]), Math.abs(c[3])) >= 1).map(([i, e, h, el]) => `${e}${i}`.padEnd(6) + `${fixed(h, 1).padStart(7)}${fixed(el, 1).padStart(10)}${fixed(el - h, 1).padStart(10)}`);
  output.value = ['Hole–electron indices (lengths in Å; N = captured norm of the printed amplitudes)', row(header), ...lines.map(row),
    '', `State ${chosen.number} (${chosen.label}, ${chosen.energy_ev.toFixed(3)} eV): ${chosen.pairs}`,
    `NTO pairs (weights): ${chosen.ntos}`,
    `Hole centroid ${vector(chosen.hole_centroid)} Å, electron centroid ${vector(chosen.electron_centroid)} Å, D vector ${vector(chosen.d_vector)} Å.`,
    `σ hole ${vector(chosen.sigma_hole)} Å, σ electron ${vector(chosen.sigma_electron)} Å; H_CT ${fixed(chosen.h_ct)} Å.`,
    ...(chosen.spin_squared === null ? [] : [`⟨S²⟩ ${fixed(chosen.spin_squared)} as printed.`]),
    ...(chosen.f === null ? [] : [`Oscillator strength printed ${fixed(chosen.f, 4)}, recomputed from the printed amplitudes ${fixed(chosen.f_recomputed, 4)}.`]),
    '', 'Atom contributions (%, atoms with at least 1%)', 'Atom     Hole  Electron  Electron−hole', ...atoms, '', ...result.notes, reply.cube_note].join('\n');
  downloadBytes = Uint8Array.from(atob(result.xlsx), c => c.charCodeAt(0)); downloadName = 'atomlyze-hole-electron.xlsx'; download.disabled = false;
  structureBytes = Uint8Array.from(atob(reply.zip), c => c.charCodeAt(0)); downloadStructure.disabled = false;
  finish();
}

// Properties table: one column per file (rows are properties), each printed value a button
// that shows the output line it was read from.
type Cell = string | number | null;
type PropertiesResult = { columns: [string, string][]; rows: Record<string, Cell>[]; sources: Record<string, [number, string]>[]; polar_columns: [string, string][]; polar_rows: Record<string, Cell>[]; nbo_columns: [string, string][]; nbo_rows: Record<string, Cell>[]; e2_columns: [string, string][]; e2_rows: Record<string, Cell>[]; failures: { file: string; reason: string }[]; csv: string | null; polar_csv: string | null; nbo_csv: string | null; e2_csv: string | null; xlsx: string | null };
const cellText = (value: Cell) => value === null ? '—' : typeof value === 'number' ? String(value).replace(/-/g, '−') : value;
function headerCell(name: string, unit: string, scope: 'col' | 'row') {
  const th = Object.assign(document.createElement('th'), { scope, textContent: name });
  if (unit) th.append(' ', Object.assign(document.createElement('span'), { className: 'unit', textContent: `(${unit})` }));
  return th;
}
function showProperties(data: PropertiesResult) {
  const source = element('table-source');
  const table = Object.assign(document.createElement('table'), { className: 'data-table' });
  const head = table.createTHead().insertRow();
  head.append(headerCell('Property', '', 'col'), ...data.rows.map(r => headerCell(String(r['File']), '', 'col')));
  const body = table.createTBody();
  for (const [name, unit] of data.columns.filter(([n]) => n !== 'File')) {
    const row = body.insertRow();
    row.append(headerCell(name, unit, 'row'));
    data.rows.forEach((r, k) => {
      const cell = row.insertCell(), found = data.sources[k][name];
      if (!found || r[name] === null) { cell.textContent = cellText(r[name]); return; }
      const button = Object.assign(document.createElement('button'), { type: 'button', className: 'cell', textContent: cellText(r[name]) });
      button.setAttribute('aria-pressed', 'false');
      button.setAttribute('aria-label', `${name}, ${r['File']}: ${cellText(r[name])}; show the source line`);
      button.addEventListener('click', () => {
        table.querySelectorAll('button[aria-pressed="true"]').forEach(b => b.setAttribute('aria-pressed', 'false'));
        button.setAttribute('aria-pressed', 'true');
        source.textContent = `${r['File']}, line ${found[0]}: ${found[1]}`;
      });
      cell.append(button);
    });
  }
  element('properties-table').replaceChildren(table);
  source.textContent = data.rows.length ? 'Select a value to see its source line.' : '';
  element('polar-view').hidden = !data.polar_rows.length;
  element('polar-table').replaceChildren(...(data.polar_rows.length ? [recordTable(data.polar_columns, data.polar_rows)] : []));
  element('nbo-view').hidden = !data.nbo_rows.length;
  element('e2-table').replaceChildren(...(data.e2_rows.length ? [recordTable(data.e2_columns, data.e2_rows)] : []));
  element('nbo-table').replaceChildren(...(data.nbo_rows.length ? [recordTable(data.nbo_columns, data.nbo_rows)] : []));
  extraCsv = { polar: data.polar_csv ?? '', e2: data.e2_csv ?? '', nbo: data.nbo_csv ?? '' };
  element('table-view').hidden = !data.rows.length;
  output.value = [...data.failures.map(f => `Not read: ${f.file}: ${f.reason}`), ...(data.polar_csv ? ['Polarizabilities are also the second sheet of the XLSX file.'] : []), ...(data.nbo_csv ? ['The NBO analysis is also in the XLSX file (sheets NBOs and E(2)).'] : [])].join('\n');
}
// One row per record (file, wavelength, NBO or delocalization), as in the downloads.
function recordTable(columns: [string, string][], rows: Record<string, Cell>[]) {
  const table = Object.assign(document.createElement('table'), { className: 'data-table' });
  table.createTHead().insertRow().append(...columns.map(([n, u]) => headerCell(n, u, 'col')));
  const body = table.createTBody();
  for (const r of rows) body.insertRow().append(...columns.map(([n]) => Object.assign(document.createElement('td'), { textContent: cellText(r[n]) })));
  return table;
}
let extraCsv = { polar: '', e2: '', nbo: '' };
for (const [id, key, name] of [['polar-csv', 'polar', 'polarizabilities'], ['e2-csv', 'e2', 'nbo-e2'], ['nbo-csv', 'nbo', 'nbos']] as const) element(id).addEventListener('click', () => {
  const url = URL.createObjectURL(new Blob([extraCsv[key]], { type: 'text/csv;charset=utf-8' }));
  const anchor = document.createElement('a'); anchor.href = url; anchor.download = `atomlyze-${name}.csv`; anchor.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});

// The Gaussian form; the stem (checkpoint name) is added per file.
function gaussianFields() {
  return { charge: element<HTMLInputElement>('charge').value, multiplicity: element<HTMLInputElement>('multiplicity').value, method: element<HTMLInputElement>('g-method').value, basis: element<HTMLInputElement>('g-basis').value, keywords: element<HTMLInputElement>('g-keywords').value, title: element<HTMLInputElement>('g-title').value, memory: element<HTMLInputElement>('g-memory').value, processors: element<HTMLInputElement>('g-processors').value, basisInput: element<HTMLTextAreaElement>('g-basis-input').value, before: element<HTMLTextAreaElement>('g-before').value, after: element<HTMLTextAreaElement>('g-after').value, jobType: element<HTMLSelectElement>('g-job').value, solvent: element<HTMLSelectElement>('g-solvent').value, solvation: element<HTMLSelectElement>('g-solvation').value, dispersion: element<HTMLSelectElement>('g-dispersion').value, tightScf: element<HTMLInputElement>('g-tight-scf').checked, tightOpt: element<HTMLInputElement>('g-tight-opt').checked, states: element<HTMLInputElement>('g-states').value, triplets: element<HTMLInputElement>('g-triplets').checked, tda: element<HTMLInputElement>('g-tda').checked };
}

function orcaOptions() {
  const value = (id: string) => element<HTMLInputElement>(id).value;
  const checked = (id: string) => element<HTMLInputElement>(id).checked;
  return { solvent: value('solvent'), solvation: value('solvation'), scf: value('scf'), tightOpt: value('opt-convergence') === 'tight',
           roots: value('roots'), triplets: checked('triplets'), fullTddft: checked('full-tddft'), keywords: value('orca-keywords'), blocks: value('orca-blocks') };
}

function start(task: string, payload: Record<string, unknown> = {}) {
  if (busy) return;
  busy = true;
  resultNote = '';
  const taskStem = String(payload.stem || 'atomlyze');
  const taskName = String(payload.name ?? '');
  const id = ++job;
  clearResult();
  cancel.disabled = false; element<HTMLButtonElement>('generate').disabled = true;
  document.querySelectorAll<HTMLButtonElement>('.probe').forEach(b => b.disabled = true);
  status.textContent = 'Loading local Python runtime…';
  worker = new Worker(new URL('./worker.ts', import.meta.url), { type: 'module' });
  worker.onmessage = event => {
    if (event.data.id !== job) return;
    if (event.data.kind === 'progress') { status.textContent = event.data.message; return; }
    if (event.data.kind === 'result') {
      if (['orca', 'gaussian-input'].includes(task) && event.data.result.selection_required) {
        element('gaussian-options').hidden = false;
        const geometries = event.data.result.geometries as { index: number; job: number; line: number; frame: string; atoms: number }[];
        gaussianGeometry.replaceChildren(new Option('Choose a geometry…', ''), ...geometries.map(g =>
          new Option(`${g.index} · job ${g.job} · line ${g.line} · ${g.frame} · ${g.atoms} atoms`, String(g.index))));
        status.textContent = `Several geometries found and ${event.data.result.reason || 'none is marked as optimized'}. Choose one, then generate again.`;
        finish(); return;
      }
      if (task === 'structure-info') {
        type Info = { error?: string; atoms: number; nuclear_charge: number; declared_state: [number, number] | null; declared_charge: number | null; source: string; geometry_note: string; selection_required: boolean; reason?: string; geometries?: { index: number; job: number; line: number; frame: string; atoms: number }[] };
        const data = event.data.result as Info;
        if (data.error !== undefined) { status.textContent = `Cannot read this structure: ${reason(data.error)}.`; finish(); return; }
        nuclearCharge = data.nuclear_charge;
        const charge = element<HTMLInputElement>('charge'), multiplicity = element<HTMLInputElement>('multiplicity');
        if (data.declared_state) {
          [charge.value, multiplicity.value] = data.declared_state.map(String);
          multiplicitySource = 'file';
        } else if (data.declared_charge !== null && data.declared_charge !== undefined) {
          charge.value = String(data.declared_charge); multiplicity.value = String(lowestMultiplicity(data.declared_charge)); multiplicitySource = 'auto';
        } else {
          charge.value = '0'; multiplicity.value = String(lowestMultiplicity(0)); multiplicitySource = 'auto';
        }
        const declaredCharge = data.declared_charge ?? null;
        const state = data.declared_state ? `charge and multiplicity taken from the ${data.source}` : declaredCharge !== null ? `charge ${declaredCharge} taken from the ${data.source} and multiplicity set to the lowest spin for ${nuclearCharge - declaredCharge} electrons` : `charge and multiplicity set to the lowest spin for ${nuclearCharge} electrons`;
        if (data.selection_required && data.geometries) {
          element('gaussian-options').hidden = false;
          gaussianGeometry.replaceChildren(new Option('Choose a geometry…', ''), ...data.geometries.map(g =>
            new Option(`${g.index} · job ${g.job} · line ${g.line} · ${g.frame} · ${g.atoms} atoms`, String(g.index))));
          status.textContent = `${taskName}: ${data.atoms} atoms; ${state}. Several geometries found and ${data.reason}: choose one, then generate the input.`;
        } else {
          const geometry = data.geometry_note ? ` Using the ${data.geometry_note}.` : '';
          status.textContent = `${taskName}: ${data.atoms} atoms; ${state}.${geometry} Choose the method and job, then generate the input.`;
        }
        finish(); return;
      }
      if (task === 'charges') {
        type Row = { atom: number; element: string; mulliken: number; lowdin: number; npa: number | null; npa_spin: number | null; hirshfeld: number | null; cm5: number | null; cm5_scaled: number | null; chelpg: number | null; mk: number | null; hirshfeld_spin: number | null; mulliken_spin: number | null; lowdin_spin: number | null };
        const data = event.data.result as { error?: string; rows: Row[]; notes: string[]; bonds: [number, number, number | null, number][]; csv: string; xlsx: string };
        if (data.error !== undefined) { status.textContent = `Cannot compute charges: ${reason(data.error)}.`; finish(); return; }
        const signed = (v: number | null) => v === null ? '—' : `${v >= 0 ? '+' : '−'}${Math.abs(v).toFixed(4)}`;
        const scaled = data.rows.some(r => r.cm5_scaled !== null), spin = data.rows.some(r => r.hirshfeld_spin !== null || r.mulliken_spin !== null);
        const natural = data.rows.some(r => r.npa !== null), fitted = data.rows.some(r => r.chelpg !== null);
        const header = ['Atom', 'Hirshfeld', 'CM5', ...(scaled ? ['1.2×CM5'] : []), ...(fitted ? ['CHELPG', 'MK'] : []), 'Mulliken', 'Löwdin', ...(natural ? ['NPA'] : []), ...(spin ? ['Spin (H)', 'Spin (M)', 'Spin (L)', ...(natural ? ['Spin (N)'] : [])] : [])];
        const lines = data.rows.map(r => [`${r.element}${r.atom}`, signed(r.hirshfeld), signed(r.cm5), ...(scaled ? [signed(r.cm5_scaled)] : []), ...(fitted ? [signed(r.chelpg), signed(r.mk)] : []), signed(r.mulliken), signed(r.lowdin), ...(natural ? [signed(r.npa)] : []), ...(spin ? [signed(r.hirshfeld_spin), signed(r.mulliken_spin), signed(r.lowdin_spin), ...(natural ? [signed(r.npa_spin)] : [])] : [])]);
        const symbol = (i: number) => data.rows[i - 1].element;
        const pair = (i: number, j: number) => `${symbol(i)}${i}–${symbol(j)}${j}`.padEnd(10);
        const bondLines = !data.bonds.length ? [] : natural
          ? ['', 'Bond orders (pairs with either index ≥ 0.1)', `${'Bond'.padEnd(10)}  Wiberg (NAO)   Mayer`, ...data.bonds.map(([i, j, w, m]) => `${pair(i, j)}  ${(w === null ? '—' : w.toFixed(4)).padStart(12)}  ${m.toFixed(4).padStart(6)}`)]
          : ['', 'Mayer bond orders ≥ 0.1', ...data.bonds.map(([i, j, , m]) => `${pair(i, j)}  ${m.toFixed(4)}`)];
        const width = header.map((h, k) => Math.max(h.length, ...lines.map(l => l[k].length)));
        const row = (cells: string[]) => cells.map((c, k) => k ? c.padStart(width[k]) : c.padEnd(width[k])).join('  ');
        output.value = ['Atomic charges (e)', row(header), ...lines.map(row), ...bondLines, '', ...data.notes].join('\n');
        downloadBytes = Uint8Array.from(atob(data.xlsx), c => c.charCodeAt(0)); downloadName = 'atomlyze-charges.xlsx'; download.disabled = false;
        structureText = data.csv; downloadStructure.disabled = false;
        status.textContent = `Complete: charges for ${plural(data.rows.length, 'atom')}.`;
        finish();
        return;
      }
      if (task === 'hole-electron') {
        const data = event.data.result as HoleReply;
        if (data.error !== undefined) { status.textContent = `Cannot analyse these files: ${reason(data.error)}.`; finish(); return; }
        if (data.states) holeResult = { states: data.states, notes: data.notes!, tables: data.tables!, xlsx: data.xlsx! };
        if (!holeResult) { finish(); return; }
        showHoleResult(holeResult, data);
        const current = job;
        const iso = Number(element<HTMLInputElement>('hole-iso').value) || 0.002;
        status.textContent = 'Loading the local 3D renderer…';
        moleculeViewer.showDensities(data.model, data.hole_cube, data.electron_cube, iso).then(() => { if (current === job) status.textContent = `Complete: ${plural(holeResult!.states.length, 'excited state')}; state ${data.selected} shown (hole blue, electron vermilion).`; })
          .catch((error: unknown) => { console.warn('3D renderer failed:', error instanceof Error ? error.message : String(error)); if (current === job) { moleculeViewer.clear(); status.textContent = 'The 3D view could not start, probably because WebGL is unavailable. The results and downloads are still here.'; } });
        return;
      }
      if (task === 'orbitals') {
        type Orbital = { key: string; spin: string; number: number; energy_ev: number; occupation: number; label: string };
        const data = event.data.result as { error?: string; model: ViewerModel; orbitals: Orbital[]; selected: string; name: string; cube: string; open_shell: boolean; grid: { shape: number[]; spacing_bohr: number; margin_bohr: number }; method: string; basis: string; source: string; charge: number; multiplicity: number; electrons: number[]; n_basis: number; orthonormality_error: number; density_note: string };
        if (data.error !== undefined) { status.textContent = `Cannot read this wavefunction: ${reason(data.error)}.`; finish(); return; }
        const choice = element<HTMLSelectElement>('orbital-choice');
        // Whole-molecule densities first, then every orbital.
        const densities = [new Option('Total electron density', 'density', false, data.selected === 'density'), ...(data.open_shell ? [new Option('Spin density (α − β)', 'spin', false, data.selected === 'spin')] : [])];
        choice.replaceChildren(...densities, ...data.orbitals.map(o => new Option(`${o.label ? o.label + ' · ' : ''}${o.spin === 'restricted' ? '' : o.spin + ' '}${o.number} · ${o.energy_ev.toFixed(3).replace('-', '−')} eV · occ. ${o.occupation}`, o.key, false, o.key === data.selected)));
        orbitalChoiceShown = data.selected;
        output.value = [`${data.method ? `${data.method}/${data.basis}` : `${data.source} (method and basis not recorded)`} · charge ${data.charge}, multiplicity ${data.multiplicity} · ${data.electrons[0]} α + ${data.electrons[1]} β electrons · ${data.n_basis} basis functions`,
          `Basis check: orbitals orthonormal to ${data.orthonormality_error.toExponential(1)}.`,
          `Shown: ${data.name} on a ${data.grid.shape.join(' × ')} grid (${data.grid.spacing_bohr} bohr spacing, ${data.grid.margin_bohr} bohr margin).`,
          ...(['density', 'spin'].includes(data.selected) ? [data.density_note] : []),
          'Atomic charges, spin populations and bond orders: use the charges tool with the same file.'].join('\n');
        const iso = Number(element<HTMLInputElement>('orbital-iso').value) || 0.05;
        downloadText = data.cube; downloadName = ['density', 'spin'].includes(data.selected) ? `atomlyze-${data.selected === 'spin' ? 'spin-density' : 'density'}.cube` : `atomlyze-orbital-${data.selected.replace(':', '-')}.cube`; download.disabled = false;
        finish();
        const current = job;
        status.textContent = 'Loading the local 3D renderer…';
        moleculeViewer.showOrbital(data.model, data.cube, iso).then(() => { if (current === job) status.textContent = `Complete: ${data.name}.`; })
          .catch((error: unknown) => { console.warn('3D renderer failed:', error instanceof Error ? error.message : String(error)); if (current === job) { moleculeViewer.clear(); status.textContent = 'The 3D view could not start, probably because WebGL is unavailable. The results and downloads are still here.'; } });
        return;
      }
      if (task === 'viewer') {
        const data = event.data.result as { model?: ViewerModel; error?: string };
        if (data.error !== undefined || !data.model) { status.textContent = `Cannot show this structure: ${reason(data.error ?? 'unknown error')}.`; finish(); return; }
        finish();
        const current = job;
        status.textContent = 'Loading the local 3D renderer…';
        moleculeViewer.show(data.model).then(() => { if (current === job) status.textContent = 'Complete.'; })
          .catch((error: unknown) => { console.warn('3D renderer failed:', error instanceof Error ? error.message : String(error)); if (current === job) { moleculeViewer.clear(); status.textContent = 'The 3D view could not start, probably because WebGL is unavailable.'; } });
        return;
      }
      else if (task === 'uv-vis' || task === 'ir-raman' || task === 'dos') {
        type Table = (string | number | null)[][];
        const data = event.data.result as { series: (Series & { experiment?: boolean })[]; failures: { file: string; reason: string }[]; notes: string[]; csv: string | null; table: Table | null; peaks: Table | null };
        const round = (v: string | number | null) => typeof v === 'number' ? Number(v.toPrecision(6)).toString() : v ?? '—';
        const tableText = (rows: Table | null) => rows && rows.length > 1 ? rows.map(r => r.map(round).join('\t')).join('\n') : '';
        output.value = [...data.notes, ...data.failures.map(f => `Not read: ${f.file}: ${f.reason}`),
          ...(data.peaks && data.peaks.length > 1 ? ['', 'Peaks', tableText(data.peaks)] : []),
          ...(data.table && data.table.length > 1 ? ['', task === 'uv-vis' ? 'Transitions' : 'Modes', tableText(data.table)] : [])].join('\n');
        if (data.series.length && data.csv) {
          try {
            if (task === 'dos') spectrumPlot.show(data.series, 'Density of states',
              { quantity: element<HTMLSelectElement>('dos-zero').value === 'homo' ? 'E − E(HOMO)' : 'Energy', unit: 'eV' },
              { quantity: 'DOS', unit: 'orbitals eV⁻¹' }, 'atomlyze-dos', true, 'Density of states', ['DOS curve', 'DOS curves']);
            else {
              const uv = task === 'uv-vis', kind = element<HTMLSelectElement>(uv ? 'uv-kind' : 'ir-kind').value;
              const unit = element<HTMLSelectElement>('uv-unit').value;
              const xAxis = !uv ? { quantity: 'Wavenumber', unit: 'cm⁻¹' } : unit === 'ev' ? { quantity: 'Energy', unit: 'eV' } : unit === 'cm-1' ? { quantity: 'Wavenumber', unit: 'cm⁻¹' } : { quantity: 'Wavelength', unit: 'nm' };
              const raman = element<HTMLSelectElement>('ir-raman').value;
              const yAxis = kind === 'uv' || (kind === 'ir' && element<HTMLSelectElement>('ir-unit').value === 'epsilon') ? { quantity: 'ε', unit: 'L mol⁻¹ cm⁻¹' }
                : kind === 'ecd' || kind === 'vcd' ? { quantity: 'Δε', unit: 'L mol⁻¹ cm⁻¹' }
                : kind === 'ir' ? { quantity: 'IR intensity', unit: 'km mol⁻¹' }
                : { quantity: raman === 'intensity' ? 'Raman intensity' : 'Raman activity', unit: raman === 'intensity' ? 'arb. units' : 'Å⁴ amu⁻¹' };
              const title = { uv: 'UV–Vis spectrum', ecd: 'ECD spectrum', ir: 'IR spectrum', raman: 'Raman spectrum', vcd: 'VCD spectrum' }[kind] ?? 'Spectrum';
              // Optional labels at the listed peaks of each calculated curve.
              const labelled = element<HTMLInputElement>(uv ? 'uv-labels' : 'ir-labels').checked && data.peaks
                ? data.series.map(s => ({ ...s, labels: data.peaks!.slice(1).filter(r => r[0] === s.label).map(r => [Number(r[1]), Number(r[2]), Number(Number(r[1]).toPrecision(xAxis.unit === 'eV' ? 3 : 4)).toString()] as [number, number, string]) }))
                : data.series;
              spectrumPlot.show(labelled, title, xAxis, yAxis, `atomlyze-${kind === 'uv' ? 'uv-vis' : kind}`, true, title, ['spectrum curve', 'spectrum curves'],
                !uv && element<HTMLSelectElement>('ir-axis').value === 'decreasing', !uv && element<HTMLSelectElement>('ir-peaks').value === 'down');
            }
          } catch { diagnostics.textContent = 'The plot could not be drawn; the values are in the CSV download.'; }
          structureText = data.csv; downloadStructure.disabled = false;
          downloadText = JSON.stringify({ notes: data.notes, failures: data.failures, peaks: data.peaks, table: data.table, series: data.series }, null, 2); downloadName = `atomlyze-${task}.json`; download.disabled = false;
        }
        status.textContent = data.series.length ? `Complete: ${plural(data.series.length, 'curve')}${data.failures.length ? `, ${plural(data.failures.length, 'file')} not read (reasons listed)` : ''}.` : 'No spectrum could be computed: reasons are listed below.';
        finish();
        return;
      }
      else if (task === 'properties') {
        const data = event.data.result as PropertiesResult;
        showProperties(data);
        if (data.xlsx && data.csv) {
          downloadBytes = Uint8Array.from(atob(data.xlsx), c => c.charCodeAt(0)); downloadName = 'atomlyze-properties.xlsx'; download.disabled = false;
          structureText = data.csv; downloadStructure.disabled = false;
        }
        const polar = new Set(data.polar_rows.map(r => r['File'])).size, nbo = new Set(data.nbo_rows.map(r => r['File'])).size;
        status.textContent = data.rows.length ? `Complete: ${plural(data.rows.length, 'file')} tabulated${polar ? `, polarizabilities from ${polar}` : ''}${nbo ? `, NBO analysis from ${nbo}` : ''}${data.failures.length ? `; ${plural(data.failures.length, 'problem')} listed below` : ''}.` : 'No file could be read: reasons are listed below.';
        finish();
        return;
      }
      else if (task === 'gaussian-input') {
        const data = event.data.result as { input?: string; error?: string; note?: string };
        if (data.error !== undefined) { status.textContent = `Cannot generate the Gaussian input: ${reason(data.error)}.`; finish(); return; }
        output.value = data.input!; downloadText = output.value; downloadName = `${taskStem}.gjf`; download.disabled = false;
        resultNote = data.note ?? '';
      }
      else if (task === 'orca-batch' || task === 'gaussian-batch') {
        const program = task === 'orca-batch' ? 'ORCA' : 'Gaussian';
        const data = event.data.result as { error?: string; notes?: string[]; entries: { source: string; name: string; renamed: boolean; state: string }[]; failures: { source: string; reason: string }[]; inputs: string[]; zip: string | null };
        if (data.error !== undefined) { status.textContent = `Cannot generate the ${program} inputs: ${reason(data.error)}.`; finish(); return; }
        output.value = [
          ...(data.notes ?? []).map(n => `Note: ${n}.`),
          ...data.failures.map(f => `Not converted: ${f.source}: ${f.reason}`),
          ...data.entries.map((e, i) => `==> ${e.name} (from ${e.source}; ${e.state}${e.renamed ? '; renamed to stay portable and unique' : ''}) <==\n${data.inputs[i]}`),
        ].join('\n\n');
        if (data.zip) { downloadBytes = Uint8Array.from(atob(data.zip), c => c.charCodeAt(0)); downloadName = `atomlyze-${program.toLowerCase()}-inputs.zip`; download.disabled = false; }
        status.textContent = data.zip
          ? `Complete: ${plural(data.entries.length, `${program} input`)} in one ZIP${data.entries.some(e => e.renamed) ? ' (some renamed, see below)' : ''}.`
          : `No ZIP: ${data.failures.length} of ${data.failures.length + data.entries.length} files could not be converted (reasons listed). Remove or fix them and generate again.`;
        finish();
        return;
      }
      else if (task === 'orca') {
        const data = event.data.result as { input?: string; error?: string; note?: string };
        if (data.error !== undefined) { status.textContent = `Cannot generate the ORCA input: ${reason(data.error)}.`; finish(); return; }
        output.value = data.input!; downloadText = output.value; downloadName = `${taskStem}.inp`; download.disabled = false;
        resultNote = data.note ?? '';
      }
      else if (task === 'rmsd' && 'trajectories' in event.data.result) {
        const data = event.data.result as { trajectories: { label: string; frames: number; csv: string; timesFromFile: boolean }[]; failures: { file: string; reason: string }[]; csv: string | null };
        const series: Series[] = data.trajectories.map(t => {
          const rows = t.csv.trim().split('\n').slice(1).map(line => line.split(',').map(Number));
          return { label: t.label, x: rows.map(r => r[1]), y: rows.map(r => r[2]), sticks: [] };
        });
        const round = (v: number) => Number(v.toPrecision(6));
        output.value = [
          ...series.map((s, i) => `${s.label}: ${data.trajectories[i].frames} frames · ${round(s.x[0])}–${round(s.x[s.x.length - 1])} fs · RMSD max ${round(Math.max(...s.y))}, final ${round(s.y[s.y.length - 1])} Å`),
          ...data.failures.map(f => `Not calculated: ${f.file}: ${f.reason}`),
          'Each trajectory uses its own first frame as reference and equal weights.',
          ...(data.trajectories.some(t => t.timesFromFile) ? [`Times read from ORCA’s frame comments for ${data.trajectories.filter(t => t.timesFromFile).map(t => t.label).join(', ')}; the others use the time between frames entered.`] : ['Times use the time between frames entered.']),
        ].join('\n');
        if (data.csv) {
          if (series.every(s => s.x.length > 1)) {
            try { spectrumPlot.show(series, 'RMSD', { quantity: 'Time', unit: 'fs' }, { quantity: 'RMSD', unit: 'Å' }, 'atomlyze-rmsd', false, 'RMSD', ['trajectory', 'trajectories']); }
            catch { diagnostics.textContent = 'The plot could not be drawn; the values are in the CSV download.'; }
          } else diagnostics.textContent = 'A trajectory with one frame cannot be drawn as a line; the values are in the CSV download.';
          downloadText = data.csv; downloadName = 'atomlyze-rmsd.csv'; download.disabled = false;
        }
        status.textContent = data.trajectories.length ? `Complete: ${plural(data.trajectories.length, 'trajectory', 'trajectories')}${data.failures.length ? `, ${data.failures.length} not calculated (reasons listed)` : ''}.` : 'No trajectory could be calculated: reasons are listed below.';
        finish();
        return;
      }
      else if (task === 'rmsd') {
        const data = event.data.result as {csv: string; frames: number; timesFromFile: boolean};
        output.value = `${data.frames} frames · reference: frame 0 · equal weights · ${data.timesFromFile ? 'times read from ORCA’s frame comments (the time between frames entered is not used)' : 'times from the time between frames entered'}\n` + data.csv.split('\n').slice(0, 201).join('\n');
        try { rmsdPlot.show(data.csv); } catch { rmsdPlot.clear(); diagnostics.textContent = 'The plot could not be drawn; the values are in the CSV download.'; }
        downloadText = data.csv; downloadName = 'atomlyze-rmsd.csv'; download.disabled = false;
      }
      else diagnostics.textContent = JSON.stringify(event.data.result, null, 2);
      status.textContent = `Complete.${resultNote ? ` ${resultNote}.` : ''}`;
    } else status.textContent = event.data.message;
    finish();
  };
  worker.onerror = event => { event.preventDefault(); if (id !== job) return; status.textContent = 'The browser stopped the calculation, possibly for lack of memory. Try a smaller file, or reload the page.'; finish(); };
  worker.postMessage({ version: 1, id, task, ...payload });
}

// Show only the spectrum settings that apply to the current choices.
function updateSpectrumFields() {
  const uv = tool.value === 'uv-vis', ir = tool.value === 'ir-raman';
  for (const id of ['uv-kind', 'uv-unit', 'uv-sigma', 'uv-shape', 'uv-shift', 'uv-min', 'uv-max', 'uv-conformers', 'uv-temperature', 'uv-labels', 'uv-scale-exp', 'uv-partial']) (element(id) as HTMLInputElement).disabled = !uv;
  for (const id of ['ir-kind', 'ir-fwhm', 'ir-axis', 'ir-peaks', 'ir-shape', 'ir-scaling', 'ir-min', 'ir-max', 'ir-conformers', 'ir-temperature', 'ir-labels', 'ir-scale-exp', 'ir-ordinate', 'ir-partial']) (element(id) as HTMLInputElement).disabled = !ir;
  const show = (id: string, on: boolean) => { element(`${id}-field`).hidden = !on; (element(id) as HTMLInputElement).disabled = !on; };
  show('uv-gauge', uv && element<HTMLSelectElement>('uv-kind').value === 'ecd');
  const unit = { nm: 'nm', ev: 'eV', 'cm-1': 'cm⁻¹' }[element<HTMLSelectElement>('uv-unit').value] ?? 'nm';
  element('uv-min-label').firstChild!.textContent = `From (${unit}, optional)`;
  element('uv-max-label').firstChild!.textContent = `To (${unit}, optional)`;
  const kind = element<HTMLSelectElement>('ir-kind').value;
  show('ir-unit', ir && kind === 'ir');
  show('ir-raman', ir && kind === 'raman');
  const intensity = ir && kind === 'raman' && element<HTMLSelectElement>('ir-raman').value === 'intensity';
  show('ir-incident', intensity); show('ir-raman-t', intensity);
  const scaling = element<HTMLSelectElement>('ir-scaling').value;
  show('ir-scale', ir && scaling === 'uniform'); show('ir-lambda1', ir && scaling === 'power'); show('ir-lambda2', ir && scaling === 'power');
  // IR spectra are usually drawn with wavenumbers decreasing and peaks down (transmittance style); Raman and VCD increasing and up.
  if (kind !== irKindShown) { element<HTMLSelectElement>('ir-axis').value = kind === 'ir' ? 'decreasing' : 'increasing'; element<HTMLSelectElement>('ir-peaks').value = kind === 'ir' ? 'down' : 'up'; irKindShown = kind; }
}
for (const id of ['uv-kind', 'uv-unit', 'ir-kind', 'ir-raman', 'ir-scaling']) element(id).addEventListener('change', () => { inputChanged(); updateSpectrumFields(); });
for (const id of ['uv-gauge', 'uv-shift', 'uv-conformers', 'uv-temperature', 'uv-labels', 'uv-scale-exp', 'ir-unit', 'ir-incident', 'ir-raman-t', 'ir-axis', 'ir-peaks', 'ir-lambda1', 'ir-lambda2', 'ir-conformers', 'ir-temperature', 'ir-labels', 'ir-scale-exp', 'ir-ordinate', 'uv-partial', 'ir-partial']) element(id).addEventListener('input', inputChanged);

// Line-shape controls: the UV width is σ for the Gaussian and the FWHM otherwise;
// the Gaussian weight applies to the pseudo-Voigt profile only.
const FWHM_PER_SIGMA = 2 * Math.sqrt(Math.log(2));
let uvShapeShown = 'gaussian';
function updateLineShapes() {
  const uvShape = element<HTMLSelectElement>('uv-shape').value;
  const gaussian = uvShape === 'gaussian';
  // Keep the band equally wide when switching between σ and FWHM.
  if (gaussian !== (uvShapeShown === 'gaussian')) {
    const width = element<HTMLInputElement>('uv-sigma');
    const current = Number(width.value);
    if (width.value.trim() && Number.isFinite(current)) width.value = String(Number((gaussian ? current / FWHM_PER_SIGMA : current * FWHM_PER_SIGMA).toPrecision(4)));
  }
  uvShapeShown = uvShape;
  element('uv-width-label').firstChild!.textContent = gaussian ? 'Band width σ (eV, half-width at 1/e)' : 'Band width FWHM (eV)';
  for (const [prefix, active] of [['uv', tool.value === 'uv-vis'], ['ir', tool.value === 'ir-raman'], ['dos', tool.value === 'dos']] as const) {
    const voigt = element<HTMLSelectElement>(`${prefix}-shape`).value === 'pseudo-voigt';
    element(`${prefix}-weight-field`).hidden = !voigt;
    element<HTMLInputElement>(`${prefix}-weight`).disabled = !(active && voigt);
  }
  const fragments = element<HTMLSelectElement>('dos-pdos').value === 'fragments';
  element('dos-fragments-field').hidden = !fragments;
  element<HTMLInputElement>('dos-fragments').disabled = !(tool.value === 'dos' && fragments);
}

element<HTMLFormElement>('form').addEventListener('submit', event => {
  event.preventDefault();
  const file = element<HTMLInputElement>('file').files?.[0];
  if (!file || busy) return;
  if (tool.value === 'hole-electron') {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length < 2 || files.length > 3) { clearResult(); status.textContent = 'Choose the wavefunction (.fchk or Molden) and the excited-state output of the same calculation; for ORCA full TD-DFT, the orca_2json file too.'; return; }
    if (files.some(f => f.size > (isWavefunction(f) ? WAVEFUNCTION_LIMIT : 50_000_000))) { clearResult(); status.textContent = 'The wavefunction file can be up to 150 MB and the other files up to 50 MB each.'; return; }
    const value = (id: string) => element<HTMLInputElement>(id).value;
    start('hole-electron', { files, hole: { state: value('hole-state'), quality: value('hole-quality'), margin: value('hole-margin'), grid: value('hole-grid') } });
    return;
  }
  if (['uv-vis', 'ir-raman', 'dos'].includes(tool.value)) {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length > 20 || files.some(f => f.size > (isWavefunction(f) ? WAVEFUNCTION_LIMIT : 25_000_000))) { clearResult(); status.textContent = 'Choose up to 20 files of up to 25 MB each (150 MB for a wavefunction file).'; return; }
    const value = (id: string) => element<HTMLInputElement>(id).value;
    const checked = (id: string) => element<HTMLInputElement>(id).checked;
    start(tool.value, { files, spectrum: tool.value === 'dos' ? { shape: value('dos-shape'), fwhm: value('dos-fwhm'), weight: value('dos-weight'), zero: value('dos-zero'), spin: value('dos-spin'), min: value('dos-min'), max: value('dos-max'), pdos: value('dos-pdos'), fragments: value('dos-fragments'), composition: value('dos-composition'), opdos: value('dos-opdos') } : tool.value === 'uv-vis' ? { kind: value('uv-kind'), unit: value('uv-unit'), shape: value('uv-shape'), sigma: value('uv-sigma'), weight: value('uv-weight'), min: value('uv-min'), max: value('uv-max'), shift: value('uv-shift'), gauge: value('uv-gauge'), conformers: value('uv-conformers'), temperature: value('uv-temperature'), scaleExperiment: checked('uv-scale-exp'), partialEnsemble: checked('uv-partial') } : { kind: value('ir-kind'), shape: value('ir-shape'), fwhm: value('ir-fwhm'), weight: value('ir-weight'), min: value('ir-min'), max: value('ir-max'), irUnit: value('ir-unit'), irOrdinate: value('ir-ordinate'), raman: value('ir-raman'), incident: value('ir-incident'), ramanTemperature: value('ir-raman-t'), scaling: value('ir-scaling'), scale: value('ir-scale'), lambda1: value('ir-lambda1'), lambda2: value('ir-lambda2'), conformers: value('ir-conformers'), temperature: value('ir-temperature'), scaleExperiment: checked('ir-scale-exp'), partialEnsemble: checked('ir-partial') } });
    return;
  }
  if (tool.value === 'properties') {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length > 50 || files.some(f => f.size > 25_000_000) || files.reduce((n, f) => n + f.size, 0) > 100_000_000) { clearResult(); status.textContent = 'Choose up to 50 outputs of up to 25 MB each, 100 MB in total.'; return; }
    start(tool.value, { files });
    return;
  }
  if (tool.value === 'orca' && element<HTMLInputElement>('file').files!.length > 1) {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length > 50 || files.some(f => f.size > 2_000_000) || files.reduce((n, f) => n + f.size, 0) > 20_000_000) { clearResult(); status.textContent = 'Choose up to 50 structure files of up to 2 MB each, 20 MB in total.'; return; }
    start('orca-batch', { files, options: orcaOptions(), lowestSpin: multiplicitySource === 'auto', charge: element<HTMLInputElement>('charge').value, multiplicity: element<HTMLInputElement>('multiplicity').value, method: element<HTMLSelectElement>('method').value, job: element<HTMLSelectElement>('job').value, mdTimestep: element<HTMLInputElement>('md-timestep').value, mdTemperature: element<HTMLInputElement>('md-temperature').value, mdSteps: element<HTMLInputElement>('md-steps').value, cores: Number(element<HTMLInputElement>('cores').value), memory: Number(element<HTMLInputElement>('memory').value) });
    return;
  }
  if (tool.value === 'gaussian-input' && element<HTMLInputElement>('file').files!.length > 1) {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length > 50 || files.some(f => f.size > 2_000_000) || files.reduce((n, f) => n + f.size, 0) > 20_000_000) { clearResult(); status.textContent = 'Choose up to 50 structure files of up to 2 MB each, 20 MB in total.'; return; }
    start('gaussian-batch', { files, gaussian: gaussianFields(), lowestSpin: multiplicitySource === 'auto' });
    return;
  }
  if (tool.value === 'rmsd' && element<HTMLInputElement>('file').files!.length > 1) {
    const files = [...element<HTMLInputElement>('file').files!];
    if (files.length > 20 || files.some(f => f.size > 25_000_000) || files.reduce((n, f) => n + f.size, 0) > 100_000_000) { clearResult(); status.textContent = 'Choose up to 20 trajectories of up to 25 MB each, 100 MB in total.'; return; }
    start('rmsd', { files, timestep: Number(element<HTMLInputElement>('timestep').value) });
    return;
  }
  if (file.size > (['orbitals', 'charges'].includes(tool.value) || (tool.value === 'viewer' && isWavefunction(file)) ? WAVEFUNCTION_LIMIT : ['rmsd', 'viewer'].includes(tool.value) ? 25_000_000 : 2_000_000)) { clearResult(); status.textContent = ['orbitals', 'charges'].includes(tool.value) ? 'The wavefunction file can be up to 150 MB.' : tool.value === 'rmsd' ? 'The trajectory can be up to 25 MB.' : tool.value === 'viewer' ? 'The file can be up to 25 MB, or 150 MB for a wavefunction file.' : 'The structure file can be up to 2 MB.'; return; }
  const format = file.name.includes('.') ? file.name.split('.').pop()!.toLowerCase() : '';
  if (tool.value === 'charges') {
    // The molecule's file, optionally with one single-atom file per element (own free atoms).
    const files = [...element<HTMLInputElement>('file').files!];
    const extension = (f: File) => f.name.includes('.') ? f.name.split('.').pop()!.toLowerCase() : '';
    if (files.some(f => !WAVEFUNCTION_FORMATS.includes(extension(f)))) { clearResult(); status.textContent = WAVEFUNCTION_HINT; return; }
    if (files.length > 20 || files.some(f => f.size > WAVEFUNCTION_LIMIT)) { clearResult(); status.textContent = 'Choose one molecular wavefunction file and up to 19 single-atom files, each up to 150 MB.'; return; }
    start('charges', { files, charges: { grid: element<HTMLSelectElement>('charge-grid').value, scaled: element<HTMLInputElement>('charge-scaled').checked, esp: element<HTMLInputElement>('charge-esp').checked, moldenCharge: element<HTMLInputElement>('charge-molden').value } });
    return;
  }
  if (tool.value === 'orbitals') {
    if (!WAVEFUNCTION_FORMATS.includes(format)) { clearResult(); status.textContent = WAVEFUNCTION_HINT; return; }
    const choice = element<HTMLSelectElement>('orbital-choice');
    start('orbitals', { file, orbitals: { orbital: choice.value, quality: element<HTMLSelectElement>('orbital-quality').value, margin: element<HTMLInputElement>('orbital-margin').value } });
    return;
  }
  if (tool.value === 'viewer' && !['xyz', 'mol', 'sdf', 'pdb', 'gjf', 'com', 'mol2', 'log', 'out', 'fchk', 'fch', 'molden', 'input'].includes(format)) { clearResult(); status.textContent = 'Choose a structure (.xyz, .mol, .sdf, .pdb, .gjf, .com, .mol2), a Gaussian or ORCA output (.log, .out) or a wavefunction (.fchk, .molden).'; return; }
  if (['orca', 'gaussian-input'].includes(tool.value) && !['xyz', 'mol', 'sdf', 'pdb', 'gjf', 'com', 'mol2', 'log', 'out'].includes(format)) { clearResult(); status.textContent = 'Choose a .xyz, .mol, .sdf, .pdb, .gjf, .com, .mol2, .log or .out file; the format is taken from the extension.'; return; }
  start(tool.value, { file, format, options: tool.value === 'orca' ? orcaOptions() : undefined, charge: element<HTMLInputElement>('charge').value, multiplicity: element<HTMLInputElement>('multiplicity').value, method: element<HTMLSelectElement>('method').value, job: element<HTMLSelectElement>('job').value, mdTimestep: element<HTMLInputElement>('md-timestep').value, mdTemperature: element<HTMLInputElement>('md-temperature').value, mdSteps: element<HTMLInputElement>('md-steps').value, stem: file.name.replace(/\.[^.]*$/, ''), geometry: ['orca', 'gaussian-input'].includes(tool.value) ? gaussianGeometry.value : undefined, gaussian: tool.value === 'gaussian-input' ? { format, stem: file.name.replace(/\.[^.]*$/, ''), ...gaussianFields() } : undefined, timestep: Number(element<HTMLInputElement>('timestep').value), cores: Number(element<HTMLInputElement>('cores').value), memory: Number(element<HTMLInputElement>('memory').value) });
});
cancel.addEventListener('click', () => { ++job; finish(); status.textContent = 'Cancelled.'; });
document.querySelectorAll<HTMLButtonElement>('.probe').forEach(button => button.addEventListener('click', () => start(button.dataset.task!)));
download.addEventListener('click', () => {
  const url = URL.createObjectURL(downloadBytes ? new Blob([downloadBytes as BlobPart], { type: downloadName.endsWith('.zip') ? 'application/zip' : 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet' }) : new Blob([downloadText], { type: 'text/plain;charset=utf-8' }));
  const anchor = document.createElement('a'); anchor.href = url; anchor.download = downloadName; anchor.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});

downloadStructure.addEventListener('click', () => {
  const url = URL.createObjectURL(structureBytes ? new Blob([structureBytes as BlobPart], { type: 'application/zip' }) : new Blob([structureText], { type: 'text/plain;charset=utf-8' }));
  const anchor = document.createElement('a'); anchor.href = url; anchor.download = tool.value === 'hole-electron' ? 'atomlyze-hole-electron.zip' : `atomlyze-${tool.value}.csv`; anchor.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});
element<HTMLInputElement>('file').addEventListener('change', () => {
  inputChanged(); resetBlocks();
  const files = element<HTMLInputElement>('file').files;
  element('gaussian-options').hidden = !(['orca', 'gaussian-input'].includes(tool.value) && files?.length === 1 && /\.(log|out)$/i.test(files[0].name));
  if (['orca', 'gaussian-input'].includes(tool.value)) download.textContent = (element<HTMLInputElement>('file').files?.length ?? 0) > 1 ? 'Download inputs (.zip)' : tool.value === 'orca' ? 'Download .inp' : 'Download .gjf';
});
// Dropped files use the same input and change handling as the picker; readers still
// validate every file. Drops elsewhere must not navigate away and lose the user's work.
const fileInput = element<HTMLInputElement>('file');
const dropZone = element('form');
const carriesFiles = (event: DragEvent) => event.dataTransfer?.types.includes('Files') ?? false;
for (const type of ['dragover', 'drop'] as const) window.addEventListener(type, event => { if (carriesFiles(event)) event.preventDefault(); });
dropZone.addEventListener('dragover', event => {
  if (!carriesFiles(event)) return;
  event.dataTransfer!.dropEffect = 'copy';
  dropZone.classList.add('dragging');
});
dropZone.addEventListener('dragleave', event => { if (!dropZone.contains(event.relatedTarget as Node | null)) dropZone.classList.remove('dragging'); });
dropZone.addEventListener('drop', event => {
  dropZone.classList.remove('dragging');
  const files = event.dataTransfer?.files;
  if (!files?.length) return;
  if (files.length > 1 && !fileInput.multiple) { status.textContent = 'This tool reads one file at a time.'; return; }
  fileInput.files = files;
  fileInput.dispatchEvent(new Event('change', { bubbles: true }));
  // The input tools report the dropped files themselves (E1: state read or batch rule).
  if (['orca', 'gaussian-input'].includes(tool.value)) return;
  status.textContent = `${files.length === 1 ? files[0].name : `${files.length} files`} ready. Choose “${element('generate').textContent}” to start.`;
});
// Wavefunction readers recognise the format by content; extensions only guard against wrong files.
const WAVEFUNCTION_FORMATS = ['fchk', 'fch', 'molden', 'input'];
// Wavefunction files may hold large unused arrays (a TD .fchk carries transition densities:
// 61 MB for 46 atoms), so they get their own limit; outputs and structures keep theirs.
const WAVEFUNCTION_LIMIT = 150_000_000;
const isWavefunction = (f: File) => WAVEFUNCTION_FORMATS.includes(f.name.includes('.') ? f.name.split('.').pop()!.toLowerCase() : '');
const WAVEFUNCTION_HINT = 'Choose a Gaussian formatted checkpoint (.fchk or .fch, made with formchk) or a Molden file (.molden, or ORCA’s .molden.input from orca_2mkl).';
// Built-in examples (web/public/examples/SOURCES.txt): synthetic files authored for
// Atomlyze or public cclib outputs. Fetched from this site only when asked for.
const WATER = 'water: neutral singlet (charge 0, multiplicity 1), as stated by the example';
const examples: Record<string, { file: string; also?: string; about: string }> = {
  orca: { file: 'water.xyz', about: `synthetic ${WATER}` },
  'gaussian-input': { file: 'water.xyz', about: `synthetic ${WATER}` },
  viewer: { file: 'gaussian16-raman.out', about: 'public Gaussian 16 B3LYP/STO-3G IR and Raman frequency output from cclib: choose a mode to animate it, and IR or Raman under the mode list' },
  orbitals: { file: 'gaussian16-dvb-sp.fchk', about: 'public Gaussian 16 B3LYP/STO-3G divinylbenzene checkpoint from cclib' },
  'hole-electron': { file: 'gaussian16-dvb-sp.fchk', also: 'gaussian16-td.out', about: 'public Gaussian 16 B3LYP/STO-3G divinylbenzene checkpoint and the TD calculation restarted from it, from cclib' },
  charges: { file: 'molden57-water-rhf.molden', about: 'public RHF/STO-3G water Molden file from cclib (GAMESS-US run, written by Molden 5.7)' },
  properties: { file: 'orca6-ir.out', also: 'gaussian16-polar.out', about: 'public ORCA 6.0.1 frequency output and Gaussian 16 Polar output (tryptophan) from cclib' },
  'uv-vis': { file: 'orca6-td.out', about: 'public ORCA 6.0.0 TD-DFT output from cclib (divinylbenzene, achiral, so its ECD is zero)' },
  'ir-raman': { file: 'gaussian16-raman.out', about: 'public Gaussian 16 B3LYP/STO-3G output from cclib with IR intensities and Raman activities; choose Raman under Spectrum' },
  // A wavefunction file, so the example shows partial DOS as well as the total (an output
  // has orbital energies but no coefficients).
  dos: { file: 'gaussian16-dvb-sp.fchk', about: 'public Gaussian 16 B3LYP/STO-3G divinylbenzene checkpoint from cclib; partial DOS by element is on by default' },
  rmsd: { file: 'water-trajectory.xyz', about: 'synthetic water trajectory' },
};
element('example').addEventListener('click', async () => {
  const example = examples[tool.value];
  const names = [example.file, ...(example.also ? [example.also] : [])];
  const responses = await Promise.all(names.map(name => fetch(`/examples/${name}`)));
  if (responses.some(r => !r.ok)) { status.textContent = 'The example could not be loaded. Check the connection and try again.'; return; }
  const files = new DataTransfer();
  for (const [k, response] of responses.entries()) files.items.add(new File([await response.blob()], names[k], { type: 'text/plain' }));
  fileInput.files = files.files;
  fileInput.dispatchEvent(new Event('change', { bubbles: true }));
  // The input tools read the example at once to fill in charge and multiplicity; that
  // reading reports the file instead.
  if (['orca', 'gaussian-input'].includes(tool.value)) return;
  status.textContent = `Example loaded: ${names.join(' and ')} (${example.about}). Choose “${element('generate').textContent}” to run it.`;
});
// Orbitals: choosing another orbital recomputes its grid; the isovalue only redraws.
// Isovalue defaults: 0.05 a.u. for orbitals and the total density, 0.005 for the spin density;
// a value the user typed is kept.
const ISO_DEFAULT = (key: string) => key === 'spin' ? '0.005' : '0.05';
let orbitalChoiceShown = '';
element('orbital-choice').addEventListener('change', () => {
  const key = element<HTMLSelectElement>('orbital-choice').value, iso = element<HTMLInputElement>('orbital-iso');
  if (iso.value === ISO_DEFAULT(orbitalChoiceShown)) iso.value = ISO_DEFAULT(key);
  orbitalChoiceShown = key;
  if (!busy && element<HTMLInputElement>('file').files?.length) element<HTMLFormElement>('form').requestSubmit();
});
element('hole-state').addEventListener('change', () => {
  const files = [...(element<HTMLInputElement>('file').files ?? [])];
  if (busy || files.length < 2 || files.length > 3) return;
  if (!holeResult) { element<HTMLFormElement>('form').requestSubmit(); return; }
  const value = (id: string) => element<HTMLInputElement>(id).value;
  start('hole-electron', { files, hole: { state: value('hole-state'), quality: value('hole-quality'), margin: value('hole-margin'), grid: value('hole-grid'), cube_only: true, tables: holeResult.tables } });
});
element('hole-iso').addEventListener('input', () => { const v = Number(element<HTMLInputElement>('hole-iso').value); if (v > 0 && v <= 1) moleculeViewer.setIsovalue(v); });
for (const id of ['hole-quality', 'hole-margin', 'hole-grid']) element(id).addEventListener('input', inputChanged);
element('orbital-iso').addEventListener('input', () => { const v = Number(element<HTMLInputElement>('orbital-iso').value); if (v > 0 && v <= 1) moleculeViewer.setIsovalue(v); });
for (const id of ['orbital-quality', 'orbital-margin']) element(id).addEventListener('input', inputChanged);
// A new file has its own orbitals: return to the HOMO default until it is read.
element<HTMLInputElement>('file').addEventListener('change', () => {
  element<HTMLSelectElement>('orbital-choice').replaceChildren(new Option('HOMO (default; the full list appears after reading the file)', ''));
  element<HTMLSelectElement>('hole-state').replaceChildren(new Option('Lowest state (default; the list appears after reading the files)', ''));
});
// Read the chosen structure once to prefill charge and multiplicity (and list the
// geometries of an output that has several). Several files: each uses its own state.
element<HTMLInputElement>('file').addEventListener('change', () => {
  if (!['orca', 'gaussian-input'].includes(tool.value)) return;
  const files = element<HTMLInputElement>('file').files;
  nuclearCharge = null; multiplicitySource = 'auto';
  if (files && files.length > 1) {
    status.textContent = `${files.length} files ready. A file that states its charge and multiplicity keeps them; the others use the charge entered here and their own lowest spin, unless you type a multiplicity for all of them. Choose “${element('generate').textContent}” to start.`;
    return;
  }
  if (files?.length !== 1) return;
  const format = files[0].name.includes('.') ? files[0].name.split('.').pop()!.toLowerCase() : '';
  if (!['xyz', 'mol', 'sdf', 'pdb', 'gjf', 'com', 'mol2', 'log', 'out'].includes(format) || files[0].size > 2_000_000) return;
  start('structure-info', { file: files[0], format, name: files[0].name });
});
element('multiplicity').addEventListener('input', () => { multiplicitySource = 'user'; });
element('charge').addEventListener('input', () => {
  const charge = Number(element<HTMLInputElement>('charge').value);
  if (multiplicitySource === 'auto' && nuclearCharge !== null && Number.isInteger(charge))
    element<HTMLInputElement>('multiplicity').value = String(lowestMultiplicity(charge));
});
gaussianGeometry.addEventListener('change', inputChanged);
for (const id of ['cores', 'memory', 'timestep', 'charge', 'multiplicity', 'g-method', 'g-basis', 'g-keywords', 'g-title', 'g-memory', 'g-processors', 'g-basis-input', 'g-before', 'g-after', 'uv-shape', 'uv-sigma', 'uv-weight', 'uv-min', 'uv-max', 'ir-kind', 'ir-shape', 'ir-fwhm', 'ir-weight', 'ir-min', 'ir-max', 'ir-scale', 'dos-fwhm', 'dos-shape', 'dos-weight', 'dos-zero', 'dos-spin', 'dos-min', 'dos-max', 'dos-pdos', 'dos-fragments', 'dos-composition', 'dos-opdos']) element(id).addEventListener('input', inputChanged);
for (const id of ['uv-shape', 'ir-shape', 'dos-shape', 'dos-pdos']) element(id).addEventListener('change', updateLineShapes);
// Browsers list only the suggestions that match the text already in a field, so a filled-in
// method or basis set would offer little more than itself. When the field is clicked into,
// its value is shown as the placeholder and every suggestion is listed; the value comes back
// if the field is left empty.
for (const id of ['g-method', 'g-basis']) {
  const input = element<HTMLInputElement>(id);
  input.addEventListener('pointerdown', () => {
    if (document.activeElement === input || !input.value || input.disabled) return;
    input.placeholder = input.value;
    input.value = '';
  });
  input.addEventListener('blur', () => {
    if (!input.value && input.placeholder) input.value = input.placeholder;
    input.placeholder = '';
  });
}

element<HTMLButtonElement>('scan-file').addEventListener('click', () => {
  const file = element<HTMLInputElement>('stress-file').files?.[0];
  if (file && !busy) start('file-stress', { file });
});
// Developer checks of the browser runtime, shown at #diagnostics (for support requests); the
// fragment never leaves the browser.
const showDiagnostics = () => { if (location.hash === '#diagnostics') Object.assign(element<HTMLDetailsElement>('diagnostics-panel'), { hidden: false, open: true }); };
window.addEventListener('hashchange', showDiagnostics); showDiagnostics();
// The same build marks itself when served from the staging site.
if (location.hostname.startsWith('staging.')) element('staging-banner').hidden = false;
showRoute(location.pathname, true);
