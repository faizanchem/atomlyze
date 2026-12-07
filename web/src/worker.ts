// Transport/runtime adapter only. Scientific code lives in the Python package.
const base = `${self.location.origin}/runtime/`;
// Serialization glue only; validation lives in atomlyze.viewer and the format readers.
const VIEWER_MODEL = `
import json
from dataclasses import asdict
from atomlyze.viewer import viewer_model
def _viewer():
    try:
        return {'model': asdict(viewer_model(input_text, viewer_format))}
    except ValueError as error:
        return {'error': str(error)}
json.dumps(_viewer(), allow_nan=False)
`;
// Serialization glue only; wavefunction and grid science live in atomlyze.wavefunction.
// Populations and bond orders are reported by the charges tool.
const ORBITALS = `
import json
from atomlyze.wavefunction import (DEFAULT_MARGIN_BOHR, DENSITY_KINDS, GRID_SPACINGS, cube_text,
                                   density_on_grid, molecular_grid, orbital_entries,
                                   orbital_on_grid, read_wavefunction, structure_angstrom,
                                   verified_overlap)
_options = json.loads(orbital_options)
def _orbitals():
    try:
        wfn = read_wavefunction(input_text)
        # Convention self-test: never show orbitals from a basis Atomlyze misread.
        _, orthonormality = verified_overlap(wfn)
        entries = orbital_entries(wfn)
        key = _options.get('orbital') or ''
        default = next(e for e in entries if e.label == 'HOMO')
        chosen = next((e for e in entries if f'{e.spin}:{e.number}' == key), default)
        quality = _options.get('quality') or 'medium'
        if quality not in GRID_SPACINGS:
            raise ValueError('Unknown grid quality')
        margin = float(_options.get('margin') or DEFAULT_MARGIN_BOHR)
        grid = molecular_grid(wfn, GRID_SPACINGS[quality], margin)
        open_shell = wfn.electrons[0] != wfn.electrons[1] or not wfn.restricted
        level = f'{wfn.method}/{wfn.basis_name}' if wfn.method else wfn.source
        if key in DENSITY_KINDS:
            # All-electron SCF density or spin density from the density matrices.
            if key == 'spin' and not open_shell:
                raise ValueError('Spin density needs an open-shell wavefunction')
            values = density_on_grid(wfn, key, grid)
            name = 'total electron density' if key == 'density' else 'spin density (α − β)'
            selected = key
            cube = cube_text(wfn, grid, values, f'{name} from the SCF orbitals, e/bohr^3, all electrons; {level}', 'Atomlyze electron density')
        else:
            coefficients = (wfn.beta_coefficients if chosen.spin == 'beta' else wfn.alpha_coefficients)[chosen.number - 1]
            values = orbital_on_grid(wfn, coefficients, grid)
            name = f"{chosen.spin} {chosen.number}{' (' + chosen.label + ')' if chosen.label else ''}"
            selected = f'{chosen.spin}:{chosen.number}'
            cube = cube_text(wfn, grid, values, f'{name}, {chosen.energy_ev:.4f} eV; {level}')
    except ValueError as error:
        return {'error': str(error)}
    atoms = structure_angstrom(wfn)
    source_format = 'fchk' if wfn.source == 'Gaussian .fchk' else 'molden'
    text = f"{len(atoms)}\\n{wfn.title[:70]}\\n" + "".join(f"{e} {x:.6f} {y:.6f} {z:.6f}\\n" for e, (x, y, z) in atoms)
    return {'model': {'renderer_format': 'xyz', 'text': text, 'atoms': [[e, list(p)] for e, p in atoms],
                      'source_format': source_format},
            'orbitals': [{'key': f'{e.spin}:{e.number}', 'spin': e.spin, 'number': e.number,
                          'energy_ev': e.energy_ev, 'occupation': e.occupation, 'label': e.label} for e in entries],
            'selected': selected, 'name': name, 'cube': cube, 'open_shell': open_shell,
            'grid': {'shape': list(grid.shape), 'spacing_bohr': grid.spacing, 'margin_bohr': margin},
            'method': wfn.method, 'basis': wfn.basis_name, 'source': wfn.source, 'charge': wfn.charge, 'multiplicity': wfn.multiplicity,
            'electrons': list(wfn.electrons), 'n_basis': wfn.n_basis, 'orthonormality_error': orthonormality,
            'density_note': wfn.density_note()}
json.dumps(_orbitals(), allow_nan=False)
`;
// Serialization glue only; Hirshfeld, CM5, Mulliken and Mayer science lives in
// atomlyze.hirshfeld and atomlyze.population, NPA in atomlyze.natural_population.
const CHARGES = `
import base64, json
from atomlyze.hirshfeld import GRIDS, cm5, hirshfeld, molecule_and_free_atoms
from atomlyze.population import populations
from atomlyze.tables import csv_text, xlsx_bytes
from atomlyze.wavefunction import confirm_charge, read_wavefunction, structure_angstrom, verified_overlap
_options = json.loads(charge_options)
def _read(name, text):
    try:
        return read_wavefunction(text)
    except ValueError as error:
        if len(charge_files) == 1:
            raise
        raise ValueError(f'{name}: {error}') from None
def _charges():
    grid = _options.get('grid') or 'standard'
    if grid not in GRIDS:
        return {'error': 'Unknown integration grid'}
    try:
        _, wfn, free_atoms, atom_notes = molecule_and_free_atoms([(n, _read(n, t)) for n, t in charge_files])
        stated = str(_options.get('moldenCharge') or '').strip()
        if stated and not stated.lstrip('+-').isdigit():
            raise ValueError('The molecular charge must be a whole number')
        confirm_charge(wfn, int(stated) if stated else None)
        s, orthonormality = verified_overlap(wfn)
        atoms = structure_angstrom(wfn)
    except ValueError as error:
        return {'error': str(error)}
    pop = populations(wfn, s)
    label = f'{wfn.method}/{wfn.basis_name}' if wfn.method else f'{wfn.source} (method and basis not recorded)'
    notes = [f'{label}; charge {wfn.charge}, multiplicity {wfn.multiplicity}; basis check: orbitals orthonormal to {orthonormality:.1e}, Mayer sum rule {pop.identity_error:.1e}.']
    notes.append(wfn.density_note())
    h = c = c12 = None
    try:
        h = hirshfeld(wfn, grid, free_atoms)
        radial, n_theta = GRIDS[grid]
        source = ('your free atoms, each spherically averaged (' + '; '.join(atom_notes) + ')') if free_atoms else 'Multiwfn built-in free-atom densities'
        notes.append(f'Hirshfeld: {source}; {grid} grid ({radial} radial shells, up to {2 * n_theta * n_theta} angular points, {h.points} points used); '
                     f'integrated electrons {h.electrons:.5f} of {sum(wfn.electrons)}; charges sum to {sum(h.charges):+.5f} (molecular charge {wfn.charge}).')
        missing = sum(wfn.electrons) - h.electrons
        if abs(missing) > 1e-3:
            # The free-atom densities end at their last tabulated
            # radius, as in Multiwfn; diffuse density beyond them (anions, diffuse functions)
            # is not shared out (formate, aug-cc-pVDZ: 0.0028 e).
            notes.append(f'Hirshfeld: {missing:.4f} electrons lie where the free-atom densities are zero (diffuse functions or an anion), so they are not assigned to any atom; Hirshfeld and CM5 charges are uncertain by about that amount.')
    except ValueError as error:
        notes.append(f"Hirshfeld, CM5{' and 1.2 × CM5' if _options.get('scaled') else ''} not computed: {error}.")
    if h is not None:
        try:
            c = cm5(wfn.atomic_numbers, wfn.coordinates_bohr, h.charges)
            notes.append('CM5: Hirshfeld charges corrected with the parameters of Marenich et al., J. Chem. Theory Comput. 8, 527 (2012).')
            if _options.get('scaled'):
                c12 = cm5(wfn.atomic_numbers, wfn.coordinates_bohr, h.charges, 1.2)
                notes.append('1.2 × CM5: CM5 charges scaled by 1.2, as used with OPLS-AA-type force fields.')
        except ValueError as error:
            notes.append(f"CM5{' and 1.2 × CM5' if _options.get('scaled') else ''} not computed: {error}.")
    notes.append('Mulliken: from the SCF density matrix and analytic overlaps; strongly basis-set dependent.')
    notes.append('Löwdin: diagonal of S^1/2 P S^1/2 summed per atom; less basis-set dependent than Mulliken, still not converging with the basis.')
    from atomlyze.esp import UFF_RADII, UFF_SCALE, esp_charges, fallback_elements
    try:
        if _options.get('esp') is False:
            raise ValueError('switched off under Advanced options')
        chelpg, mk = esp_charges(wfn)
        fallback = sorted(set(fallback_elements(wfn.atomic_numbers, 'CHELPG') + fallback_elements(wfn.atomic_numbers, 'MK')))
        if fallback:
            symbols = {z: e for z, (e, _) in zip(wfn.atomic_numbers, atoms)}
            notes.append('ESP fitting radii not defined by CHELPG or MK for ' + ', '.join(f'{symbols[z]} (UFF radius / 1.2 = {UFF_RADII[z] / UFF_SCALE:.4f} Å)' for z in fallback)
                         + ', the fallback Multiwfn recommends; MK uses it beyond Cl, CHELPG beyond Ar.')
        notes.append(f'CHELPG: Breneman-Wiberg grid (0.3 Å spacing, 2.8 Å) and radii, {chelpg.points} points, RMSE {chelpg.rmse:.5f} a.u. '
                     f'(RRMSE {chelpg.rrmse:.3f}); MK: Singh-Kollman layers at 1.4-2.0 vdW radii, 6 points per Å², {mk.points} points, RMSE {mk.rmse:.5f} a.u. '
                     f'(RRMSE {mk.rrmse:.3f}). Both fit the total potential with the charges summing to {wfn.charge}, as Multiwfn does by default. '
                     f'Condition number of the fit (the larger, the less the potential determines some charges, often of buried atoms): CHELPG {chelpg.condition:.3g}, MK {mk.condition:.3g}.')
    except ValueError as error:
        chelpg = mk = None
        notes.append(f'CHELPG and MK not computed: {error}.')
    from atomlyze.natural_population import natural_populations
    try:
        npa = natural_populations(wfn, s)
        notes.append('NPA: natural atomic orbitals (Reed, Weinstock and Weinhold 1985); natural charges, spin populations and Wiberg bond indices in the NAO basis agree with NBO 7 to its printed precision on the test molecules.')
    except ValueError as error:
        npa = None
        notes.append(f'NPA and Wiberg bond indices not computed: {error}.')
    rows = []
    for i, (element, _) in enumerate(atoms):
        rows.append({'atom': i + 1, 'element': element, 'mulliken': float(pop.charges[i]), 'lowdin': pop.lowdin[i],
                     'npa': None if npa is None else npa.charges[i],
                     'npa_spin': None if npa is None or npa.spin is None else npa.spin[i],
                     'hirshfeld': None if h is None else h.charges[i], 'cm5': None if c is None else c[i],
                     'cm5_scaled': None if c12 is None else c12[i],
                     'chelpg': None if chelpg is None else float(chelpg.charges[i]),
                     'mk': None if mk is None else float(mk.charges[i]),
                     'hirshfeld_spin': None if h is None or h.spin is None else h.spin[i],
                     'mulliken_spin': None if pop.spin is None else float(pop.spin[i]),
                     'lowdin_spin': None if pop.lowdin_spin is None else pop.lowdin_spin[i]})
    keys = ['atom', 'element', 'hirshfeld', 'cm5'] + (['cm5_scaled'] if c12 is not None else []) + (['chelpg', 'mk'] if chelpg is not None else []) + ['mulliken', 'lowdin'] + (['npa'] if npa is not None else [])
    if any(r['hirshfeld_spin'] is not None or r['mulliken_spin'] is not None for r in rows):
        keys += ['hirshfeld_spin', 'mulliken_spin', 'lowdin_spin'] + (['npa_spin'] if npa is not None else [])
    names = {'atom': 'atom', 'element': 'element', 'hirshfeld': 'hirshfeld_charge_e', 'cm5': 'cm5_charge_e',
             'cm5_scaled': 'cm5_x1.2_charge_e', 'chelpg': 'chelpg_charge_e', 'mk': 'mk_charge_e', 'mulliken': 'mulliken_charge_e',
             'lowdin': 'lowdin_charge_e', 'hirshfeld_spin': 'hirshfeld_spin_population',
             'mulliken_spin': 'mulliken_spin_population', 'lowdin_spin': 'lowdin_spin_population',
             'npa': 'npa_charge_e', 'npa_spin': 'npa_spin_population'}
    table = [[names[k] for k in keys]] + [[r[k] for k in keys] for r in rows]
    notes.append('Mayer bond orders: from the SCF density and overlap matrices (Mayer 1983); pairs with a Mayer or Wiberg index of at least 0.1 are listed.')
    bonds = [[i + 1, j + 1, None if npa is None else float(npa.wiberg[i, j]), float(pop.bond_orders[i, j])]
             for i in range(len(atoms)) for j in range(i + 1, len(atoms))
             if pop.bond_orders[i, j] >= 0.1 or (npa is not None and npa.wiberg[i, j] >= 0.1)]
    bond_table = [['atom_i', 'atom_j'] + (['wiberg_bond_index_nao'] if npa is not None else []) + ['mayer_bond_order']] + [
        b[:2] + ([b[2]] if npa is not None else []) + [b[3]] for b in bonds] if bonds else []
    extra = [[]] + bond_table if bond_table else []
    return {'rows': rows, 'notes': notes, 'bonds': bonds,
            'csv': csv_text(table + extra) + ''.join(f'# {n}\\n' for n in notes),
            'xlsx': base64.b64encode(xlsx_bytes(table + extra + [[]] + [[n] for n in notes], 'Charges')).decode()}
json.dumps(_charges(), allow_nan=False)
`;
// Serialization glue only; amplitude reading and hole-electron science live in
// atomlyze.excitation_amplitudes and atomlyze.hole_electron.
const HOLE_ELECTRON = `
import base64, json
from atomlyze.batch import zip_archive
from atomlyze.dos import orbital_levels
from atomlyze.excitation_amplitudes import read_amplitudes, read_orca_json
from atomlyze.hirshfeld import GRIDS
from atomlyze.excitation_amplitudes import frontier_label
from atomlyze.hole_electron import (DEFAULT_ISOVALUE, LOW_NORM, analyse, check_pair,
                                    densities_on_grid, natural_transition_orbitals)
from atomlyze.tables import csv_text, xlsx_bytes
from atomlyze.wavefunction import (DEFAULT_MARGIN_BOHR, GRID_SPACINGS, cube_text, molecular_grid,
                                   orbital_on_grid, read_wavefunction, structure_angstrom)
_options = json.loads(hole_options)
def _identify():
    # Two or three files: one wavefunction and one amplitude source (a Gaussian TD/CIS or ORCA
    # TDA output, or an orca_2json file); with an orca_2json file, the ORCA output of the same
    # run may be added for the printed oscillator strengths and orbital energies.
    outputs, jsons, wavefunctions, others, reasons = [], [], [], [], []
    for name, text in hole_files:
        if text.lstrip().startswith('{'):
            jsons.append((name, text))
            continue
        try:
            outputs.append((name, text, read_amplitudes(text)))
            continue
        except ValueError as error:
            amplitude_error = str(error)
        try:
            wavefunctions.append((name, read_wavefunction(text)))
        except ValueError as error:
            others.append((name, text))
            reasons.append(f'{name}: not an excited-state output ({amplitude_error}) and not a wavefunction ({error})')
    if len(wavefunctions) != 1:
        raise ValueError('choose one wavefunction (.fchk or Molden) and the excited-state data of the same calculation' + ('; ' + '; '.join(reasons) if reasons else ''))
    if jsons:
        companions = [(n, t) for n, t in others if 'O   R   C   A' in t[:200000]] + [(n, t) for n, t, _ in outputs]
        if len(jsons) != 1 or len(companions) > 1 or len(companions) + 2 != len(hole_files):
            raise ValueError('with an orca_2json file, choose the wavefunction, that JSON file and the ORCA output of the same run (needed for closed shells, to tell singlets from triplets)')
        companion = companions[0] if companions else None
        amplitudes = read_orca_json(jsons[0][1], companion[1] if companion else None)
        return ((jsons[0][0], companion[1] if companion else '', amplitudes), wavefunctions[0])
    if len(outputs) != 1 or len(hole_files) != 2:
        raise ValueError('choose one wavefunction (.fchk or Molden) and one excited-state output (Gaussian TD/CIS or ORCA TDA), or for ORCA full TD-DFT add the orca_2json file' + ('; ' + '; '.join(reasons) if reasons else ''))
    return outputs[0], wavefunctions[0]
def _hole_electron():
    grid_name = _options.get('grid') or 'standard'
    quality = _options.get('quality') or 'medium'
    if grid_name not in GRIDS or quality not in GRID_SPACINGS:
        return {'error': 'Unknown grid choice'}
    try:
        (out_name, out_text, amplitudes), (wfn_name, wfn) = _identify()
        energies, occupied_counts = {}, {}
        if 'eigenvalues --' in out_text or 'ORBITAL ENERGIES' in out_text:
            for level in orbital_levels(out_text):     # the last table of each spin wins
                energies[level.channel] = list(level.energies_ev)
                occupied_counts[level.channel] = sum(1 for n in level.occupations if n > 0)
        check = check_pair(wfn, amplitudes, energies, occupied_counts)
        key = str(_options.get('state') or '')
        chosen = next((s for s in amplitudes.states if str(s.number) == key), amplitudes.states[0])
        # A state change only redraws: the indices of every state come from the first run.
        result = None if _options.get('cube_only') else analyse(wfn, amplitudes, check, grid_name)
        margin = float(_options.get('margin') or DEFAULT_MARGIN_BOHR)
        grid = molecular_grid(wfn, GRID_SPACINGS[quality], margin)
        hole, electron = densities_on_grid(wfn, amplitudes, chosen, grid)
        atoms = structure_angstrom(wfn)
    except ValueError as error:
        return {'error': str(error)}
    label = f'{wfn.method}/{wfn.basis_name}' if wfn.method else wfn.source
    comment = f'state {chosen.number} ({chosen.label}, {chosen.energy_ev} eV); {label}'
    cubes = [(f'state{chosen.number}-hole.cube', cube_text(wfn, grid, hole, comment, 'Atomlyze hole density')),
             (f'state{chosen.number}-electron.cube', cube_text(wfn, grid, electron, comment, 'Atomlyze electron density'))]
    # The leading natural transition orbital pair of the chosen state, as orbital cubes.
    leading = natural_transition_orbitals(wfn, amplitudes, chosen)[0]
    for part, vector in (('hole', leading.hole), ('particle', leading.particle)):
        cubes.append((f'state{chosen.number}-nto1-{part}.cube',
                       cube_text(wfn, grid, orbital_on_grid(wfn, vector, grid),
                                 f'{comment}; leading NTO {part}, weight {leading.weight:.4f}', f'Atomlyze NTO {part}')))
    text = f"{len(atoms)}\\n{wfn.title[:70]}\\n" + ''.join(f'{e} {x:.6f} {y:.6f} {z:.6f}\\n' for e, (x, y, z) in atoms)
    reply = {'selected': chosen.number, 'hole_cube': cubes[0][1], 'electron_cube': cubes[1][1],
             'cube_note': f'Isosurfaces: state {chosen.number} on a {" × ".join(map(str, grid.shape))} grid ({grid.spacing} bohr spacing, {margin} bohr margin); hole blue, electron vermilion. Exciton Coulomb attraction is not computed.',
             'model': {'renderer_format': 'xyz', 'text': text, 'atoms': [[e, list(p)] for e, p in atoms],
                       'source_format': 'fchk' if wfn.source == 'Gaussian .fchk' else 'molden'}}
    tables = _options.get('tables') or {}
    if result is None:
        reply['zip'] = base64.b64encode(zip_archive(cubes + [(name, tables[name]) for name in ('hole-electron-states.csv', 'hole-electron-atoms.csv')])).decode()
        return reply
    occupied = {'restricted': wfn.electrons[0], 'alpha': wfn.electrons[0], 'beta': wfn.electrons[1]}
    by_number = {s.number: s for s in amplitudes.states}
    def ntos(state, limit=3):
        weights = natural_transition_orbitals(wfn, amplitudes, by_number[state.number])
        return '; '.join(f'{p.weight:.4f}' + ('' if p.spin == 'restricted' else f' ({"α" if p.spin == "alpha" else "β"})') for p in weights[:limit])
    def pairs(state, limit=3):
        return '; '.join(f'{frontier_label(p.occupied, occupied[p.spin], p.spin)} {"→" if p.weight > 0 else "←"} {frontier_label(p.virtual, occupied[p.spin], p.spin)} {100 * abs(p.weight):.1f}%' for p in state.pairs[:limit])
    radial, n_theta = GRIDS[grid_name]
    worst = max(max(abs(s.hole_integral - s.norm), abs(s.electron_integral - s.norm)) for s in result.states)
    low = [str(s.number) for s in result.states if s.norm < LOW_NORM]
    notes = [f'Wavefunction: {wfn_name} ({wfn.source}; {label}; {wfn.n_basis} basis functions); orbitals orthonormal to {result.orthonormality:.1e}.',
             f'Excited states: {out_name} ({amplitudes.program}, {amplitudes.method}; block at line {amplitudes.line}); {amplitudes.scaling}.',
             f'File check: {result.energy_check}.',
             'Hole and electron: generalised local and cross terms with de-excitation terms subtracted (Multiwfn definitions); N = Σ(x² − y²) is the captured norm of the printed amplitudes.',
             'Centroids, σ, D, H, H_CT, t and Δσ: analytic moment integrals divided by N (Z. Liu, T. Lu, Q. Chen, Carbon 165, 461 (2020)); t and H_CT are not defined when D < 0.0001 Å.',
             f'Sr and atom contributions: {grid_name} grid ({radial} radial shells, up to {2 * n_theta * n_theta} angular points, {result.points} points), Hirshfeld weights with Multiwfn free atoms; grid integrals of hole and electron agree with N within {worst:.1e}.',
             'NTO weights: natural transition orbitals from the singular value decomposition of the excitation amplitudes X (R. L. Martin, J. Chem. Phys. 118, 4775 (2003)), as in Multiwfn. Each weight is a squared singular value, listed as a number rather than a percentage: the weights sum to Σx², which exceeds 1 in full TD-DFT, where Σx² − Σy² = 1. The download includes the leading NTO pair of the chosen state as cube files.',
             ('Transition dipole check: f recomputed from the printed amplitudes, Σ over α and β of (x + y)⟨i|r|a⟩' if amplitudes.unrestricted
              else 'Transition dipole check (singlets): f recomputed from the printed amplitudes, √2 Σ (x + y)⟨i|r|a⟩') + '; it differs from the printed f when small coefficients were not printed.']
    if amplitudes.unrestricted:
        notes.append('Unrestricted reference: hole and electron are the sums of their α and β parts, each built from its own orbitals; ⟨S²⟩ is listed as printed.')
    if low:
        notes.append(f'States {", ".join(low)} capture less than {LOW_NORM:.0%} of the norm: print more coefficients (Gaussian IOp(9/40=3), ORCA TPrint) for reliable values.')
    header = ['state', 'multiplicity', 'spin_squared', 'label', 'energy_eV', 'f_printed', 'f_from_amplitudes', 'captured_norm', 'D_angstrom', 'Sr', 'H_angstrom', 'H_CT_angstrom', 't_angstrom', 'delta_sigma_angstrom', 'sigma_hole_angstrom', 'sigma_electron_angstrom', 'negative_hole_integral', 'negative_electron_integral', 'main_pairs', 'nto_weights']
    rows = [[s.number, s.multiplicity, s.spin_squared, s.label, s.energy_ev, s.oscillator_strength, s.recomputed_strength, s.norm, s.d_index, s.sr, s.h_index, s.h_ct, s.t_index, s.delta_sigma, s.sigma_hole_total, s.sigma_electron_total, s.negative_hole, s.negative_electron, pairs(s), ntos(s)] for s in result.states]
    atom_header = ['state', 'atom', 'element', 'hole_percent', 'electron_percent', 'electron_minus_hole_percent']
    contributions = [[s.number, i + 1, atoms[i][0], s.hole_contributions[i], s.electron_contributions[i], s.electron_contributions[i] - s.hole_contributions[i]]
                     for s in result.states for i in range(len(atoms))]
    tables = {'hole-electron-states.csv': csv_text([header] + rows) + ''.join(f'# {n}\\n' for n in notes),
              'hole-electron-atoms.csv': csv_text([atom_header] + contributions)}
    sheet = [header] + rows + [[], atom_header] + contributions + [[]] + [[n] for n in notes]
    reply.update({
        'states': [{'number': s.number, 'multiplicity': s.multiplicity, 'spin_squared': s.spin_squared, 'label': s.label, 'energy_ev': s.energy_ev,
                    'f': s.oscillator_strength, 'f_recomputed': s.recomputed_strength, 'norm': s.norm, 'd': s.d_index,
                    'sr': s.sr, 'h': s.h_index, 'h_ct': s.h_ct, 't': s.t_index, 'delta_sigma': s.delta_sigma, 'pairs': pairs(s), 'ntos': ntos(s),
                    'hole_centroid': list(s.hole_centroid), 'electron_centroid': list(s.electron_centroid), 'd_vector': list(s.d_vector),
                    'sigma_hole': list(s.sigma_hole), 'sigma_electron': list(s.sigma_electron),
                    'contributions': [[i + 1, atoms[i][0], s.hole_contributions[i], s.electron_contributions[i]] for i in range(len(atoms))]}
                   for s in result.states],
        'notes': notes, 'tables': tables, 'isovalue': DEFAULT_ISOVALUE,
        'xlsx': base64.b64encode(xlsx_bytes(sheet, 'Hole-electron')).decode(),
        'zip': base64.b64encode(zip_archive(cubes + list(tables.items()))).decode()})
    return reply
json.dumps(_hole_electron(), allow_nan=False)
`;
// Serialization glue only; spectrum physics lives in atomlyze.spectra.
const SPECTRUM_SETUP = `
import json, re
from atomlyze.parsers import parse_orca_vibrations
from atomlyze.spectra import (SHAPES, VibrationalMode, excited_states, gaussian_vibrations,
                              scaled_peaks, uv_stick_heights, uv_vis_curve, vibrational_curve)
from atomlyze.dos import DEFAULT_WINDOW_EV, dos_curve, levels_in_window, orbital_levels, summarize
from atomlyze.spectra import LineShape
from atomlyze.tables import csv_text
_options = json.loads(spectrum_options)
_rows = []
_dos_files = [0]
_series, _failures, _notes = [], [], []
def _number(name, default):
    value = str(_options.get(name, '')).strip()
    if value == '':
        return default
    if not re.fullmatch(r'[0-9]+(\\.[0-9]*)?|\\.[0-9]+', value):
        raise ValueError(f'{name} must be a positive number')
    return float(value)
def _signed(name):
    value = str(_options.get(name, '')).strip()
    if value == '':
        return None
    if not re.fullmatch(r'-?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)', value):
        raise ValueError(f'{name} must be a number')
    return float(value)
def _range(low, high, signed=False):
    a, b = (_signed(low), _signed(high)) if signed else (_number(low, None), _number(high, None))
    if (a is None) != (b is None):
        raise ValueError('Give both range limits or neither')
    return None if a is None else (a, b)
def _shape():
    shape = _options.get('shape') or 'gaussian'
    if shape not in SHAPES:
        raise ValueError('Unknown line shape')
    return shape, (_number('weight', 0.5) if shape == 'pseudo-voigt' else 0.5)
def _dos_source():
    """Orbital levels, plus the wavefunction when the file is a formatted checkpoint (PDOS)."""
    head = input_text[:20000]
    if 'Number of basis functions' not in head and '[MOLDEN FORMAT]' not in head.upper():
        return orbital_levels(input_text), None
    from atomlyze.dos import wavefunction_levels
    from atomlyze.wavefunction import read_wavefunction, verified_overlap
    wfn = read_wavefunction(input_text)
    s, _ = verified_overlap(wfn)
    return wavefunction_levels(wfn), (wfn, s)
def _partial_dos(wfn, s, levels, profile, window, shift, summed):
    # Groups, compositions and overlap populations live in atomlyze.pdos.
    from atomlyze import pdos
    grouping = _options.get('pdos') or 'element'
    method = _options.get('composition') or 'mulliken'
    if method not in pdos.METHODS:
        raise ValueError('Unknown composition method')
    groups = pdos.groups(wfn, grouping, _options.get('fragments') or '')
    hirshfeld = method == 'hirshfeld'
    if hirshfeld and not all(g.whole_atoms for g in groups):
        raise ValueError('Hirshfeld compositions are per atom; group by element, atom or fragment')
    opdos = _options.get('opdos') == 'on'
    if opdos and hirshfeld:
        raise ValueError('Overlap DOS uses Mulliken overlap populations; choose the Mulliken or SCPA composition')
    if opdos and len(groups) < 2:
        raise ValueError('Overlap DOS needs at least two groups')
    channels = {}
    for item in levels:
        c = wfn.beta_coefficients if item.channel == 'beta' else wfn.alpha_coefficients
        if hirshfeld:
            theta, captured = pdos.hirshfeld_compositions(wfn, c)
            low = [(i + 1, f) for i, f in enumerate(captured) if f < 0.99]
            if low:
                worst = min(low, key=lambda v: v[1])
                _notes.append(f"{file_name}: {len(low)} {item.channel} {'orbital extends' if len(low) == 1 else 'orbitals extend'} beyond the free-atom densities; the grid captures {100 * worst[1]:.1f}% of orbital {worst[0]}, and each composition is renormalized to 100%, as in Multiwfn")
        else:
            theta = pdos.function_compositions(c, s, method)
        channels[item.channel] = (item, theta, c)
    def emit(name, k, weights_of):
        curves = []
        for channel, (item, theta, c) in channels.items():
            x, y = dos_curve(item, profile, window, 2000, shift, weights_of(theta, c).tolist())
            curves.append((channel, x, y))
        if summed and len(curves) == 2:
            curves = [('alpha+beta', curves[0][1], [a + b for a, b in zip(curves[0][2], curves[1][2])])]
        for channel, x, y in curves:
            sign = -1.0 if channel == 'beta' else 1.0
            suffix = '' if channel in ('restricted', 'alpha+beta') else (' (α)' if channel == 'alpha' else ' (β)')
            _series.append({'label': f'{name}{suffix}', 'x': x, 'y': [sign * v for v in y], 'sticks': [], 'colour': k, 'markers': [], 'dashed': name.startswith('OPDOS')})
            _rows.extend([file_name, channel, name, a, b] for a, b in zip(x, y))
    for k, group in enumerate(groups, start=1):
        emit(f'PDOS {group.name}', k, lambda theta, c, g=group: pdos.group_weights(theta, g, hirshfeld))
    if opdos:
        a, b = groups[0], groups[1]
        emit(f'OPDOS {a.name}–{b.name}', len(groups) + 1, lambda theta, c: pdos.overlap_populations(c, s, a, b))
        _notes.append(f'{file_name}: overlap DOS between {a.name} and {b.name} from Mulliken overlap populations (positive bonding, negative antibonding), as in Multiwfn')
    described = {'element': 'element', 'atom': 'atom', 'angular': 'angular momentum', 'element-angular': 'element and angular momentum', 'fragments': 'fragment'}[grouping]
    composition = {'mulliken': 'Mulliken', 'scpa': 'SCPA', 'hirshfeld': 'Hirshfeld (Multiwfn free atoms, standard grid)'}[method]
    _notes.append(f"{file_name}: partial DOS by {described} from {composition} orbital compositions; the partial curves add up to the total DOS" + (' when the groups cover every atom once' if grouping == 'fragments' else ''))
def _add_dos(shape, weight):
    # One curve per spin channel; beta mirrored below zero unless summed.
    levels, wavefunction = _dos_source()
    profile = LineShape(shape, _number('fwhm', 0.5), weight)
    homo = max((l.homo_ev for l in levels if l.homo_ev is not None), default=None)
    relative = _options.get('zero') == 'homo'
    if relative and homo is None:
        raise ValueError('No occupied orbital to use as the energy zero')
    shift = homo if relative else 0.0
    window = _range('min', 'max', signed=True) or (DEFAULT_WINDOW_EV[0] - shift, DEFAULT_WINDOW_EV[1] - shift)
    # Level markers: a short rug (a quarter of one orbital's peak), not a density value.
    stick = 0.25 * profile.peak_value_of_area_profile()
    group = _dos_files[0]
    curves = [(l.channel, *dos_curve(l, profile, window, 2000, shift), l) for l in levels]
    if len(curves) == 2 and _options.get('spin') == 'sum':
        (_, x, ya, la), (_, _, yb, lb) = curves
        curves = [('alpha+beta', x, [a + b for a, b in zip(ya, yb)], None)]
        sticks = [[e, stick] for item in (la, lb) for e, _ in levels_in_window(item, window, shift)]
    for channel, x, y, item in curves:
        sign = -1.0 if channel == 'beta' else 1.0
        if item is not None:
            sticks = [[e, sign * stick] for e, _ in levels_in_window(item, window, shift)]
        # Beside partial curves the total is named as such; otherwise by its file.
        base = 'TDOS' if wavefunction is not None and _options.get('pdos') != 'off' and _options.get('n_files', 1) == 1 else file_name
        label = base if channel in ('restricted', 'alpha+beta') else f"{base} ({'α' if channel == 'alpha' else 'β'})"
        marker = homo if item is None else item.homo_ev
        _series.append({'label': label, 'x': x, 'y': [sign * v for v in y], 'sticks': sticks, 'colour': group,
                        'markers': [] if marker is None else [marker - shift]})
        _rows.extend([file_name, channel, 'TDOS', a, b] for a, b in zip(x, y))
    if wavefunction is not None and _options.get('pdos') != 'off':
        if _options.get('n_files', 1) == 1:
            _partial_dos(*wavefunction, levels, profile, window, shift, _options.get('spin') == 'sum')
        else:
            _notes.append(f'{file_name}: partial DOS is drawn for a single wavefunction file only')
    elif _options.get('pdos') != 'off' and _options.get('n_files', 1) == 1:
        _notes.append(f'{file_name}: total DOS only. Partial DOS needs the orbital coefficients and basis set, '
                      'which are in a Gaussian .fchk or a Molden file (ORCA: orca_2mkl name -molden), not in an output')
    _dos_files[0] += 1
    _notes.extend(f'{file_name}: {note}' for note in summarize(levels))
    _notes.append(f'{file_name}: energies ' + (f'relative to the HOMO ({homo:.4f} eV)' if relative else 'absolute (eV)')
                  + f'; window {window[0]:.2f} to {window[1]:.2f} eV')
_data, _experiments = [], []
def _set_options():
    from atomlyze.spectrum_sets import SetOptions
    shape, weight = _shape()
    task, kind = _options['task'], _options.get('kind') or ('uv' if _options['task'] == 'uv-vis' else 'ir')
    if kind not in (('uv', 'ecd') if task == 'uv-vis' else ('ir', 'raman', 'vcd')):
        raise ValueError('Unknown spectrum type')
    def choice(name, allowed, default):
        value = _options.get(name) or default
        if value not in allowed:
            raise ValueError(f'Unknown {name}')
        return value
    incident = _number('incident', None)
    common = dict(kind=kind, shape=shape, gaussian_weight=weight, value_range=_range('min', 'max'),
                  conformers=choice('conformers', ('off', 'electronic', 'gibbs'), 'off'),
                  temperature=_number('temperature', 298.15), scale_experiment=bool(_options.get('scaleExperiment', True)),
                  partial_ensemble=bool(_options.get('partialEnsemble', False)))
    if task == 'uv-vis':
        return SetOptions(width=_number('sigma', 0.4), unit=choice('unit', ('nm', 'ev', 'cm-1'), 'nm'),
                          shift_ev=_signed('shift') or 0.0, gauge=choice('gauge', ('velocity', 'length'), 'velocity'), **common)
    power = (_number('lambda1', 1.0), _number('lambda2', 1.0))
    return SetOptions(width=_number('fwhm', 15.0), ir_unit=choice('irUnit', ('epsilon', 'height'), 'epsilon'),
                      experiment_ordinate=choice('irOrdinate', ('absorbance', 'transmittance', 'percent'), 'absorbance'),
                      raman=choice('raman', ('activity', 'intensity'), 'activity'), incident_nm=incident,
                      raman_temperature=_number('ramanTemperature', 298.15), scaling=choice('scaling', ('none', 'uniform', 'power'), 'none'),
                      scale=_number('scale', 1.0), power=power, **common)
def _add_file():
    if input_text is None:
        _failures.append({'file': file_name, 'reason': 'Unreadable encoding or too large (outputs up to 25 MB, wavefunctions up to 150 MB)'})
        return
    try:
        shape, weight = _shape()
        if _options['task'] == 'dos':
            # A file that fails part-way (e.g. refused PDOS options) leaves no partial curves.
            marks = (len(_series), len(_rows), len(_notes), _dos_files[0])
            try:
                _add_dos(shape, weight)
            except ValueError:
                del _series[marks[0]:], _rows[marks[1]:], _notes[marks[2]:]
                _dos_files[0] = marks[3]
                raise
            return
        from atomlyze.spectrum_sets import Experiment, is_program_output, read_electronic, read_experimental, read_vibrational
        try:
            _data.append(read_electronic(file_name, input_text) if _options['task'] == 'uv-vis' else read_vibrational(file_name, input_text))
        except ValueError:
            # Not a readable output: an experimental spectrum is two numeric columns without a program banner.
            if is_program_output(input_text):
                raise
            try:
                x, y = read_experimental(input_text)
            except ValueError:
                raise ValueError('not a Gaussian or ORCA output, nor a two-column experimental spectrum') from None
            _experiments.append(Experiment(file_name, tuple(x), tuple(y)))
    except ValueError as error:
        _failures.append({'file': file_name, 'reason': str(error)})
def _finish():
    csv, table, peaks = None, None, None
    if _options['task'] != 'dos' and (_data or _experiments):
        from atomlyze.spectrum_sets import electronic_set, vibrational_set
        try:
            if not _data:
                raise ValueError('choose at least one Gaussian or ORCA output besides the experimental spectrum')
            # Files that could not be read count as left-out
            # conformers, so weighting the others needs the user's permission.
            unread = [(f['file'], f['reason']) for f in _failures]
            built = (electronic_set if _options['task'] == 'uv-vis' else vibrational_set)(_data, _experiments, _set_options(), unread)
        except ValueError as error:
            _failures.append({'file': ', '.join(d.name for d in _data) or 'all files', 'reason': str(error)})
        else:
            _failures.extend({'file': name, 'reason': reason} for name, reason in built.failures)
            _series.extend(built.series)
            _notes.extend(built.notes)
            if built.series:
                csv, table, peaks = csv_text(built.csv_rows), built.table, built.peaks
    elif _series and _options['task'] == 'dos':
        csv = csv_text([['file', 'channel', 'curve', 'energy_eV', 'dos_orbitals_per_eV']] + _rows)
    if _series:
        shape, weight = _shape()
        _notes.append('Line shape: ' + {'gaussian': 'Gaussian', 'lorentzian': 'Lorentzian', 'pseudo-voigt': f'pseudo-Voigt (Gaussian weight {weight:g})'}[shape])
    return json.dumps({'series': _series, 'failures': _failures, 'notes': _notes, 'csv': csv, 'table': table, 'peaks': peaks}, allow_nan=False)
`;
// Serialization glue only; program detection, columns and sources live in atomlyze.properties_table.
const PROPERTIES_TABLE = `
import base64, json
from atomlyze.properties_table import E2_COLUMNS, NBO_COLUMNS, PropertiesTable
_table = PropertiesTable()
def _finish():
    rows = bool(_table.rows)
    return json.dumps({'columns': [list(c) for c in _table.columns()], 'rows': _table.rows,
                       'sources': _table.sources, 'polar_columns': [list(c) for c in _table.polar_columns()],
                       'polar_rows': _table.polar_rows, 'failures': _table.failures, 'details': _table.details,
                       'nbo_columns': [list(c) for c in NBO_COLUMNS], 'nbo_rows': _table.nbo_rows,
                       'e2_columns': [list(c) for c in E2_COLUMNS], 'e2_rows': _table.e2_rows,
                       'nbo_csv': _table.nbo_csv(), 'e2_csv': _table.e2_csv(),
                       'csv': _table.csv() if rows else None, 'polar_csv': _table.polar_csv(),
                       'xlsx': base64.b64encode(_table.xlsx()).decode() if rows else None}, allow_nan=False)
`;
// The Gaussian form's fields as a GaussianJob, or the reason they are not valid; shared by
// the single-file and batch glue below.
const GAUSSIAN_JOB_FIELDS = `
import re
from atomlyze.gaussian_input import GaussianJob
def _job_from_fields(f):
    for name in ('charge', 'multiplicity', 'processors'):
        if not re.fullmatch(r'[+-]?[0-9]{1,4}', str(f.get(name, '')).strip()):
            return f'{name.capitalize()} must be a whole number'
    states = str(f.get('states', '10')).strip()
    if not re.fullmatch(r'[0-9]{1,3}', states):
        return 'The number of excited states must be a whole number from 1 to 100'
    return GaussianJob(str(f.get('method', '')), str(f.get('basis', '')), str(f.get('keywords', '')),
                       str(f.get('title', '')), str(f.get('memory', '')), int(f['processors']),
                       str(f.get('stem', '')), str(f.get('basisInput', '')),
                       str(f.get('before', '')), str(f.get('after', '')),
                       str(f.get('jobType', 'Single point')), str(f.get('solvent', '')),
                       str(f.get('solvation', 'PCM')), str(f.get('dispersion', '')),
                       bool(f.get('tightScf')), bool(f.get('tightOpt')), int(states),
                       bool(f.get('triplets')), bool(f.get('tda')))
`;
// Serialization glue only; the input rules live in atomlyze.gaussian_input and atomlyze.state.
const GAUSSIAN_INPUT = GAUSSIAN_JOB_FIELDS + `
import json, re
from atomlyze.gaussian_log import GaussianSelectionRequired
from atomlyze.output_structures import read_output
def _writer_selection(error):
    output = read_output(input_text)
    return {'selection_required': True, 'reason': error.reason, 'program': output.program, 'geometries': [
        {'index': g.index, 'job': g.job, 'line': g.line, 'frame': g.frame, 'atoms': len(g.atoms)}
        for g in output.geometries]}
choice = int(selected_geometry) if selected_geometry.isdigit() else None

from atomlyze.jobs import structure_info
def _state_note(fmt, charge, multiplicity):
    info = structure_info(input_text, fmt, choice)
    notes = [info.geometry_note[:1].upper() + info.geometry_note[1:]] if info.geometry_note else []
    if info.declared_state is not None and info.declared_state != (charge, multiplicity):
        notes.append(f'The {info.source} declares charge {info.declared_state[0]} and multiplicity {info.declared_state[1]}; your values were used')
    if info.declared_charge is not None and info.declared_charge != charge:
        notes.append(f'The {info.source} declares a formal charge of {info.declared_charge}; your charge {charge} was used')
    return '. '.join(notes)

from atomlyze.jobs import gaussian_job_input
from atomlyze.gaussian_input import unused_options
def _gaussian_input():
    f = json.loads(job_fields)
    job = _job_from_fields(f)
    if isinstance(job, str):
        return {'error': job}
    try:
        text = gaussian_job_input(input_text, str(f.get('format', '')), int(f['charge']),
                                  int(f['multiplicity']), job, choice)
        notes = [_state_note(str(f.get('format', '')), int(f['charge']), int(f['multiplicity'])), *unused_options(job)]
        return {'input': text, 'note': '. '.join(n for n in notes if n)}
    except GaussianSelectionRequired as error:
        return _writer_selection(error)
    except ValueError as error:
        return {'error': str(error)}
json.dumps(_gaussian_input())
`;
// Serialization glue only; what prefills the form lives in atomlyze.jobs/output_structures.
const STRUCTURE_INFO = `
import json
from dataclasses import asdict
from atomlyze.gaussian_log import GaussianSelectionRequired
from atomlyze.jobs import structure_info
from atomlyze.output_structures import read_output
def _info():
    try:
        try:
            return {**asdict(structure_info(input_text, job_format)), 'selection_required': False}
        except GaussianSelectionRequired as error:
            info = asdict(structure_info(input_text, job_format, 1))
            output = read_output(input_text)
            info.update(selection_required=True, reason=error.reason, geometries=[
                {'index': g.index, 'job': g.job, 'line': g.line, 'frame': g.frame, 'atoms': len(g.atoms)}
                for g in output.geometries])
            return info
    except ValueError as error:
        return {'error': str(error)}
json.dumps(_info())
`;
// Serialization glue only; validation of the state and geometry lives in atomlyze.jobs/state.
const ORCA_JOB = `
import json, re
from atomlyze.gaussian_log import GaussianSelectionRequired
from atomlyze.output_structures import read_output
def _writer_selection(error):
    output = read_output(input_text)
    return {'selection_required': True, 'reason': error.reason, 'program': output.program, 'geometries': [
        {'index': g.index, 'job': g.job, 'line': g.line, 'frame': g.frame, 'atoms': len(g.atoms)}
        for g in output.geometries]}
choice = int(selected_geometry) if selected_geometry.isdigit() else None

from atomlyze.jobs import structure_info
def _state_note(fmt, charge, multiplicity):
    info = structure_info(input_text, fmt, choice)
    notes = [info.geometry_note[:1].upper() + info.geometry_note[1:]] if info.geometry_note else []
    if info.declared_state is not None and info.declared_state != (charge, multiplicity):
        notes.append(f'The {info.source} declares charge {info.declared_state[0]} and multiplicity {info.declared_state[1]}; your values were used')
    if info.declared_charge is not None and info.declared_charge != charge:
        notes.append(f'The {info.source} declares a formal charge of {info.declared_charge}; your charge {charge} was used')
    return '. '.join(notes)

from atomlyze.jobs import orca_single_point
from atomlyze.orca_jobs import MdSettings, OrcaOptions, unused_options
def _options():
    o = json.loads(orca_options or '{}')
    roots = str(o.get('roots', '10')).strip()
    if not re.fullmatch(r'[0-9]{1,3}', roots):
        raise ValueError('The number of excited states must be a whole number from 1 to 100')
    return OrcaOptions(str(o.get('solvent', '')), str(o.get('solvation', 'CPCM')), str(o.get('scf', '')),
                       bool(o.get('tightOpt')), int(roots), bool(o.get('triplets')), not o.get('fullTddft'),
                       str(o.get('keywords', '')), str(o.get('blocks', '')))
def _job():
    fields = {'Charge': charge_text.strip(), 'Multiplicity': multiplicity_text.strip()}
    for name, value in fields.items():
        if not re.fullmatch(r'[+-]?[0-9]{1,4}', value):
            return {'error': f'{name} must be a whole number'}
    md = None
    if job_type == 'Molecular dynamics (MD)':
        step, temperature, count = md_values.split('|')
        number = r'[0-9]+(\\.[0-9]*)?|\\.[0-9]+'
        if not (re.fullmatch(number, step) and re.fullmatch(number, temperature)
                and re.fullmatch(r'[0-9]{1,8}', count)):
            return {'error': 'MD settings must be positive numbers and a whole number of steps'}
        md = MdSettings(float(step), float(temperature), int(count))
    try:
        text = orca_single_point(input_text, job_format, int(fields['Charge']),
                                 int(fields['Multiplicity']), cores, memory_mb,
                                 job_method, job_type, md, job_stem, choice, _options())
        notes = [_state_note(job_format, int(fields['Charge']), int(fields['Multiplicity'])), *unused_options(job_method, job_type, _options())]
        return {'input': text, 'note': '. '.join(n for n in notes if n)}
    except GaussianSelectionRequired as error:
        return _writer_selection(error)
    except ValueError as error:
        return {'error': str(error)}
json.dumps(_job())
`;
// Serialization glue only; naming, conversion and archive policy live in atomlyze.batch.
const ORCA_BATCH = `
import base64, json, re
from atomlyze.batch import orca_batch
from atomlyze.orca_jobs import MdSettings, OrcaOptions, unused_options
_batch_files = []
def _options():
    o = json.loads(orca_options or '{}')
    roots = str(o.get('roots', '10')).strip()
    if not re.fullmatch(r'[0-9]{1,3}', roots):
        raise ValueError('The number of excited states must be a whole number from 1 to 100')
    return OrcaOptions(str(o.get('solvent', '')), str(o.get('solvation', 'CPCM')), str(o.get('scf', '')),
                       bool(o.get('tightOpt')), int(roots), bool(o.get('triplets')), not o.get('fullTddft'),
                       str(o.get('keywords', '')), str(o.get('blocks', '')))
def _batch():
    fields = {'Charge': charge_text.strip(), 'Multiplicity': multiplicity_text.strip()}
    for name, value in fields.items():
        if not re.fullmatch(r'[+-]?[0-9]{1,4}', value):
            return {'error': f'{name} must be a whole number'}
    md = None
    if job_type == 'Molecular dynamics (MD)':
        step, temperature, count = md_values.split('|')
        number = r'[0-9]+(\\.[0-9]*)?|\\.[0-9]+'
        if not (re.fullmatch(number, step) and re.fullmatch(number, temperature)
                and re.fullmatch(r'[0-9]{1,8}', count)):
            return {'error': 'MD settings must be positive numbers and a whole number of steps'}
        md = MdSettings(float(step), float(temperature), int(count))
    try:
        batch = orca_batch(_batch_files, int(fields['Charge']), int(fields['Multiplicity']),
                           cores, memory_mb, job_method, job_type, md, _options(), lowest_spin)
    except ValueError as error:
        return {'error': str(error)}
    return {'notes': list(unused_options(job_method, job_type, _options())),
            'entries': [{'source': e.source, 'name': e.name, 'renamed': e.renamed, 'state': e.state} for e in batch.entries],
            'failures': [{'source': f.source, 'reason': f.reason} for f in batch.failures],
            'inputs': list(batch.inputs),
            'zip': None if batch.archive is None else base64.b64encode(batch.archive).decode()}
`;
// Serialization glue only; naming, state and archive policy live in atomlyze.batch.
const GAUSSIAN_BATCH = GAUSSIAN_JOB_FIELDS + `
import base64, json
from atomlyze.batch import gaussian_batch
from atomlyze.gaussian_input import unused_options
_batch_files = []
def _batch():
    f = json.loads(job_fields)
    job = _job_from_fields(f)
    if isinstance(job, str):
        return {'error': job}
    try:
        batch = gaussian_batch(_batch_files, int(f['charge']), int(f['multiplicity']), job, lowest_spin)
    except ValueError as error:
        return {'error': str(error)}
    return {'notes': list(unused_options(job)),
            'entries': [{'source': e.source, 'name': e.name, 'renamed': e.renamed, 'state': e.state} for e in batch.entries],
            'failures': [{'source': f.source, 'reason': f.reason} for f in batch.failures],
            'inputs': list(batch.inputs),
            'zip': None if batch.archive is None else base64.b64encode(batch.archive).decode()}
`;
const progress = (id: number, message: string) => self.postMessage({ id, kind: 'progress', message });
// Download fetch-based runtime assets once with byte progress and an inactivity limit.
// Keep their decoded bytes only until startup completes; HTTP caching is not required.
// pyodide.asm.mjs is imported once by Pyodide, not prefetched: module imports do not
// use self.fetch. All application assets remain same-origin, with no research uploads.
const RUNTIME_FILES = ['pyodide-lock.json', 'python_stdlib.zip', 'pyodide.asm.wasm'];
const STALL_MS = 45_000;
async function warmRuntime(id: number) {
  let received = 0;
  const files = new Map<string, Response>();
  for (const name of RUNTIME_FILES) {
    const controller = new AbortController();
    let stall = setTimeout(() => controller.abort(), STALL_MS);
    try {
      const response = await fetch(`${base}${name}`, { signal: controller.signal });
      if (!response.ok || !response.body) throw new Error('runtime-download');
      const reader = response.body.getReader();
      const chunks: Uint8Array[] = [];
      let length = 0;
      let lastReport = performance.now();
      progress(id, `Loading the local Python runtime: ${(received / 1e6).toFixed(1)} MB (downloaded once, then reused)…`);
      for (;;) {
        const { done, value } = await reader.read();
        if (done) break;
        chunks.push(value);
        length += value.byteLength;
        received += value.byteLength;
        clearTimeout(stall); stall = setTimeout(() => controller.abort(), STALL_MS);
        if (performance.now() - lastReport > 250) {
          lastReport = performance.now();
          progress(id, `Loading the local Python runtime: ${(received / 1e6).toFixed(1)} MB (downloaded once, then reused)…`);
        }
      }
      const bytes = new Uint8Array(length);
      let offset = 0;
      for (const chunk of chunks) { bytes.set(chunk, offset); offset += chunk.byteLength; }
      chunks.length = 0;
      // Fetch has decoded HTTP compression. Do not carry encoded content lengths or
      // Content-Encoding into the in-memory response used for WASM streaming.
      files.set(`${base}${name}`, new Response(bytes.buffer, {
        headers: { 'Content-Type': response.headers.get('Content-Type') || 'application/octet-stream' }
      }));
    } catch { throw new Error('runtime-download'); }
    finally { clearTimeout(stall); }
  }
  return files;
}
const CORE_MODULES = ['state', 'orca', 'orca_jobs', 'parsers', 'pdb', 'gjf', 'mol2', 'jobs', 'gaussian_log', 'gaussian_input', 'gaussian_output', 'tables', 'orca_table', 'properties_table', 'spectra', 'geometry', 'viewer', 'batch', 'masses', 'dos', 'polarizability', 'wavefunction', 'population', 'molden', 'hirshfeld', 'free_atom_densities', 'excitation_amplitudes', 'hole_electron', 'output_structures', 'spectrum_sets', 'normal_modes', 'pdos', 'natural_population', 'esp', 'nbo_output'];
// Mount the Python core as a package in Pyodide's virtual filesystem (fresh worker each job).
async function mountCore(py: any) {
  py.FS.mkdirTree('/home/pyodide/core/atomlyze');
  const modules = [['atomlyze-init.py', '__init__.py'], ...CORE_MODULES.map(m => [`${m}.py`, `${m}.py`])];
  for (const [asset, target] of modules) {
    const source = await fetch(`${base}${asset}`).then(r => { if (!r.ok) throw Error(); return r.text(); });
    py.FS.writeFile(`/home/pyodide/core/atomlyze/${target}`, source);
  }
  py.runPython("import sys\nif '/home/pyodide/core' not in sys.path: sys.path.insert(0, '/home/pyodide/core')");
}
// Wavefunction files (main.ts WAVEFUNCTION_LIMIT): large unused arrays, e.g. TD transition densities.
const WAVEFUNCTION_LIMIT = 150_000_000;
const isWavefunction = (f: File) => /\.(fchk|fch|molden|input)$/i.test(f.name);
async function decodeFile(file: File, limit: number): Promise<string> {
  if (file.size > limit) throw new Error('parser-validation');
  const bytes = new Uint8Array(await file.arrayBuffer());
  const encoding = bytes[0] === 255 && bytes[1] === 254 ? 'utf-16le'
    : bytes[0] === 254 && bytes[1] === 255 ? 'utf-16be' : 'utf-8';
  try { return new TextDecoder(encoding, { fatal: true }).decode(bytes); }
  catch { throw new Error('parser-validation'); }
}
self.onmessage = async event => {
  const { id, task, version } = event.data;
  if (version !== 1) return;
  try {
    const moduleURL = `${base}pyodide.mjs`;
    let loadPyodide: (options: object) => Promise<any>;
    try { ({ loadPyodide } = await import(/* @vite-ignore */ moduleURL)); } catch { throw new Error('runtime-download'); }
    const started = performance.now();
    const runtimeFiles = await warmRuntime(id);
    progress(id, 'Starting the local Python runtime…');
    const originalFetch = self.fetch;
    self.fetch = (input: RequestInfo | URL, init?: RequestInit): Promise<Response> => {
      const request = input instanceof Request ? input : undefined;
      const url = new URL(request ? request.url : String(input), self.location.href).href;
      const method = (init?.method || request?.method || 'GET').toUpperCase();
      const cached = method === 'GET' ? runtimeFiles.get(url) : undefined;
      return cached ? Promise.resolve(cached.clone()) : originalFetch.call(self, input, init);
    };
    let timer: ReturnType<typeof setTimeout> | undefined;
    let py: any;
    try {
      py = await Promise.race([
        loadPyodide({ indexURL: base, stdout: () => {}, stderr: () => {} }),
        new Promise<never>((_, reject) => { timer = setTimeout(() => reject(new Error('runtime-start')), 120_000); })
      ]);
    } finally {
      clearTimeout(timer);
      self.fetch = originalFetch;
      runtimeFiles.clear();
    }
    const runtimeMs = performance.now() - started;
    progress(id, 'Python ready. Processing locally…');
    let result: unknown;
    if (task === 'orca') {
      // Load the core as a real package so modules can share the state validation.
      const file: File = event.data.file;
      if (file.size > 2_000_000) throw new Error('validation');
      await mountCore(py);
      const bytes = new Uint8Array(await file.arrayBuffer());
      const encoding = bytes[0] === 255 && bytes[1] === 254 ? 'utf-16le'
        : bytes[0] === 254 && bytes[1] === 255 ? 'utf-16be' : 'utf-8';
      let text: string;
      try { text = new TextDecoder(encoding, { fatal: true }).decode(bytes); }
      catch { throw new Error('validation'); }
      try {
        py.globals.set('input_text', text);
        py.globals.set('job_format', String(event.data.format ?? ''));
        py.globals.set('charge_text', String(event.data.charge ?? ''));
        py.globals.set('multiplicity_text', String(event.data.multiplicity ?? ''));
        py.globals.set('cores', event.data.cores); py.globals.set('memory_mb', event.data.memory);
        py.globals.set('job_method', String(event.data.method ?? 'B97-3c'));
        py.globals.set('job_type', String(event.data.job ?? 'Single point'));
        py.globals.set('md_values', [String(event.data.mdTimestep ?? ''), String(event.data.mdTemperature ?? ''), String(event.data.mdSteps ?? '')].join('|'));
        py.globals.set('orca_options', JSON.stringify(event.data.options ?? {}));
        py.globals.set('job_stem', String(event.data.stem ?? ''));
        py.globals.set('selected_geometry', String(event.data.geometry ?? ''));
        result = JSON.parse(py.runPython(ORCA_JOB));
      } catch { throw new Error('validation'); }
      finally { py.runPython("globals().pop('input_text', None)"); }
    } else if (task === 'orca-batch' || task === 'gaussian-batch') {
      // Several structure files, one explicit setting, one ZIP only if every file converts.
      const files: File[] = event.data.files ?? [];
      if (!files.length || files.length > 50 || files.reduce((n, f) => n + f.size, 0) > 20_000_000) throw new Error('validation');
      await mountCore(py);
      py.runPython(task === 'orca-batch' ? ORCA_BATCH : GAUSSIAN_BATCH);
      try {
        py.globals.set('job_fields', JSON.stringify(event.data.gaussian ?? {}));
        py.globals.set('charge_text', String(event.data.charge ?? ''));
        py.globals.set('multiplicity_text', String(event.data.multiplicity ?? ''));
        py.globals.set('cores', event.data.cores); py.globals.set('memory_mb', event.data.memory);
        py.globals.set('job_method', String(event.data.method ?? 'B97-3c'));
        py.globals.set('job_type', String(event.data.job ?? 'Single point'));
        py.globals.set('md_values', [String(event.data.mdTimestep ?? ''), String(event.data.mdTemperature ?? ''), String(event.data.mdSteps ?? '')].join('|'));
        py.globals.set('orca_options', JSON.stringify(event.data.options ?? {}));
        py.globals.set('lowest_spin', Boolean(event.data.lowestSpin));
        for (const [n, file] of files.entries()) {
          progress(id, `Reading ${n + 1} of ${files.length} structures locally…`);
          let text = ''; let readable = true;
          try { text = await decodeFile(file, 2_000_000); } catch { readable = false; }
          py.globals.set('input_text', text); py.globals.set('input_readable', readable);
          py.globals.set('file_name', file.name);
          py.runPython('_batch_files.append((file_name, input_text if input_readable else None))');
        }
        result = JSON.parse(py.runPython('json.dumps(_batch())'));
      } finally { py.runPython("globals().pop('input_text', None); globals().pop('_batch_files', None)"); }
    } else if (task === 'rmsd') {
      // RMSD per trajectory; several trajectories are computed one after another and overlaid.
      const files: File[] = event.data.files ?? [event.data.file];
      if (!files.length || files.length > 20 || files.some(f => f.size > 25_000_000) || files.reduce((n, f) => n + f.size, 0) > 100_000_000) throw new Error('rmsd-validation');
      progress(id, 'Loading local numerical tools…');
      await py.loadPackage('numpy');
      const source = await fetch(`${base}rmsd.py`).then(r => { if (!r.ok) throw Error(); return r.text(); });
      py.runPython(source);
      py.globals.set('timestep', event.data.timestep);
      const runOne = async (file: File, label: string) => {
        py.runPython('scanner = RmsdStream(timestep)');
        const head = new Uint8Array(await file.slice(0, 2).arrayBuffer());
        const encoding = head[0] === 255 && head[1] === 254 ? 'utf-16le'
          : head[0] === 254 && head[1] === 255 ? 'utf-16be' : 'utf-8';
        const decoder = new TextDecoder(encoding, {fatal: true});
        const csv = ['frame,time_fs,rmsd_angstrom\n'];
        const collect = (text: string, final = false) => {
          py.globals.set('chunk', text);
          py.runPython('points = scanner.feed(chunk)');
          if (final) py.runPython('points += scanner.finish()');
          csv.push(py.runPython("''.join(f'{p.frame},{p.time_fs},{p.rmsd_angstrom}\\n' for p in points)"));
          py.globals.delete('chunk');
        };
        for (let offset = 0; offset < file.size; offset += 65_536) {
          const bytes = await file.slice(offset, offset + 65_536).arrayBuffer();
          collect(decoder.decode(bytes, {stream: true}));
          progress(id, `RMSD${label}: ${py.runPython('scanner.frames')} frames · ${Math.min(offset + bytes.byteLength, file.size)} / ${file.size} bytes`);
        }
        collect(decoder.decode(), true);
        return {csv: csv.join(''), frames: py.runPython('scanner.frames') as number, timesFromFile: py.runPython('bool(scanner.times_from_file)') as boolean};
      };
      if (files.length === 1) {
        try { result = await runOne(files[0], ''); } catch { throw new Error('rmsd-validation'); }
      } else {
        // Labels and CSV quoting reuse the core rules (unique names, formula-safe text cells).
        await mountCore(py);
        py.globals.set('trajectory_names', JSON.stringify(files.map(f => f.name.replace(/\.[^.]*$/, ''))));
        const labels = JSON.parse(py.runPython("import json\nfrom atomlyze.tables import csv_text, unique_labels\n_labels = unique_labels(json.loads(trajectory_names))\njson.dumps([[label, csv_text([[label]]).rstrip('\\n')] for label in _labels])")) as [string, string][];
        const trajectories: { label: string; frames: number; csv: string; timesFromFile: boolean }[] = [];
        const failures: { file: string; reason: string }[] = [];
        const combined = ['trajectory,frame,time_fs,rmsd_angstrom\n'];
        for (const [n, file] of files.entries()) {
          try {
            const one = await runOne(file, ` ${n + 1}/${files.length}`);
            trajectories.push({ label: labels[n][0], frames: one.frames, csv: one.csv, timesFromFile: one.timesFromFile });
            combined.push(one.csv.split('\n').slice(1).filter(Boolean).map(line => `${labels[n][1]},${line}\n`).join(''));
          } catch (error) {
            const reason = error instanceof Error ? /(?:ValueError|UnicodeDecodeError): (.+)\s*$/.exec(error.message)?.[1] : undefined;
            failures.push({ file: file.name, reason: reason ?? (error instanceof TypeError ? 'not valid UTF-8 or BOM-marked UTF-16 text' : 'could not be read as a fixed-order XYZ trajectory') });
          }
        }
        result = { trajectories, failures, csv: trajectories.length ? combined.join('') : null };
      }
    } else if (task === 'charges') {
      // Hirshfeld/CM5 integration and Mulliken populations, all local.
      // One molecular file, optionally with single-atom files for the user's free atoms.
      const files: File[] = event.data.files ?? [event.data.file];
      if (files.length < 1 || files.length > 20) throw new Error('parser-validation');
      const texts = await Promise.all(files.map(f => decodeFile(f, isWavefunction(f) ? WAVEFUNCTION_LIMIT : 25_000_000)));
      progress(id, 'Loading NumPy locally…');
      await py.loadPackage('numpy');
      await mountCore(py);
      progress(id, 'Integrating the electron density on atom-centred grids locally (larger molecules take longer)…');
      try {
        py.globals.set('charge_files_json', JSON.stringify(files.map((f, i) => [f.name, texts[i]])));
        py.runPython("import json as _json\ncharge_files = _json.loads(charge_files_json)");
        py.globals.set('charge_options', JSON.stringify(event.data.charges ?? {}));
        result = JSON.parse(py.runPython(CHARGES));
      } finally { py.runPython("for _k in ('charge_files', 'charge_files_json'): globals().pop(_k, None)"); }
    } else if (task === 'hole-electron') {
      // Amplitudes, file match, moments and grid integration, all local.
      const files: File[] = event.data.files ?? [];
      if (files.length < 2 || files.length > 3) throw new Error('parser-validation');
      const texts = await Promise.all(files.map(f => decodeFile(f, isWavefunction(f) ? WAVEFUNCTION_LIMIT : 50_000_000)));
      progress(id, 'Loading NumPy locally…');
      await py.loadPackage('numpy');
      await mountCore(py);
      progress(id, 'Matching the files and integrating hole and electron densities locally (larger molecules take longer)…');
      try {
        py.globals.set('hole_files_json', JSON.stringify(files.map((f, i) => [f.name, texts[i]])));
        py.runPython("import json as _json\nhole_files = _json.loads(hole_files_json)");
        py.globals.set('hole_options', JSON.stringify(event.data.hole ?? {}));
        result = JSON.parse(py.runPython(HOLE_ELECTRON));
      } finally { py.runPython("for _k in ('hole_files', 'hole_files_json'): globals().pop(_k, None)"); }
    } else if (task === 'orbitals') {
      // Wavefunction, overlap self-test, populations and an orbital grid, all local.
      const text = await decodeFile(event.data.file, WAVEFUNCTION_LIMIT);
      progress(id, 'Loading NumPy locally…');
      await py.loadPackage('numpy');
      await mountCore(py);
      progress(id, 'Reading the wavefunction and computing the orbital grid locally…');
      try {
        py.globals.set('input_text', text);
        py.globals.set('orbital_options', JSON.stringify(event.data.orbitals ?? {}));
        result = JSON.parse(py.runPython(ORBITALS));
      } finally { py.runPython("globals().pop('input_text', None)"); }
    } else if (task === 'viewer') {
      // Validate with the Atomlyze readers before anything is rendered.
      const text = await decodeFile(event.data.file, isWavefunction(event.data.file) ? WAVEFUNCTION_LIMIT : 25_000_000);
      await mountCore(py);
      if (['fchk', 'fch', 'molden', 'input'].includes(String(event.data.format ?? ''))) { progress(id, 'Loading NumPy locally…'); await py.loadPackage('numpy'); }
      try {
        py.globals.set('input_text', text);
        py.globals.set('viewer_format', String(event.data.format ?? ''));
        result = JSON.parse(py.runPython(VIEWER_MODEL));
      } catch { throw new Error('parser-validation'); }
      finally { py.runPython("globals().pop('input_text', None)"); }
    } else if (task === 'uv-vis' || task === 'ir-raman' || task === 'dos') {
      // Curves are computed in Python; failures are listed per file.
      const files: File[] = event.data.files ?? [];
      if (!files.length || files.length > 20 || files.reduce((n, f) => n + f.size, 0) > 100_000_000) throw new Error('parser-validation');
      await mountCore(py);
      if (task === 'dos' && files.some(f => /\.(fchk|fch|molden|input)$/i.test(f.name))) { progress(id, 'Loading NumPy locally…'); await py.loadPackage('numpy'); }
      py.globals.set('spectrum_options', JSON.stringify({ task, n_files: files.length, ...(event.data.spectrum ?? {}) }));
      py.runPython(SPECTRUM_SETUP);
      for (const [n, file] of files.entries()) {
        progress(id, `Reading ${n + 1} of ${files.length} outputs locally…`);
        let text: string | null = null;
        try { text = await decodeFile(file, isWavefunction(file) ? WAVEFUNCTION_LIMIT : 25_000_000); } catch { text = null; }
        py.globals.set('input_text', text);
        py.globals.set('file_name', file.name.replace(/\.[^.]*$/, ''));
        py.runPython('_add_file()');
        py.runPython("globals().pop('input_text', None)");
      }
      result = JSON.parse(py.runPython('_finish()'));
    } else if (task === 'properties') {
      // One row per file, ORCA or Gaussian; failures are listed, never dropped silently.
      const files: File[] = event.data.files ?? [];
      if (!files.length || files.length > 50 || files.reduce((n, f) => n + f.size, 0) > 100_000_000) throw new Error('parser-validation');
      await mountCore(py);
      py.runPython(PROPERTIES_TABLE);
      for (const [n, file] of files.entries()) {
        progress(id, `Reading ${n + 1} of ${files.length} outputs locally…`);
        let text: string | null = null;
        try { text = await decodeFile(file, 25_000_000); } catch { text = null; }
        py.globals.set('input_text', text);
        py.globals.set('file_name', file.name.replace(/\.[^.]*$/, ''));
        py.runPython('_table.add(file_name, input_text)');
        py.runPython("globals().pop('input_text', None)");
      }
      result = JSON.parse(py.runPython('_finish()'));
    } else if (task === 'structure-info') {
      // Charge, multiplicity and geometry list that prefill the input forms.
      const text = await decodeFile(event.data.file, 2_000_000);
      await mountCore(py);
      try {
        py.globals.set('input_text', text);
        py.globals.set('job_format', String(event.data.format ?? ''));
        result = JSON.parse(py.runPython(STRUCTURE_INFO));
      } catch { throw new Error('parser-validation'); }
      finally { py.runPython("globals().pop('input_text', None)"); }
    } else if (task === 'gaussian-input') {
      // Gaussian 16 input; validation lives in atomlyze.gaussian_input / state.
      const text = await decodeFile(event.data.file, 2_000_000);
      await mountCore(py);
      try {
        py.globals.set('input_text', text);
        py.globals.set('job_fields', JSON.stringify(event.data.gaussian ?? {}));
        py.globals.set('selected_geometry', String(event.data.geometry ?? ''));
        result = JSON.parse(py.runPython(GAUSSIAN_INPUT));
      } catch { throw new Error('parser-validation'); }
      finally { py.runPython("globals().pop('input_text', None)"); }
    } else {
      const checks = await fetch(`${base}checks.py`).then(r => { if (!r.ok) throw Error(); return r.text(); });
      py.runPython(checks);
      py.globals.set('runtime_ms', runtimeMs);
      if (task === 'numpy') {
        await py.loadPackage('numpy');
        result = JSON.parse(py.runPython('numpy_probe(runtime_ms)'));
      } else if (task === 'file-stress') {
        py.runPython('scanner = EnergyScan()');
        const file: File = event.data.file;
        const decoder = new TextDecoder('utf-8', { fatal: true });
        const scanStart = performance.now();
        for (let offset = 0; offset < file.size; offset += 1_048_576) {
          const bytes = await file.slice(offset, offset + 1_048_576).arrayBuffer();
          py.globals.set('chunk', decoder.decode(bytes, { stream: true }));
          py.runPython('scanner.feed(chunk)');
          py.globals.delete('chunk');
          progress(id, `Scanning locally: ${Math.min(offset + bytes.byteLength, file.size)} / ${file.size} bytes`);
        }
        py.globals.set('chunk', decoder.decode());
        py.runPython('scanner.feed(chunk)');
        result = { ...JSON.parse(py.runPython('scanner.result()')), bytes: file.size, scanMs: performance.now() - scanStart };
      } else if (task === 'stress') {
        result = JSON.parse(py.runPython('stream_probe()'));
      } else throw Error();

    }
    if (result && typeof result === 'object' && ['numpy', 'file-stress', 'stress'].includes(task)) {
      result = { ...result, wasmLinearMemoryBytes: py._module?.HEAPU8?.buffer?.byteLength ?? null };
    }
    self.postMessage({ id, kind: 'result', result });
  } catch (error) {
    self.postMessage({ id, kind: 'error', message: error instanceof Error && error.message === 'runtime-download'
      ? 'The program code could not be downloaded because the connection stalled. Try again; the parts already received are kept, so it will be quicker.'
      : error instanceof Error && error.message === 'runtime-start'
      ? 'The program code downloaded but did not start within two minutes. Close other heavy tabs and try again.'
      : error instanceof Error && error.message === 'validation'
      ? 'This structure file or its settings could not be read. Check that the file is plain text and at most 2 MB, and check the processes and memory values.'
      : error instanceof Error && error.message === 'rmsd-validation'
      ? 'The RMSD could not be calculated. Every frame must list the same atoms in the same order with numeric coordinates, the time step must be a positive number, and the files must be within the size limits.'
      : error instanceof Error && error.message === 'parser-validation'
      ? 'This tool cannot read the file. Check that it is the kind of file the tool expects, that it is complete and that it is within the size limit.'
      : 'This browser could not complete the task. Try another browser; Browser diagnostics, described on the Help page, can show what is missing.' });
  }
};
