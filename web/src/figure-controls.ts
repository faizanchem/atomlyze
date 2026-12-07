// Shared "Figure options" controls (P1). Each plot section owns one set, named by prefix:
// <prefix>-fig-width, <prefix>-fig-dpi, <prefix>-fig-title, <prefix>-fig-legend.
import { DEFAULT_FIGURE, type FigureOptions, WIDTHS_CM, type WidthPreset } from './figure';

const DPIS = [300, 600, 1200];
export const DEFAULT_DPI = 600;
const control = <T extends HTMLElement>(prefix: string, name: string) => document.getElementById(`${prefix}-fig-${name}`) as T | null;

export function figureOptions(prefix: string): FigureOptions {
  const width = control<HTMLSelectElement>(prefix, 'width')?.value;
  return {
    width: width && width in WIDTHS_CM ? width as WidthPreset : DEFAULT_FIGURE.width,
    title: control<HTMLInputElement>(prefix, 'title')?.checked ?? DEFAULT_FIGURE.title,
    legend: control<HTMLInputElement>(prefix, 'legend')?.checked ?? DEFAULT_FIGURE.legend,
  };
}

export function exportDpi(prefix: string): number {
  const dpi = Number(control<HTMLSelectElement>(prefix, 'dpi')?.value);
  return DPIS.includes(dpi) ? dpi : DEFAULT_DPI;
}

export function onFigureOptionsChange(prefix: string, redraw: () => void) {
  for (const name of ['width', 'title', 'legend']) control(prefix, name)?.addEventListener('change', redraw);
}
