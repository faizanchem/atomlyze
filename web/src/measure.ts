// Mirrors atomlyze.geometry exactly for interactive use; tested against the same values.
export type Point = [number, number, number];
const sub = (a: Point, b: Point): Point => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dot = (a: Point, b: Point) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: Point, b: Point): Point => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const norm = (a: Point) => Math.sqrt(dot(a, a));
const degrees = (r: number) => r * 180 / Math.PI;
const MIN = 1e-8;

export function distance(p0: Point, p1: Point): number { return norm(sub(p1, p0)); }

export function angle(p0: Point, p1: Point, p2: Point): number {
  const a = sub(p0, p1), b = sub(p2, p1);
  if (norm(a) < MIN || norm(b) < MIN) throw Error('Angle needs three distinct points');
  return degrees(Math.atan2(norm(cross(a, b)), dot(a, b)));
}

export function dihedral(p0: Point, p1: Point, p2: Point, p3: Point): number {
  const b1 = sub(p1, p0), b2 = sub(p2, p1), b3 = sub(p3, p2);
  const n1 = cross(b1, b2), n2 = cross(b2, b3);
  if (norm(b2) < MIN || norm(n1) < MIN || norm(n2) < MIN) throw Error('Dihedral undefined: points are coincident or collinear');
  const value = degrees(Math.atan2(norm(b2) * dot(b1, n2), dot(n1, n2)));
  return value === -180 ? 180 : value;
}
