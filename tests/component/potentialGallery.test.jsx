// @vitest-environment jsdom
import { describe, expect, it, vi } from 'vitest';
import { fireEvent, render, screen, within } from '@testing-library/react';
import { createCoordinateArray } from '../../src/physics/quantum.js';
import { createEvolution } from '../../src/physics/evolution.js';
import { defaultModel, potentials } from '../../src/components/controls.jsx';
import { PotentialGallery, potentialCut } from '../../src/components/potentialGallery.jsx';
import { slitResolution } from '../../src/components/measurements.jsx';

const models = Object.fromEntries(potentials.map(p => [p.id, defaultModel(p.id)]));
const n = 32, L = 10, mass = 1.35, time = 0.7;
const coord = createCoordinateArray(n, L);

describe('native potential gallery', () => {
  it.each(potentials)('plots the same values as the $name solver on a shifted grid', ({ id }) => {
    const model = id === 'custom' ? models.custom : { ...models[id], centre: [0.3, -0.45, 0.8] };
    const V = createEvolution(coord, L, { model, dt: 0.01, mass }).sample(time);
    const { axes, rows } = potentialCut(model, coord, mass, time);
    const [h, d] = Array.from(axes, a => 'xyz'.indexOf(a));
    const fixed = 3-h-d;
    const slice = Math.floor(n*(model.centre[fixed]/L + 0.5));
    for (let j = 0; j < n; j++) {
      expect(rows[j].every((v, i) => v === V[i*n**h + j*n**d + slice*n**fixed])).toBe(true);
    }
  });

  it('uses an active direction when a trap or custom field varies only along z', () => {
    const trap = { ...models.harmonic, params: { omegaX: 0, omegaY: 0, omegaZ: 1 } };
    for (const model of [trap, { ...models.custom, source: 'z^2' }]) {
      const { axes, rows } = potentialCut(model, coord, mass, time);
      expect(axes).toContain('z');
      expect(new Set(rows[0]).size).toBeGreaterThan(1);
    }
    expect(potentialCut({ ...models.custom, source: 'sqrt(-t)' }, coord, mass, time)).toBeNull();
  });

  it('offers every model with a plot and keeps the selected model visible when folded', () => {
    const props = { models, options: potentials, select: vi.fn(), N: n, L, mass };
    const { rerender } = render(<PotentialGallery {...props} model={models.free} />);
    const gallery = within(screen.getByRole('group', { name: 'potential gallery' }));
    expect(gallery.getAllByRole('button')).toHaveLength(6);
    fireEvent.click(screen.getByRole('button', { name: 'all 18 models' }));
    for (const { name } of potentials) {
      const tile = gallery.getByRole('button', { name });
      expect(tile.querySelectorAll('path').length).toBeGreaterThan(3);
      expect(tile.innerHTML).not.toMatch(/NaN|Infinity/);
    }
    fireEvent.click(gallery.getByRole('button', { name: 'ring trap' }));
    expect(props.select).toHaveBeenCalledWith('ring');
    rerender(<PotentialGallery {...props} model={models.ring} />);
    expect(gallery.getByRole('button', { name: 'ring trap' })).toHaveAttribute('aria-pressed', 'true');
  });
});

describe('slit geometry on the sampled grid', () => {
  function inspection(params, centre = [0,0,0]) {
    const model = { ...models.doubleSlit, centre, params: { ...models.doubleSlit.params, ...params } };
    const { axes, rows, near } = potentialCut(model, coord, mass, 0);
    const row = rows[near];
    return { axes, row, warning: slitResolution(row, coord, model) };
  }
  it.each([['x','yx'], ['y','zy'], ['z','xz']])('rotates the mask with the %s wall', (axis, expected) => {
    const { axes, row, warning } = inspection({ axis });
    expect(axes).toBe(expected);
    expect(row.filter(v => v === 0)).toHaveLength(6);
    expect(warning).toBe('');
    expect(inspection({ axis, openings: 'closed' }).row.every(v => v === 30)).toBe(true);
  });
  it('warns when a wall vanishes, is under-resolved or is clipped at an edge', () => {
    expect(inspection({ height: 0 }).warning).toMatch(/zero height/);
    expect(inspection({ width: 0.6 }).warning).toMatch(/fewer than three/);
    expect(inspection({}, [0,4,0]).warning).toMatch(/cuts off/);
    expect(inspection({}, [4.8,0,0]).warning).toMatch(/edge/);
  });
});
