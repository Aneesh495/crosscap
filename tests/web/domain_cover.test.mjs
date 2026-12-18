import assert from 'node:assert/strict';
import { DomainAndChartsView } from '../../web/src/domain_view.ts';

function checkDoubleCoverPicking() {
  let click;
  let outlines = 0;
  const noop = () => {};
  const ctx = {
    save: noop, restore: noop, scale: noop, fillRect: noop, beginPath: noop,
    moveTo: noop, lineTo: noop, closePath: noop, stroke: noop, fill: noop,
    fillText: noop,
  };
  ctx.closePath = () => outlines++;
  globalThis.window = { devicePixelRatio: 1 };
  const canvas = {
    getContext: () => ctx,
    getBoundingClientRect: () => ({ left: 0, top: 0, width: 268, height: 168 }),
    addEventListener: (name, fn) => { assert.equal(name, 'click'); click = fn; },
  };
  const info = { textContent: '' };
  const view = new DomainAndChartsView(canvas, info);
  const geom = { domain: { length: 1, width: 1, seam_orientation: 'Reversed' }, transport: { samples: [] } };
  const verts = [
    { tau: .1, sigma: .7 }, { tau: .2, sigma: .8 }, { tau: .3, sigma: .9 },
    { tau: .1, sigma: .1 }, { tau: .2, sigma: .2 }, { tau: .3, sigma: .3 },
    { tau: .7, sigma: .7 }, { tau: .8, sigma: .8 }, { tau: .9, sigma: .9 },
  ];
  view.setData(geom, { vertices: verts, faces: [
    { id: 12, vertices: [0, 1, 2], intrinsic_area: .1 },
    { id: 20, vertices: [3, 4, 5], intrinsic_area: .1 },
    { id: 34, vertices: [6, 7, 8], intrinsic_area: .1 },
  ], summary: { euler_characteristic: 0 } }, { raw_mode_field: [] });

  view.drawDomain(0, 'cover');
  click({ clientX: 54, clientY: 54 });
  assert.match(info.textContent, /Face #12/);
  click({ clientX: 154, clientY: 114 });
  assert.match(info.textContent, /Face #12.*Sheet 2/);
  click({ clientX: 154, clientY: 54 });
  assert.match(info.textContent, /Face #20.*Sheet 2/);
  assert.equal(outlines, 6);
}

checkDoubleCoverPicking();
console.log('Double-cover canvas picking passed');
