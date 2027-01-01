// Draws finished pictures off screen, at any size and with smooth edges,
// independently of the window.
import { View } from './view.js';

export const SIZES = { view: 'Same as view', '1280x720': 'HD 1280 × 720', '1920x1080': 'Full HD 1920 × 1080', '3840x2160': '4K 3840 × 2160', '1080x1080': 'Square 1080 × 1080', '1080x1920': 'Portrait 1080 × 1920', custom: 'Custom' };
export const BACKDROPS = { view: 'Same as view', white: 'White', black: 'Black', clear: 'Transparent' };

export class Studio {
  constructor(source, { width, height, smooth = true, backdrop = 'view' }) {
    const coarse = matchMedia('(pointer: coarse)').matches, samples = smooth && width * height * 4 <= (coarse ? 16.7e6 : 67e6) ? 2 : 1;
    this.width = width; this.height = height; this.canvas = document.createElement('canvas');
    this.view = new View(this.canvas, { width: width * samples, height: height * samples, alpha: backdrop === 'clear', shadow: coarse ? 2048 : 4096 });
    const v = this.view, c = source.camera; v.canvas.width = v.fixed.width; v.canvas.height = v.fixed.height;
    if (v.gl.drawingBufferWidth !== v.fixed.width || v.gl.drawingBufferHeight !== v.fixed.height) { this.close(); throw new Error('This device cannot draw pictures that large. Choose a smaller size'); }
    v.setTheme(backdrop === 'view' || backdrop === 'clear' ? source.dark : backdrop === 'black'); if (backdrop === 'white') v.back = [1, 1, 1]; if (backdrop === 'black') v.back = [0, 0, 0];
    v.options = structuredClone(source.options); Object.assign(v.camera, structuredClone(c));
    if (source.fitted) v.fit(source.fitted); else v.camera.distance *= Math.max(1, source.width / source.height * height / width);     // keep what the window shows inside the picture
    this.yaw = v.camera.yaw; this.out = document.createElement('canvas'); this.out.width = width; this.out.height = height;
  }
  // v = { mesh }, { field } or { cloud }, turn in degrees around the subject
  async shoot(v, scene, turn = 0) {
    const { view, out, canvas } = this; view.camera.yaw = this.yaw + turn * Math.PI / 180;
    if (v?.mesh) view.setMesh(v.mesh); else if (v?.field) view.setField(v.field); else { view.setMesh(null); view.setFrame(v?.cloud ?? null); }
    view.setScene(scene); if (view.gl.isContextLost()) throw new Error('The graphics processor gave up. Choose a smaller size');
    view.draw(); const g = out.getContext('2d'); g.clearRect(0, 0, out.width, out.height); g.imageSmoothingQuality = 'high'; g.drawImage(canvas, 0, 0, out.width, out.height);
    const blob = await new Promise(r => out.toBlob(r, 'image/png')); if (!blob) throw new Error('This device ran out of memory. Choose a smaller size'); return blob;
  }
  close() { this.view.close(); this.canvas.width = this.canvas.height = 1; if (this.out) this.out.width = this.out.height = 1; }
}
export function pixels(o, view) {
  const even = v => Math.max(16, 2 * Math.round(v / 2)); if (o.size === 'custom') return [even(o.width), even(o.height)];
  if (o.size !== 'view') return o.size.split('x').map(Number); const k = Math.min(devicePixelRatio || 1, 2); return [even(view.width * k), even(view.height * k)];
}
