// .aim project files in the browser. Settings sit in the first part of the zip,
// so a large project need not be read whole. The format is described in project.py.
const KIND = 'fluid-predictor-project';
export async function readProject(file) {
  const other = () => new Error('This is not a Fluid Predictor project'), head = new DataView(await file.slice(0, 30).arrayBuffer());
  if (head.byteLength < 30 || head.getUint32(0, true) !== 0x04034b50) throw other();
  const method = head.getUint16(8, true), size = head.getUint32(18, true), at = 30 + head.getUint16(26, true), skip = head.getUint16(28, true);
  if (await file.slice(30, at).text() !== 'manifest.json' || size > 64e6 || ![0, 8].includes(method)) throw other();
  const part = file.slice(at + skip, at + skip + size); let raw;
  if (method && !window.DecompressionStream) throw new Error('This browser is too old to read settings from a project. On iPhone, iOS 16.4 or later is needed');
  try { raw = JSON.parse(await (method ? new Response(part.stream().pipeThrough(new DecompressionStream('deflate-raw'))) : part).text()); } catch { throw new Error('The project is damaged and cannot be read'); }
  if (raw?.kind !== KIND) throw other(); if (raw.version !== 1) throw new Error('This project was saved by a newer version of the app');
  return raw;
}
function crc(data) { let c = -1; for (const b of data) { c ^= b; for (let k = 0; k < 8; k++) c = c >>> 1 ^ (c & 1 ? 0xEDB88320 : 0); } return ~c >>> 0; }
export function writeSettings(scene, look) {        // a zip with the manifest alone, not compressed
  const text = new TextEncoder(), name = text.encode('manifest.json'), data = text.encode(JSON.stringify({ kind: KIND, version: 1, scene, look })), sum = crc(data), n = name.length;
  const local = new DataView(new ArrayBuffer(30)), central = new DataView(new ArrayBuffer(46)), end = new DataView(new ArrayBuffer(22));
  const put = (v, at, ...values) => { for (const [size, value] of values) { size === 4 ? v.setUint32(at, value, true) : v.setUint16(at, value, true); at += size; } };
  const common = [[2, 20], [2, 0x800], [2, 0], [2, 0], [2, 0x21], [4, sum], [4, data.length], [4, data.length], [2, n], [2, 0]];
  put(local, 0, [4, 0x04034b50], ...common); put(central, 0, [4, 0x02014b50], [2, 20], ...common);
  put(end, 0, [4, 0x06054b50], [2, 0], [2, 0], [2, 1], [2, 1], [4, 46 + n], [4, 30 + n + data.length], [2, 0]);
  return new Blob([local.buffer, name, data, central.buffer, name, end.buffer], { type: 'application/octet-stream' });
}
