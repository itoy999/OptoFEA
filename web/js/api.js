// Backend ile iletişim
async function handle(r) {
  let j;
  try { j = await r.json(); } catch { throw new Error(`Sunucu yanıtı okunamadı (${r.status})`); }
  if (!r.ok || (j && j.error)) throw new Error((j && j.error) || r.statusText);
  return j;
}
export const api = {
  get: (url) => fetch(url).then(handle),
  post: (url, body) => fetch(url, {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
  }).then(handle),
};

export function decodeF32(b64) {
  const bin = atob(b64);
  const buf = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) buf[i] = bin.charCodeAt(i);
  return new Float32Array(buf.buffer);
}
