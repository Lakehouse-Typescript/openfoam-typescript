const palettes = {
  speed: ['#12274a', '#174c81', '#167cb1', '#1db6be', '#64d3ad', '#d6df77', '#ffb949', '#f05c31', '#af2733'],
  signed: ['#152e65', '#1e68a9', '#58a8cf', '#acd7e5', '#f3f4ea', '#f5d6ab', '#f59a62', '#da5338', '#8f2038'],
  heat: ['#121d4d', '#273f8b', '#396cba', '#759fd2', '#d3dbde', '#f7ce86', '#ff9546', '#e34a31', '#932338'],
}
export const labels = {
  speed: 'Speed · m/s',
  p: 'Pressure · m²/s²',
  T: 'Temperature · K',
  curl: 'Vorticity · 1/s',
  nut: 'Viscosity · m²/s',
}
export const fmt = (v, places = 3) =>
  v === 0
    ? '0'
    : Math.abs(v) < 0.001 || Math.abs(v) >= 1e4
      ? v.toExponential(2)
      : Number(v.toFixed(places)).toString()
function lut(colors) {
  const rgb = colors.map((hex) => [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16)))
  const data = new Uint8ClampedArray(256 * 4)
  for (let i = 0; i < 256; i++) {
    const x = (i * (colors.length - 1)) / 255,
      j = Math.min(colors.length - 2, Math.floor(x))
    for (let d = 0; d < 3; d++) data[4 * i + d] = rgb[j][d] + (rgb[j + 1][d] - rgb[j][d]) * (x - j)
    data[4 * i + 3] = 255
  }
  return data
}
function streamlines(ctx, ids, nx, ny, fields, scale) {
  const { u, v } = fields
  const index = (x, y) =>
    x < 0 || y < 0 || x >= nx || y >= ny ? -1 : ids[Math.floor(x) + nx * Math.floor(y)]
  function direction(x, y) {
    const a = index(x, y)
    if (a < 0) return null
    const i = Math.floor(x - 0.5),
      j = Math.floor(y - 0.5),
      fx = x - 0.5 - i,
      fy = y - 0.5 - j
    let dx = 0,
      dy = 0
    for (let r = 0; r <= 1; r++)
      for (let c = 0; c <= 1; c++) {
        const id = index(i + c, j + r)
        const w = (c ? fx : 1 - fx) * (r ? fy : 1 - fy)
        dx += w * u[id < 0 ? a : id]
        dy += w * v[id < 0 ? a : id]
      }
    const speed = Math.hypot(dx, dy)
    return speed < 1e-9 ? null : [dx / speed, dy / speed]
  }
  const space = Math.max(13 / scale, ny / 24),
    cols = Math.ceil(nx / space)
  const used = new Uint8Array(cols * Math.ceil(ny / space))
  const key = (x, y) => Math.floor(x / space) + cols * Math.floor(y / space)
  ctx.save()
  ctx.scale(scale, scale)
  ctx.lineWidth = 1.15 / scale
  ctx.lineJoin = 'round'
  ctx.strokeStyle = 'rgba(255,255,255,.70)'
  ctx.fillStyle = 'rgba(255,255,255,.90)'
  const ds = Math.min(0.28, space * 0.32)
  function trace(x, y, sign) {
    const path = []
    let prevKey = -1,
      entered = 0
    for (let step = 0; step < 900; step++) {
      if (index(x, y) < 0) break
      const k = key(x, y)
      if (k !== prevKey && used[k] && step > 1) break
      if (k !== prevKey) entered = step
      if ((step - entered) * ds > 2.5 * space) break
      used[k] = 1
      prevKey = k
      path.push([x, ny - y])
      const d = direction(x, y)
      if (!d) break
      const mid = direction(x + sign * 0.5 * ds * d[0], y + sign * 0.5 * ds * d[1])
      if (!mid) break
      x += sign * ds * mid[0]
      y += sign * ds * mid[1]
    }
    return path
  }
  for (let col = 0; col < cols; col++)
    for (let row = 0; row < Math.ceil(ny / space); row++) {
      const x = Math.min(nx - 0.01, (col + 0.28) * space),
        y = (row + 0.5) * space
      if (used[key(x, y)] || index(x, y) < 0) continue
      const line = trace(x, y, -1)
        .reverse()
        .concat(trace(x, y, 1).slice(1))
      if (line.length < 7) continue
      ctx.beginPath()
      line.forEach(([x, y], i) => (i ? ctx.lineTo(x, y) : ctx.moveTo(x, y)))
      ctx.stroke()
      const stride = Math.max(10, Math.round(106 / (ds * scale)))
      for (
        let i = Math.min(Math.floor(line.length / 2), Math.round((0.3 + (row % 4) * 0.16) * stride));
        i < line.length - 1;
        i += stride
      ) {
        const [px, py] = line[i],
          [qx, qy] = line[i + 1]
        ctx.save()
        ctx.translate(px, py)
        ctx.rotate(Math.atan2(qy - py, qx - px))
        ctx.scale(1 / scale, 1 / scale)
        ctx.beginPath()
        ctx.moveTo(4, 0)
        ctx.lineTo(-3, -2.3)
        ctx.lineTo(-2, 0)
        ctx.lineTo(-3, 2.3)
        ctx.closePath()
        ctx.fill()
        ctx.restore()
      }
    }
  ctx.restore()
}
export function slice(geometry, plane) {
  const { nx, ny, ids } = geometry
  return ids.subarray(plane * nx * ny, (plane + 1) * nx * ny)
}
export function draw(canvas, geometry, fields, field, plane, lines, edges) {
  const { nx, ny } = geometry,
    ids = slice(geometry, plane),
    values = fields[field]
  const ctx = canvas.getContext('2d', { alpha: false }),
    box = canvas.parentElement
  box.style.aspectRatio = nx + '/' + ny
  box.style.maxWidth = nx / ny < 1.8 ? 'min(100%, 52vh)' : '100%'
  const width = Math.max(200, Math.round(box.clientWidth * Math.min(2, devicePixelRatio)))
  const height = Math.round((width * ny) / nx)
  if (canvas.width !== width || canvas.height !== height) {
    canvas.width = width
    canvas.height = height
  }
  let low = Infinity,
    high = -Infinity
  for (const id of ids)
    if (id >= 0) {
      low = Math.min(low, values[id])
      high = Math.max(high, values[id])
    }
  const signed = field === 'curl' || field === 'p'
  if (signed && low < 0 && high > 0) {
    high = Math.max(Math.abs(low), high)
    low = -high
  }
  if (field === 'speed' || field === 'nut') low = 0
  const palette = signed ? palettes.signed : field === 'T' ? palettes.heat : palettes.speed
  const colors = lut(palette)
  const bitmap = ctx.createImageData(width, height)
  const pixels = bitmap.data
  // The field is interpolated only for display. Probes always read the actual cell.
  const range = high - low
  for (let row = 0; row < height; row++) {
    const y = ny * (1 - (row + 0.5) / height),
      fy = Math.max(0, Math.min(ny - 1, y - 0.5)),
      j = Math.floor(fy),
      dy = fy - j,
      j2 = Math.min(ny - 1, j + 1)
    for (let col = 0; col < width; col++) {
      const x = (nx * (col + 0.5)) / width,
        id = ids[Math.floor(y) * nx + Math.floor(x)],
        offset = 4 * (row * width + col)
      if (id < 0) {
        const value = (row + col) % 12 < 2 ? 28 : 42
        pixels[offset] = value - 14
        pixels[offset + 1] = value
        pixels[offset + 2] = value + 9
        pixels[offset + 3] = 255
        continue
      }
      const fx = Math.max(0, Math.min(nx - 1, x - 0.5)),
        i = Math.floor(fx),
        dx = fx - i,
        i2 = Math.min(nx - 1, i + 1)
      const a = ids[j * nx + i],
        b = ids[j * nx + i2],
        c = ids[j2 * nx + i],
        d = ids[j2 * nx + i2]
      const v = edges
        ? values[id]
        : (1 - dy) * ((1 - dx) * values[a < 0 ? id : a] + dx * values[b < 0 ? id : b]) +
          dy * ((1 - dx) * values[c < 0 ? id : c] + dx * values[d < 0 ? id : d])
      const k = range > 0 ? 4 * Math.max(0, Math.min(255, Math.round((255 * (v - low)) / range))) : 0
      pixels[offset] = colors[k]
      pixels[offset + 1] = colors[k + 1]
      pixels[offset + 2] = colors[k + 2]
      pixels[offset + 3] = 255
    }
  }
  ctx.putImageData(bitmap, 0, 0)
  const scale = width / nx
  if (lines) streamlines(ctx, ids, nx, ny, fields, scale)
  if (edges) {
    ctx.strokeStyle = 'rgba(8,24,44,.38)'
    ctx.lineWidth = 1
    ctx.beginPath()
    for (let i = 1; i < nx; i++) {
      ctx.moveTo(i * scale, 0)
      ctx.lineTo(i * scale, height)
    }
    for (let j = 1; j < ny; j++) {
      ctx.moveTo(0, (j * height) / ny)
      ctx.lineTo(width, (j * height) / ny)
    }
    ctx.stroke()
  }
  return { palette, low, high }
}
export function drawHistory(canvas, history) {
  const w = (canvas.width = canvas.clientWidth * 2),
    h = (canvas.height = canvas.clientHeight * 2)
  const ctx = canvas.getContext('2d')
  const values = history.map((v) => v[1]),
    lo = Math.min(...values),
    hi = Math.max(...values)
  const span = history.at(-1)[0] - history[0][0]
  const gradient = ctx.createLinearGradient(0, 0, 0, h)
  gradient.addColorStop(0, '#1daa8945')
  gradient.addColorStop(1, '#1daa8907')
  ctx.strokeStyle = '#dae5e5'
  ctx.lineWidth = 1.5
  ctx.setLineDash([6, 6])
  for (const y of [8, h / 2, h - 8]) {
    ctx.beginPath()
    ctx.moveTo(0, y)
    ctx.lineTo(w, y)
    ctx.stroke()
  }
  ctx.setLineDash([])
  ctx.beginPath()
  for (const [t, v] of history) {
    const x = span ? ((t - history[0][0]) / span) * w : 0
    const y = hi > lo ? 8 + ((hi - v) / (hi - lo)) * (h - 16) : h / 2
    ctx.lineTo(x, y)
  }
  if (!span) ctx.lineTo(w, h / 2)
  ctx.strokeStyle = '#00877a'
  ctx.lineWidth = 3.5
  ctx.lineJoin = 'round'
  ctx.stroke()
  ctx.lineTo(w, h)
  ctx.lineTo(0, h)
  ctx.closePath()
  ctx.fillStyle = gradient
  ctx.fill()
}
