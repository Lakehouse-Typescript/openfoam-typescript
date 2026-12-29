import { draw, drawHistory, fmt, labels, slice } from './plot.js'
const $ = (id) => document.getElementById(id)
const seed = JSON.parse($('seed').textContent)
const descriptions = {
  wake: 'Cool fluid passes a heated obstacle at 1 m/s. Inspect the wake as heat travels downstream.',
  cavity: 'A lid moving at 1 m/s drives recirculation in a square cavity.',
  convection:
    'A 320 K wall heats the left side while a 280 K wall cools the right. Buoyancy drives the flow.',
  vortices: 'Four counter-rotating vortices decay on a periodic square as viscosity dissipates their energy.',
  channel: 'A uniform body force drives the flow between two walls held at 320 K and 280 K.',
  duct: 'A heated floor warms the flow in a rectangular duct. Move the depth slice to explore the 3D field.',
}
const defaults = {
  wake: [0.0015, 0.32],
  cavity: [0.01, 0.4],
  convection: [0.006, 1],
  vortices: [0.05, 0.6],
  channel: [0.001, 0.35],
  duct: [0.04, 0.25],
}
const fields = Array.from(document.querySelectorAll('[data-field]'))
const workerURL = URL.createObjectURL(new Blob([atob('__WORKER__')], { type: 'text/javascript' }))
let worker,
  geometry,
  values,
  stats,
  settings,
  history = [],
  running = false,
  pending = false,
  active = 'speed',
  pointer
let drawPending = false
function populate() {
  const name = $('case').value
  const choices = name === 'duct' ? [4, 6, 8, 10, 12] : [8, 12, 16, 20, 24, 28, 32, 40]
  $('resolution').replaceChildren(...choices.map((n) => new Option(n, n)))
  $('resolution').value = name === 'duct' ? 8 : name === 'wake' ? seed.n : 24
  $('model').value = name === 'channel' ? 'kEpsilon' : 'laminar'
  $('nu').value = defaults[name][0]
  defaultDt()
}
function defaultDt() {
  $('dt').value = Number((defaults[$('case').value][1] / Number($('resolution').value)).toPrecision(7))
}
function draft() {
  return {
    name: $('case').value,
    n: Number($('resolution').value),
    model: $('model').value,
    nu: $('nu').valueAsNumber,
    dt: $('dt').valueAsNumber,
  }
}
function controls() {
  $('run').disabled = !stats
  $('run').querySelector('span').textContent = running ? 'Pause' : 'Run'
  $('runIcon').setAttribute('d', running ? 'M5 4h3v12H5zM12 4h3v12h-3z' : 'M5 3l11 7-11 7z')
  $('step').disabled = !stats || running || pending
  $('reset').disabled = !stats
  $('export').disabled = !stats || (pending && !running)
  $('status').classList.toggle('running', running)
  $('status').textContent = stats
    ? (running ? 'Running' : 'Paused') + ' · ' + stats.time.toFixed(3) + ' s · Step ' + stats.step
    : 'Preparing mesh'
}
function schedule() {
  if (drawPending) return
  drawPending = true
  requestAnimationFrame(() => {
    drawPending = false
    if (!stats || !geometry) return
    const { palette, low, high } = draw(
      $('plot'),
      geometry,
      values,
      active,
      +$('plane').value,
      $('lines').checked,
      $('mesh').checked,
    )
    $('units').textContent = labels[active]
    $('ramp').style.background =
      low === high ? palette[0] : 'linear-gradient(90deg,' + palette.join(',') + ')'
    $('ticks').replaceChildren(
      ...(low === high
        ? [low]
        : [low, low + (high - low) * 0.25, (high + low) / 2, low + (high - low) * 0.75, high]
      ).map((v) => {
        const el = document.createElement('span')
        el.textContent = fmt(v)
        return el
      }),
    )
    $('cells').textContent = geometry.total.toLocaleString('en-US')
    $('co').textContent = stats.courant.toFixed(4)
    $('div').textContent = stats.maxDivergence.toExponential(2) + ' s⁻¹'
    $('net').textContent = stats.netFlux.toExponential(2) + ' m³/s'
    $('energy').textContent = stats.kineticEnergy.toPrecision(5)
    $('timeRange').textContent = history[0][0].toFixed(2) + ' to ' + history.at(-1)[0].toFixed(2) + ' s'
    drawHistory($('chart'), history)
    updateProbe()
  })
}
function setField(field) {
  active = field
  for (const b of fields) b.setAttribute('aria-pressed', String(b.dataset.field === field))
  schedule()
}
function advance() {
  if (pending || !stats) return
  pending = true
  worker.postMessage({ type: 'step' })
  controls()
}
function fail(message) {
  $('error').textContent = message
  $('error').hidden = false
  running = false
  pending = false
  controls()
  $('apply').disabled = false
}
function openCase(config, initialSeed) {
  worker?.terminate()
  running = false
  pending = true
  stats = null
  geometry = null
  values = null
  pointer = null
  history = initialSeed?.history.slice() ?? []
  $('probe').hidden = true
  $('plot').getContext('2d').clearRect(0, 0, $('plot').width, $('plot').height)
  $('chart').getContext('2d').clearRect(0, 0, $('chart').width, $('chart').height)
  for (const id of ['cells', 'co', 'div', 'net', 'energy', 'timeRange']) $(id).textContent = '...'
  settings = { ...config }
  $('apply').disabled = true
  $('error').hidden = true
  $('title').textContent = Array.from($('case').options).find((o) => o.value === settings.name).textContent
  $('description').textContent = descriptions[settings.name]
  $('planeRow').hidden = true
  controls()
  worker = new Worker(workerURL)
  worker.onerror = (e) => fail(e.message ?? 'Unable to start the local solver')
  worker.onmessage = ({ data }) => {
    if (data.type === 'error') {
      fail(data.message)
      return
    }
    if (data.type === 'file') {
      const url = URL.createObjectURL(new Blob([data.text], { type: 'application/xml' }))
      const link = document.createElement('a')
      link.href = url
      link.download = settings.name + '-' + data.step + '.vtu'
      link.click()
      setTimeout(() => URL.revokeObjectURL(url), 1000)
      return
    }
    pending = false
    stats = data.stats
    values = data.fields
    if (data.geometry) {
      geometry = data.geometry
      $('planeRow').hidden = geometry.nz === 1
      $('plane').max = geometry.nz - 1
      $('plane').value = Math.floor(geometry.nz / 2)
      for (const b of fields)
        b.hidden =
          (b.dataset.field === 'nut' && settings.model === 'laminar') ||
          (b.dataset.field === 'T' && !geometry.thermal)
      if (fields.find((b) => b.dataset.field === active).hidden) setField('speed')
    }
    if (history.at(-1)?.[0] !== stats.time)
      history.push([stats.time, stats.kineticEnergy, stats.maxDivergence])
    if (history.length > 400) history.shift()
    controls()
    schedule()
    if (running)
      requestAnimationFrame(() => {
        if (running) advance()
      })
  }
  worker.postMessage({ type: 'open', ...config, seed: initialSeed })
}
function updateProbe() {
  const el = $('probe')
  if (!pointer || !geometry || !values) {
    el.hidden = true
    return
  }
  const { nx, ny, h } = geometry
  const w = $('canvasWrap').clientWidth,
    height = $('canvasWrap').clientHeight
  const x = Math.floor((pointer.x / w) * nx),
    y = ny - 1 - Math.floor((pointer.y / height) * ny)
  const cell = slice(geometry, +$('plane').value)[x + y * nx]
  el.textContent =
    cell < 0
      ? 'Solid wall'
      : 'Cell ' +
        cell +
        '  ·  ' +
        fmt((x + 0.5) * h) +
        ', ' +
        fmt((y + 0.5) * h) +
        ' m\n' +
        fmt(values[active][cell], 5) +
        ' ' +
        labels[active].split(' · ')[1]
  el.hidden = false
  el.style.left = Math.max(0, Math.min(pointer.x + 14, w - el.offsetWidth - 5)) + 'px'
  el.style.top =
    Math.max(
      0,
      pointer.y > height / 2
        ? pointer.y - el.offsetHeight - 10
        : Math.min(pointer.y + 10, height - el.offsetHeight),
    ) + 'px'
}
$('plot').onpointermove = (e) => {
  pointer = { x: e.offsetX, y: e.offsetY }
  updateProbe()
}
$('plot').onpointerleave = () => {
  pointer = null
  updateProbe()
}
$('case').onchange = () => {
  populate()
  $('apply').disabled = false
}
$('resolution').onchange = defaultDt
$('settings').oninput = () => {
  $('apply').disabled = false
}
$('settings').onsubmit = (e) => {
  e.preventDefault()
  openCase(draft())
}
$('run').onclick = () => {
  running = !running
  controls()
  if (running) advance()
}
$('step').onclick = advance
$('reset').onclick = () => {
  openCase(settings)
  $('apply').disabled = JSON.stringify(draft()) === JSON.stringify(settings)
}
$('export').onclick = () => {
  running = false
  controls()
  worker.postMessage({ type: 'export' })
}
for (const b of fields) b.onclick = () => setField(b.dataset.field)
for (const name of ['plane', 'mesh', 'lines']) $(name).oninput = schedule
new ResizeObserver(schedule).observe($('canvasWrap'))
populate()
openCase(draft(), seed)
