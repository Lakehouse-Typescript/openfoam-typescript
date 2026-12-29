import { chromium } from 'playwright'
import assert from 'node:assert/strict'
import { pathToFileURL } from 'node:url'
import { readFile } from 'node:fs/promises'

const browser = await chromium.launch({ headless: true })
try {
  const context = await browser.newContext({
    offline: true,
    viewport: { width: 1450, height: 930 },
    acceptDownloads: true,
  })
  const page = await context.newPage()
  const errors = []
  page.on('pageerror', (e) => errors.push(e.message))
  await page.goto(pathToFileURL('build/viewer.html').href)
  const id = (name) => page.locator('#' + name)
  const status = (pattern) =>
    page.waitForFunction((re) => new RegExp(re).test(document.querySelector('#status').textContent), pattern)
  await status('Step 290$')
  await page.waitForFunction(() => document.querySelector('#cells').textContent.includes('2,302'))
  assert.equal(await id('error').isVisible(), false)
  await page.screenshot({ path: 'build/desktop.png', fullPage: true })
  const preview = await id('plot').evaluate((el) => el.toDataURL())
  assert.ok(preview.length > 10000)
  await id('plot').hover({ position: { x: 65, y: 50 } })
  assert.match(await id('probe').textContent(), /Cell/)
  await page.getByRole('button', { name: 'Temperature', exact: true }).click()
  await page.waitForFunction(() => document.querySelector('#units').textContent.includes('K'))
  assert.notEqual(await id('plot').evaluate((el) => el.toDataURL()), preview)
  await id('step').click()
  await status('Step 291$')
  await id('run').click()
  await status('Running .*Step 29[3-9]|Running .*Step [3-9]\\d\\d')
  await id('run').click()
  await status('Paused')
  await id('lines').uncheck()
  await id('mesh').check()
  const file = page.waitForEvent('download')
  await id('export').click()
  const download = await file
  assert.match(download.suggestedFilename(), /^wake-\d+\.vtu$/)
  assert.match(await readFile(await download.path(), 'utf8'), /NumberOfCells="2302"/)
  await id('reset').click()
  await status('Step 0$')
  await id('case').selectOption('duct')
  await id('resolution').selectOption('6')
  await id('model').selectOption('wale')
  await id('nu').fill('0.02')
  await id('apply').click()
  await page.waitForFunction(() => document.querySelector('#cells').textContent === '216')
  assert.ok(await id('plane').isVisible())
  await id('plane').press('ArrowRight')
  await id('step').click()
  await status('Step 1$')
  await page.getByRole('button', { name: 'Eddy viscosity' }).click()
  await page.waitForFunction(() => document.querySelector('#units').textContent.includes('Viscosity'))
  await page.setViewportSize({ width: 390, height: 844 })
  await page.reload()
  await status('Step 290$')
  await page.waitForFunction(() => document.querySelector('#cells').textContent.includes('2,302'))
  await page.screenshot({ path: 'build/mobile.png', fullPage: true })
  for (const [width, height] of [
    [360, 780],
    [390, 844],
    [768, 960],
    [940, 780],
    [1280, 800],
  ]) {
    await page.setViewportSize({ width, height })
    const size = await page.evaluate(() => ({ page: document.documentElement.scrollWidth, view: innerWidth }))
    assert.ok(size.page <= size.view, 'overflow at ' + width)
  }
  assert.deepEqual(errors, [])
  console.log(
    'Verified offline playback, probes, rendering, field controls, 3D slices, VTU export and five viewport widths.',
  )
} finally {
  await browser.close()
}
