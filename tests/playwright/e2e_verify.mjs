import assert from "node:assert/strict";
import { spawn } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";

const require = createRequire(import.meta.url);
const playwrightPath = process.env.PLAYWRIGHT_PKG || "/Users/aneeshkrishna/.local/share/dev-toolkit/npm/lib/node_modules/playwright";
const { chromium } = require(playwrightPath);

const ROOT = path.resolve(import.meta.dirname, "../..");
const PORT = 8429;
const BASE_URL = `http://127.0.0.1:${PORT}`;
const SCREENSHOT_DIR = path.join(ROOT, "artifacts", "screenshots");

fs.mkdirSync(SCREENSHOT_DIR, { recursive: true });

function wait(ms) {
  return new Promise((r) => setTimeout(r, ms));
}

async function waitForHealth(timeoutMs = 20000) {
  const start = Date.now();
  while (Date.now() - start < timeoutMs) {
    try {
      const res = await fetch(`${BASE_URL}/api/health`);
      if (res.ok) return;
    } catch {
      // server starting
    }
    await wait(200);
  }
  throw new Error("Server did not become healthy in time");
}

function findCrosscapBinary() {
  const rel = path.join(ROOT, "target/release/crosscap");
  if (fs.existsSync(rel)) return rel;
  const dbg = path.join(ROOT, "target/debug/crosscap");
  if (fs.existsSync(dbg)) return dbg;
  throw new Error("No built crosscap binary found in target/{release,debug}/crosscap");
}

async function main() {
  const bin = findCrosscapBinary();
  const server = spawn(bin, ["serve", "--port", String(PORT), "--web-root", path.join(ROOT, "web")], {
    cwd: ROOT,
    stdio: ["ignore", "pipe", "pipe"],
  });

  let browser;
  try {
    await waitForHealth();
    browser = await chromium.launch({
      headless: true,
      args: ["--use-gl=angle", "--use-angle=swiftshader"],
    });

    const context = await browser.newContext({ viewport: { width: 1440, height: 900 }, acceptDownloads: true });
    const page = await context.newPage();

    const pageErrors = [];
    const unexpectedResponses = [];
    let allowExpectedInvalidGuard = false;

    page.on("pageerror", (err) => pageErrors.push(err.message));
    page.on("console", (msg) => {
      if (msg.type() === "error" && !allowExpectedInvalidGuard) {
        pageErrors.push(`console.error: ${msg.text()}`);
      }
    });
    page.on("response", (res) => {
      if (res.status() >= 400 && !allowExpectedInvalidGuard) {
        unexpectedResponses.push(`${res.status()} ${res.url()}`);
      }
    });

    await page.goto(BASE_URL, { waitUntil: "networkidle" });
    await page.waitForFunction(
      () => document.getElementById("engine-status")?.textContent?.includes("Synchronized"),
      { timeout: 15000 }
    );

    // 1. Desktop canvas and initial Mobius assertions
    const glBox = await page.locator("#gl-canvas").boundingBox();
    const domBox = await page.locator("#domain-canvas").boundingBox();
    assert.ok(glBox && glBox.width > 200 && glBox.height > 200, "WebGL canvas must have non-zero layout box");
    assert.ok(domBox && domBox.width > 200 && domBox.height > 200, "2D domain canvas must have non-zero layout box");

    const canvasDataLen = await page.evaluate(() => {
      const c = document.getElementById("domain-canvas");
      return c ? c.toDataURL().length : 0;
    });
    assert.ok(canvasDataLen > 1500, `Expected non-blank domain canvas, got dataURL len=${canvasDataLen}`);

    const mobiusBadge = await page.locator("#transport-badge").textContent();
    assert.ok(mobiusBadge && mobiusBadge.includes("REVERSED"), `Expected REVERSED badge on Mobius, got: ${mobiusBadge}`);

    await page.screenshot({ path: path.join(SCREENSHOT_DIR, "desktop_mobius_spectrum.png"), fullPage: true });

    // 2. Keyboard Space & ArrowRight interaction
    await page.keyboard.press("Space");
    assert.equal(await page.locator("#btn-play").textContent(), "Play Frame");
    await page.keyboard.press("Space");
    assert.equal(await page.locator("#btn-play").textContent(), "Pause Frame");
    await page.keyboard.press("ArrowRight");

    // 3. Surface toggle to Annulus (orientation preserved) and back to Mobius
    await page.selectOption("#ctrl-surface", "annulus");
    await page.waitForFunction(
      () => document.getElementById("transport-badge")?.textContent?.includes("preserved"),
      { timeout: 10000 }
    );
    await page.selectOption("#ctrl-surface", "mobius");
    await page.waitForFunction(
      () => document.getElementById("transport-badge")?.textContent?.includes("REVERSED"),
      { timeout: 10000 }
    );

    // 4. Inspect all analysis tabs
    const tabExpectations = [
      ["topology", "#topology-summary", "non-orientable|NO"],
      ["traces", "#determinant-cards", "Zeta Regularized"],
      ["worldsheet", "#worldsheet-cards", "Open / Closed Crosscap"],
      ["casimir", "#casimir-cards", "Gauss-Bonnet"],
      ["hodge", "#hodge-cards", "Stiefel-Whitney w1"],
    ];
    for (const [tab, sel, pattern] of tabExpectations) {
      await page.click(`button[data-tab="${tab}"]`);
      await page.waitForTimeout(200);
      const txt = await page.locator(sel).textContent();
      assert.ok(txt && new RegExp(pattern, "i").test(txt), `Tab ${tab} missing expected content '${pattern}'`);
      if (tab === "casimir") {
        await page.screenshot({ path: path.join(SCREENSHOT_DIR, "desktop_casimir_geodesics.png"), fullPage: true });
      }
      if (tab === "hodge") {
        await page.screenshot({ path: path.join(SCREENSHOT_DIR, "desktop_hodge_pde.png"), fullPage: true });
      }
    }

    // 5. Export JSON verification
    const [download] = await Promise.all([
      page.waitForEvent("download"),
      page.click("#btn-export"),
    ]);
    const dlPath = await download.path();
    assert.ok(dlPath, "Export download path must exist");
    const exported = JSON.parse(fs.readFileSync(dlPath, "utf-8"));
    assert.ok(exported.geometry && exported.topology && exported.spectrum, "Export JSON must include geometry, topology, spectrum");

    // 6. Singular geometry guard check (W = 3.0 >= 2R)
    allowExpectedInvalidGuard = true;
    await page.fill("#ctrl-width", "3.0");
    await page.locator("#ctrl-width").dispatchEvent("change");
    await page.waitForFunction(
      () => !document.getElementById("error-banner")?.classList.contains("hidden"),
      { timeout: 10000 }
    );
    const alertText = await page.locator("#error-banner").textContent();
    assert.ok(alertText && alertText.includes("Invalid configuration"), `Expected guard banner, got: ${alertText}`);
    await page.fill("#ctrl-width", "0.8");
    await page.locator("#ctrl-width").dispatchEvent("change");
    await page.waitForFunction(
      () => document.getElementById("engine-status")?.textContent?.includes("Synchronized"),
      { timeout: 10000 }
    );
    allowExpectedInvalidGuard = false;

    assert.equal(pageErrors.length, 0, `Unexpected page errors: ${pageErrors.join("; ")}`);
    assert.equal(unexpectedResponses.length, 0, `Unexpected HTTP >=400 errors: ${unexpectedResponses.join("; ")}`);

    // 7. Mobile viewport layout verification
    const mobilePage = await browser.newPage({ viewport: { width: 390, height: 844 } });
    await mobilePage.goto(BASE_URL, { waitUntil: "networkidle" });
    await mobilePage.waitForFunction(
      () => document.getElementById("engine-status")?.textContent?.includes("Synchronized"),
      { timeout: 15000 }
    );
    const overflow = await mobilePage.evaluate(
      () => document.documentElement.scrollWidth - window.innerWidth
    );
    assert.ok(overflow <= 2, `Mobile horizontal overflow detected: ${overflow}px`);
    await mobilePage.screenshot({ path: path.join(SCREENSHOT_DIR, "mobile_overview.png"), fullPage: false });

    console.log("Playwright E2E UI verification passed (desktop + mobile + screenshots saved).");
  } finally {
    if (browser) await browser.close();
    server.kill("SIGTERM");
  }
}

main().catch((err) => {
  console.error("E2E verification failed:", err);
  process.exit(1);
});
