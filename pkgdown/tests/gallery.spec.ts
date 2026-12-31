import { readFile } from "node:fs/promises";
import { AxeBuilder } from "@axe-core/playwright";
import { expect, type Page, test } from "@playwright/test";

const article = "/articles/pacmap-comparison.html";
const mammoth = `${article}#pacmap-comparison-mammoth`;
const table = ".eg-table";
const methods = ["UMAP", "UMAP PCA", "UMAP PCA100", "PaCMAP"];

// The default macOS WebKit setting uses Option-Tab for links and buttons.
function tabKey(browserName: string) {
  return browserName === "webkit" && process.platform === "darwin" ? "Alt+Tab" : "Tab";
}

test.beforeEach(async ({ page }) => {
  // No network dependency on the equation renderer or other external sites.
  await page.route("https://**/*", (route) => route.abort());
  page.on("pageerror", (error) => {
    throw error;
  });
});

async function accessible(page: Page) {
  const result = await new AxeBuilder({ page })
    .withTags(["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "wcag22aa"])
    .analyze();
  expect(result.violations).toEqual([]);
}

async function fits(page: Page) {
  expect(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth)).toBe(
    true,
  );
  const element = page.locator("dialog[open], .eg-viewer").last();
  expect(await element.evaluate((e) => e.scrollWidth <= e.clientWidth)).toBe(true);
}

test.describe("static article", () => {
  test.use({ javaScriptEnabled: false });
  test("the full ordered table links to every original PNG", async ({ page }) => {
    await page.setViewportSize({ width: 320, height: 680 });
    await page.goto(mammoth);
    await expect(page.locator(".eg-intro")).toBeHidden();
    await expect(page.locator(".eg-viewer")).toBeHidden();
    const rows = page.locator("main tbody tr");
    const datasets = [
      "curve2d",
      "mammoth",
      "scurvehole",
      "isoswiss",
      "hierarchical",
      "spheres",
      "coil20",
      "coil100",
      "macosko2015",
      "mnist",
      "fashion",
      "ng20pacmap",
    ];
    await expect(page.locator("thead th")).toHaveText(["Dataset", ...methods]);
    await expect(rows.locator("th")).toHaveText(datasets);
    await expect(rows.nth(1)).toBeInViewport();
    await expect(rows.nth(1).getByRole("link").first()).toHaveAccessibleDescription(
      /skeleton in profile/,
    );
    const links = await rows.locator("a").evaluateAll((elements) =>
      elements.map((a) => {
        const img = a.querySelector("img");
        return [a.getAttribute("href"), img?.getAttribute("src"), img?.loading];
      }),
    );
    const files = datasets.flatMap((d) =>
      ["umap", "umap-pca", "umap-pca100", "pacmap"].map(
        (m) => `img/pacmap-comparison/${m}/${d}.png`,
      ),
    );
    expect(links).toEqual(files.map((file) => [file, file, "lazy"]));
    for (const file of files) {
      const original = await readFile(`../vignettes/articles/${file}`);
      const published = await readFile(`../docs/articles/${file}`);
      expect(published.equals(original), file).toBe(true);
    }
    expect(
      await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth),
    ).toBe(true);
  });
});

test("choose either method, browse, swap twice, and recover the pair after viewing all methods", async ({
  page,
}) => {
  await page.goto(mammoth);
  await page.getByRole("button", { name: "Compare", exact: true }).click();
  const view = page.locator(".eg-viewer");
  const dataset = view.getByLabel("Dataset", { exact: true });
  await expect(dataset).toHaveValue("mammoth");
  await expect(view).toBeInViewport();
  await expect(page.locator(table)).toBeVisible();
  await view.getByRole("button", { name: "Compare", exact: true }).hover();
  await accessible(page);
  const first = view.getByLabel("First method");
  const second = view.getByLabel("Second method");
  await first.selectOption("UMAP PCA");
  await second.selectOption("UMAP PCA100");
  await view.getByRole("button", { name: "Next dataset" }).click();
  await expect(dataset).toHaveValue("scurvehole");
  await expect(page).toHaveURL(/#pacmap-comparison-scurvehole$/);
  await view.getByRole("button", { name: "Previous dataset" }).click();
  const swap = view.getByRole("button", { name: /Swap/ });
  await swap.click();
  await expect(first).toHaveValue("UMAP PCA100");
  await expect(second).toHaveValue("UMAP PCA");
  await expect(view.getByRole("status")).toHaveText("mammoth. UMAP PCA100, UMAP PCA.");
  await swap.click();
  await view.getByRole("button", { name: "All methods" }).click();
  await expect(view.locator("strong")).toHaveText(methods);
  await expect(view.locator("img:visible")).toHaveCount(4);
  await accessible(page);
  await view.getByRole("button", { name: "Compare" }).click();
  await expect(first).toHaveValue("UMAP PCA");
  await expect(second).toHaveValue("UMAP PCA100");
  await first.selectOption("UMAP PCA100");
  await expect(second).toHaveValue("UMAP PCA");
  await dataset.selectOption("coil100");
  await page.reload();
  await expect(dataset).toHaveValue("coil100");
});

test("skip the full table by keyboard and return to the pair from an article link", async ({
  page,
  browserName,
}) => {
  await page.goto(`${article}#results`);
  const jump = page.getByRole("link", { name: "this comparison widget" });
  const widget = page.getByRole("region", { name: "Comparison widget" });
  const dataset = widget.getByLabel("Dataset", { exact: true });
  await expect(page.locator(".eg-table + .eg-viewer")).toBeVisible();
  await expect(widget.locator("img:visible")).toHaveCount(2);
  await expect(dataset).toHaveValue("curve2d");
  await page.getByRole("link", { name: "table", exact: true }).focus();
  await page.keyboard.press(tabKey(browserName));
  await expect(jump).toBeFocused();
  await page.keyboard.press("Enter");
  await expect(dataset).toBeFocused();
  await expect(dataset).toBeInViewport({ ratio: 1 });
  await page.goBack();
  await expect(page).toHaveURL(/#results$/);
  await page.locator('main p a[href$="#pacmap-comparison-coil20"]').click();
  await expect(dataset).toHaveValue("coil20");
  await expect(widget.locator("img:visible")).toHaveCount(4);
  await jump.click();
  await expect(dataset).toHaveValue("coil20");
  await expect(widget.locator("img:visible")).toHaveCount(2);
});

test("show the complete focused plot across a narrow table", async ({
  page,
  browserName,
}) => {
  await page.setViewportSize({ width: 320, height: 640 });
  await page.goto(`${article}#pacmap-comparison-table`);
  const region = page.locator(table);
  await region.focus();
  const row = region.locator("tbody tr").first().getByRole("link");
  await expect(row).toHaveCount(methods.length);
  for (const link of await row.all()) {
    await page.keyboard.press(tabKey(browserName));
    await expect(link).toBeFocused();
    await expect(link).toBeInViewport({ ratio: 1 });
  }
});

test("fit the full comparison on one toolbar row with centered arrows", async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 800 });
  await page.goto(`${article}#pacmap-comparison-viewer`);
  const view = page.getByRole("region", { name: "Comparison widget" });
  await view.getByLabel("Dataset", { exact: true }).selectOption("macosko2015");
  await view.getByLabel("First method").selectOption("UMAP PCA100");
  const controls = view.locator("select, button:not([aria-haspopup])");
  await expect(controls).toHaveCount(8);
  const centers = await controls.evaluateAll((items) =>
    items.map((item) => {
      const box = item.getBoundingClientRect();
      return box.y + box.height / 2;
    }),
  );
  expect(Math.max(...centers) - Math.min(...centers)).toBeLessThan(1);
  const arrows = view.getByRole("button", { name: /dataset/ });
  await expect(arrows).toHaveCount(2);
  for (const arrow of await arrows.all()) {
    const offset = await arrow.evaluate((button) => {
      const box = button.getBoundingClientRect();
      const icon = button.firstElementChild?.getBoundingClientRect();
      if (!icon) throw new Error("Missing dataset arrow");
      return Math.hypot(
        icon.x + icon.width / 2 - (box.x + box.width / 2),
        icon.y + icon.height / 2 - (box.y + box.height / 2),
      );
    });
    expect(offset).toBeLessThan(1);
  }
  await fits(page);
});

test("keep controls clear of one another with doubled text on a phone", async ({ page }) => {
  await page.setViewportSize({ width: 320, height: 600 });
  await page.goto(`${article}#pacmap-comparison-viewer`);
  await page.addStyleTag({ content: "html { font-size: 200%; }" });
  await page.getByLabel("Dataset", { exact: true }).selectOption("macosko2015");
  const method = page.getByLabel("First method");
  await method.selectOption("UMAP PCA100");
  await expect(page.locator(".eg-panel strong:visible")).toHaveText([
    "UMAP PCA100",
    "PaCMAP",
  ]);
  await fits(page);
  const select = await method.boundingBox();
  const swap = await page.getByRole("button", { name: "Swap" }).boundingBox();
  if (!select || !swap) throw new Error("Missing comparison controls");
  expect(swap.y >= select.y + select.height || swap.x >= select.x + select.width).toBe(true);
  await page.getByRole("button", { name: "Enlarge macosko2015, UMAP PCA100" }).click();
  await fits(page);
  const dialog = page.getByRole("dialog");
  await expect(dialog.locator("img")).toBeInViewport({ ratio: 1 });
  for (const control of await dialog.getByRole("button").all()) {
    await expect(control).toBeInViewport({ ratio: 1 });
  }
});

test("table plot descriptions, focus return and print", async ({ page }) => {
  await page.goto(`${article}#results`);
  await page.getByRole("link", { name: "table", exact: true }).click();
  await expect(page.locator(table)).toBeInViewport();
  await expect(page.getByRole("table")).toHaveAccessibleName(
    "Embeddings by dataset and method",
  );
  const link = page
    .locator(table)
    .getByRole("link", { name: "spheres, UMAP PCA", exact: true });
  await expect(link).toHaveAccessibleDescription(/eleventh cluster/);
  await link.press("Space");
  const dialog = page.getByRole("dialog");
  await expect(dialog).toHaveAccessibleName("spheres, UMAP PCA");
  await expect(dialog).toHaveAccessibleDescription(/eleventh cluster/);
  await dialog.getByRole("button", { name: "Close" }).click();
  await expect(link).toBeFocused();
  await link.press("Enter");
  await page.mouse.click(1, 1);
  await expect(dialog).toBeHidden();
  await expect(link).toBeFocused();
  await page.emulateMedia({ media: "print" });
  await expect(page.locator(".eg-intro")).toBeHidden();
  await expect(page.locator(".eg-viewer")).toBeHidden();
  await expect(page.locator("table img:visible")).toHaveCount(48);
});

test("enlarged swap restores pixels, keyboard focus and article position", async ({
  page,
  browserName,
}) => {
  await page.goto(mammoth);
  await page.getByRole("button", { name: "Compare", exact: true }).click();
  const source = page.getByRole("button", { name: "Enlarge mammoth, UMAP", exact: true });
  await expect(source).toHaveAccessibleDescription(/skeleton in profile/);
  await source.focus();
  const scroll = await page.evaluate(() => scrollY);
  await source.press("Enter");
  const dialog = page.getByRole("dialog");
  const plot = dialog.locator("img");
  const swap = dialog.getByRole("button", { name: /Swap/ });
  await expect(swap).toBeFocused();
  await expect(dialog).toHaveAccessibleName("mammoth, UMAP");
  await expect(dialog).toHaveAccessibleDescription(/skeleton in profile/);
  await page.keyboard.press(`Shift+${tabKey(browserName)}`);
  await expect(dialog.getByRole("button", { name: "Previous method" })).toBeFocused();
  await page.keyboard.press(tabKey(browserName));
  await expect(swap).toBeFocused();
  const before = await plot.screenshot();
  const box = await plot.boundingBox();
  await page.keyboard.press("Space");
  await expect(dialog).toHaveAccessibleName("mammoth, PaCMAP");
  await expect(dialog).toHaveAccessibleDescription(/skeleton in profile/);
  expect(await plot.boundingBox()).toEqual(box);
  expect((await plot.screenshot()).equals(before)).toBe(false);
  await swap.click();
  expect((await plot.screenshot()).equals(before)).toBe(true);
  await page.keyboard.press("ArrowLeft");
  await expect(dialog).toHaveAccessibleName("mammoth, PaCMAP");
  await page.keyboard.press("ArrowRight");
  await expect(dialog).toHaveAccessibleName("mammoth, UMAP");
  await accessible(page);
  await page.keyboard.press("Escape");
  await expect(source).toBeFocused();
  expect(await page.evaluate(() => scrollY)).toBe(scroll);
  await source.press("Space");
  await expect(dialog).toBeVisible();
  await dialog.getByRole("button", { name: "Close" }).click();
  await expect(source).toBeFocused();
});

test("keep the whole image and both controls visible across rotation", async ({ page }) => {
  await page.setViewportSize({ width: 844, height: 390 });
  await page.goto(mammoth);
  await page.getByRole("button", { name: "Compare", exact: true }).click();
  await page.getByLabel("Dataset", { exact: true }).selectOption("macosko2015");
  await page.getByLabel("First method").selectOption("UMAP PCA100");
  await page.getByRole("button", { name: "Enlarge macosko2015, UMAP PCA100" }).click();
  const dialog = page.getByRole("dialog");
  for (const [width, height] of [
    [844, 390],
    [390, 844],
    [320, 600],
    [768, 980],
    [1280, 800],
  ]) {
    await page.setViewportSize({ width, height });
    await fits(page);
    await expect(dialog).toHaveAccessibleName("macosko2015, UMAP PCA100");
    const image = dialog.locator("img");
    await expect(image).toBeInViewport({ ratio: 1 });
    await expect(image).toHaveCSS("object-fit", "contain");
    const box = await image.boundingBox();
    const swap = dialog.getByRole("button", { name: /Swap/ });
    await swap.click();
    await expect(dialog).toHaveAccessibleName("macosko2015, PaCMAP");
    expect(await image.boundingBox()).toEqual(box);
    await swap.click();
    for (const control of await dialog.getByRole("button").all()) {
      await expect(control).toBeInViewport({ ratio: 1 });
    }
  }
  await page.keyboard.press("Escape");
  for (const width of [320, 390, 768, 1280]) {
    await page.setViewportSize({ width, height: 800 });
    await fits(page);
    await page.getByRole("button", { name: "All methods" }).click();
    await fits(page);
    await page.getByRole("button", { name: "Compare" }).click();
  }
});
