# Embedding galleries

The [PaCMAP comparison](../vignettes/articles/pacmap-comparison.Rmd) uses
[`embedding_gallery()`](../vignettes/articles/embedding-gallery.R) to publish
saved, square PNGs. Building the article never fits a model.

## Add a comparison

Edit the `pacmap-gallery` chunk. The order of the named vectors sets the row and
column order. The first and last methods form the initial pair.

- For a dataset, add `<dataset>.png` to each method directory under
  `vignettes/articles/img/pacmap-comparison/`. Add one entry to `datasets` with
  a short description of what the maps show for screen readers.
- For a method, add a directory containing every dataset and one entry in
  `methods` mapping the directory name to the display label.
- Link existing text to a row with `[mammoth][mammoth]` or to the entire table
  with `[table][full-table]`. A dataset link shows all methods so readers can
  check any column mentioned in the text.

The helper checks every path and emits the complete linked table. The viewer
reads that table and appears below it. Keep the `[comparison-widget]` link
above the table so keyboard users can bypass the image links. The introduction
uses the gallery directory name followed by `-intro` as its ID. The script
reveals it once the viewer is ready.

Print, Markdown and browsers without JavaScript keep the original table order.
If that order changes, review the article's column references and update the
expected order in the browser test.

## Check the rendered article

With the package's website dependencies, Pandoc, Node.js 26 and Python 3 installed,
run these commands from the repository root.

```sh
cd pkgdown
npm ci --ignore-scripts
npx playwright install chromium --only-shell
npm run check
```

Alternatively, skip the browser installation and run
`CHROME_CHANNEL=chrome npm run check` with an installed Chrome. The check runs
Biome, strict TypeScript checks on the browser JavaScript and tests, then
rebuilds the article and runs Playwright against a loopback server. The build
calls `pkgdown::init_site()` to refresh the site assets before knitting.
Open `docs/articles/pacmap-comparison.html` from the repository root to inspect
the result. Node.js is only needed for development checks.

For the three browser engines, run the following from this directory after
building the article.

```sh
npx playwright install --only-shell chromium firefox webkit
npm test -- --browser=all --workers=1
```

The [pkgdown workflow](../.github/workflows/pkgdown.yaml) runs
`npm run check:source` and the three browser suites against the site it
just built. These checks run on pull requests and must pass before any
site upload. Only the deploy job has write access.

## Review keyboard and screen reader behavior

1. Follow **this comparison widget** in Results. Focus should move straight
   to the dataset selector. Choose **mammoth** and check that the plot
   buttons identify both the method and the change in the skeleton's shape.
2. Enlarge a plot. Check the dialog name and description. Press Space twice.
   The heading should announce the current method and the image should return
   to its original position. The arrow keys step through methods. Escape
   should return focus to the original plot.
3. Follow **coil20** in the discussion. All four methods should appear.
   At phone width, tab across a table row and check that each plot comes
   fully into view. Check that print preview contains the complete table.

Playwright checks keyboard behavior and accessible names and descriptions.
The axe scans cover the article with the viewer in both modes and with a
dialog open. Listen for missing or repetitive announcements in a screen
reader when changing the controls.
