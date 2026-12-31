// The linked table is the data source and remains usable without this script.
(() => {
  /** @param {string} label */
  function button(label) {
    const control = document.createElement("button");
    control.type = "button";
    control.textContent = label;
    return control;
  }

  /** @param {string} name @param {string[]} options */
  function picker(name, options) {
    const select = document.createElement("select");
    select.setAttribute("aria-label", name);
    for (const option of options) select.add(new Option(option));
    return select;
  }

  /** @param {string} name */
  function group(name) {
    const div = document.createElement("div");
    div.className = name;
    return div;
  }

  /** @param {string} label @param {(step: number) => void} action */
  function arrows(label, action) {
    /** @param {number} step */
    function arrow(step) {
      const control = button("");
      control.className = "eg-arrow";
      const svg = "http://www.w3.org/2000/svg";
      const icon = document.createElementNS(svg, "svg");
      icon.setAttribute("aria-hidden", "true");
      icon.setAttribute("viewBox", "0 0 16 16");
      const path = document.createElementNS(svg, "path");
      path.setAttribute("d", step < 0 ? "M10.5 3 5.5 8l5 5" : "M5.5 3l5 5-5 5");
      icon.append(path);
      control.append(icon);
      control.setAttribute("aria-label", `${step < 0 ? "Previous" : "Next"} ${label}`);
      control.onclick = () => action(step);
      return control;
    }
    return { previous: arrow(-1), next: arrow(1) };
  }

  // Never show the previous pixels under a new label while a PNG is loading.
  /** @param {HTMLImageElement} source */
  function picture(source) {
    const image = new Image();
    image.alt = source.alt;
    image.src = source.src;
    return image;
  }

  /** @param {HTMLDivElement} gallery */
  function enhance(gallery) {
    const viewer = gallery.querySelector(".eg-viewer");
    const table = gallery.querySelector("table");
    if (!(viewer instanceof HTMLElement) || !viewer.hidden) return;
    if (!table?.tHead || !table.tBodies.length) return;
    const methods = Array.from(table.tHead.rows[0].cells, (cell) =>
      cell.textContent.trim(),
    ).slice(1);
    const datasets = Array.from(table.tBodies[0].rows, (row) => ({
      id: row.id,
      name: row.cells[0].textContent.trim(),
      description: row.querySelector("a")?.getAttribute("aria-description") || "",
      images: Array.from(row.querySelectorAll("img")),
    }));

    const toolbar = group("eg-toolbar");
    const nav = group("eg-nav");
    const dataset = picker(
      "Dataset",
      datasets.map((d) => d.name),
    );
    const count = document.createElement("span");
    count.className = "eg-count";
    const pair = button("Compare");
    const all = button("All methods");
    const mode = group("eg-mode");
    const stage = group("eg-stage");
    const announcement = group("eg-sr");
    announcement.setAttribute("role", "status");

    // Indexes are the table's column order, independent of the comparison order.
    const selected = [0, methods.length - 1];
    let showAll = false;
    const swap = button("Swap");
    swap.className = "eg-swap";
    const choices = [picker("First method", methods), picker("Second method", methods)];
    const controls = group("eg-choices");
    controls.append(choices[0], swap, choices[1]);
    const panels = methods.map(() => {
      const panel = group("eg-panel");
      const label = document.createElement("strong");
      const enlarge = button("");
      enlarge.className = "eg-plot";
      enlarge.setAttribute("aria-haspopup", "dialog");
      panel.append(label, enlarge);
      stage.append(panel);
      return { panel, label, enlarge };
    });

    function draw() {
      const item = datasets[dataset.selectedIndex];
      count.textContent = `${dataset.selectedIndex + 1}/${datasets.length}`;
      pair.setAttribute("aria-pressed", String(!showAll));
      all.setAttribute("aria-pressed", String(showAll));
      controls.hidden = showAll;
      choices.forEach((choice, slot) => {
        choice.selectedIndex = selected[slot];
      });
      panels.forEach(({ panel, label, enlarge }, slot) => {
        panel.hidden = !showAll && slot >= selected.length;
        if (panel.hidden) return;
        const method = showAll ? slot : selected[slot];
        label.textContent = methods[method];
        const image = item.images[method];
        enlarge.replaceChildren(picture(image));
        enlarge.setAttribute("aria-label", `Enlarge ${image.alt}`);
        enlarge.setAttribute("aria-description", item.description);
        enlarge.onclick = () => open(item.images, method, selected, enlarge);
      });
      const visible = showAll ? methods : selected.map((i) => methods[i]);
      announcement.textContent = `${item.name}. ${visible.join(", ")}.`;
    }

    function swapPair() {
      selected.reverse();
      draw();
    }
    swap.onclick = swapPair;
    choices.forEach((choice, slot) => {
      choice.onchange = () => {
        if (choice.selectedIndex === selected[1 - slot]) return swapPair();
        selected[slot] = choice.selectedIndex;
        draw();
      };
    });
    pair.onclick = () => {
      showAll = false;
      draw();
    };
    all.onclick = () => {
      showAll = true;
      draw();
    };

    dataset.onchange = () => {
      draw();
      history.replaceState(history.state, "", `#${datasets[dataset.selectedIndex].id}`);
    };
    const pages = arrows("dataset", (step) => {
      dataset.selectedIndex =
        (dataset.selectedIndex + step + datasets.length) % datasets.length;
      dataset.dispatchEvent(new Event("change"));
    });
    nav.append(pages.previous, dataset, pages.next, count);
    mode.append(pair, all);
    toolbar.append(nav, controls, mode);
    viewer.append(toolbar, stage, announcement);

    // A static article links to the table row. Enhance that link to show all
    // methods for the dataset, including both PCA starts.
    for (const row of table.tBodies[0].rows) {
      const anchor = document.createElement("span");
      anchor.id = row.id;
      anchor.className = "eg-target";
      row.removeAttribute("id");
      viewer.prepend(anchor);
    }
    const followLink = () => {
      const index = datasets.findIndex((item) => `#${item.id}` === location.hash);
      if (index < 0 && location.hash !== `#${viewer.id}`) return;
      showAll = index >= 0;
      if (showAll) dataset.selectedIndex = index;
      draw();
      dataset.focus({ preventScroll: true });
      viewer.scrollIntoView({ block: "start", behavior: "instant" });
    };

    const open = createDialog(gallery, methods);
    for (const item of datasets) {
      item.images.forEach((image, method) => {
        const link = image.closest("a");
        if (!link) return;
        link.setAttribute("aria-haspopup", "dialog");
        // Browsers can leave just a sliver of the next column visible on Tab.
        link.onfocus = () => {
          if (link.matches(":focus-visible")) {
            link.scrollIntoView({ block: "nearest", inline: "nearest", behavior: "instant" });
          }
        };
        link.onkeydown = (event) => {
          if (event.key === " ") {
            event.preventDefault();
            link.click();
          }
        };
        link.onclick = (event) => {
          if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
          event.preventDefault();
          open(item.images, method, selected, link);
        };
      });
    }
    draw();
    viewer.hidden = false;
    const intro = document.getElementById(`${gallery.id}-intro`);
    if (intro) intro.hidden = false;
    window.addEventListener("hashchange", followLink);
    // Revisiting a link after switching modes keeps the same hash.
    document.addEventListener("click", (event) => {
      if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
      const link = event.target instanceof Element && event.target.closest("a");
      if (link && link.href === location.href) followLink();
    });
    followLink();
  }

  /** @param {HTMLDivElement} gallery @param {string[]} methods */
  function createDialog(gallery, methods) {
    // Switching within the dialog never changes the pair or its position in the article.
    const dialog = document.createElement("dialog");
    dialog.className = "eg-dialog";
    const heading = document.createElement("strong");
    heading.id = `${gallery.id}-title`;
    heading.setAttribute("aria-live", "polite");
    dialog.setAttribute("aria-labelledby", heading.id);
    const close = button("Close");
    close.onclick = () => dialog.close();
    let large = new Image();
    const flip = button("Swap");
    flip.className = "eg-swap";
    flip.autofocus = true;
    const top = group("eg-dialog-top");
    const bottom = group("eg-dialog-bottom");
    let current = 0;
    let alternate = 0;
    /** @type {HTMLImageElement[]} */
    let images;
    /** @type {HTMLElement} */
    let trigger;

    function display() {
      const image = images[current];
      heading.textContent = image.alt;
      const next = picture(image);
      next.alt = ""; // The live heading already names the enlarged plot.
      large.replaceWith(next);
      large = next;
      flip.textContent = `Swap to ${methods[alternate]}`;
    }
    flip.onclick = () => {
      [current, alternate] = [alternate, current];
      display();
    };
    const steps = arrows("method", (step) => {
      const next = (current + step + methods.length) % methods.length;
      if (next === alternate) alternate = current;
      current = next;
      display();
    });
    top.append(heading, close);
    bottom.append(steps.previous, flip, steps.next);
    dialog.append(top, large, bottom);
    dialog.onkeydown = (event) => {
      if (event.altKey || event.ctrlKey || event.metaKey) return;
      if (event.key === "ArrowLeft") steps.previous.click();
      else if (event.key === "ArrowRight") steps.next.click();
      else return;
      event.preventDefault();
    };
    dialog.onclick = (event) => {
      if (event.target === dialog) dialog.close();
    };
    dialog.onclose = () => trigger.focus({ preventScroll: true });

    gallery.append(dialog);
    /**
     * @param {HTMLImageElement[]} row
     * @param {number} method
     * @param {number[]} pair
     * @param {HTMLElement} from
     */
    return (row, method, pair, from) => {
      trigger = from;
      dialog.setAttribute("aria-description", from.getAttribute("aria-description") || "");
      images = row;
      current = method;
      alternate = method === pair[1] ? pair[0] : pair[1];
      display();
      dialog.showModal();
    };
  }

  for (const gallery of document.querySelectorAll(".embedding-gallery")) {
    if (gallery instanceof HTMLDivElement) enhance(gallery);
  }
})();
