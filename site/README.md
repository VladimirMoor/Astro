# Site

Static site with the findings, Russian and English. No build step is needed to serve it.

- `index.html`, `css/`, `js/` — the page; `js/content.js` holds all texts in both languages.
- `data/charts.json` and `img/` are generated from the research results by `build.py`
  (run it from the repo root with a Python that has PyYAML: `python site/build.py`).
- Preview locally: `python3 -m http.server -d site 8000`.
- Vercel: import the repo, Root Directory `site`, Framework Preset "Other", no build command.
