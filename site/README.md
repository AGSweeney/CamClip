# Site

The source of the project page at https://agsweeney.github.io/CamClip/.

`index.html` is the landing page. `assemble.sh` puts it together with the files it links to,
which stay in their own folders so there is one copy of each:

| In the site | From |
|---|---|
| `index.html` | `site/index.html` |
| `images/arc-vs-polygon.svg` | `docs/images/arc-vs-polygon.svg` |
| `clip-vs-clipper2.html` | `examples/clip_vs_clipper2/clip_vs_clipper2.html` |
| `arc-fit.html` | `examples/fit_arcs/web.html` |

To preview, from the repository root:

```
sh site/assemble.sh _site
```

and open `_site/index.html`. Every page is self-contained: no web fonts, no CDN, no tracking.

The workflow `.github/workflows/pages.yml` runs the same script and deploys the result.
