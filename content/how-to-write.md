---
title: "How to write on this site"
weight: 101
aliases:
  - /posts/chao-mung/
math: true
---

The site is built with [Hugo](https://gohugo.io/) and the [Hextra](https://github.com/imfing/hextra) theme, and published to GitHub Pages by GitHub Actions on every push to `main`.

## Where pages live

Each folder under `content/` is a section in the left sidebar; each Markdown file in it is a page.

```text
content/
├── _index.md                 # home page
├── sc-spatial/               # one section of the sidebar
│   ├── _index.md             # section overview (title, order, intro)
│   ├── 01-foundations.md     # one page per chapter
│   └── ...
├── about.md
└── how-to-write.md
```

The order in the sidebar follows the `weight` in each page's front matter; `linkTitle` sets the shorter name shown in the sidebar.

```yaml
---
title: "4. Visium and Visium HD"
linkTitle: "4. Visium and Visium HD"
weight: 4
math: true
---
```

To start a new section (for example GWAS), create `content/gwas/_index.md` with a `title` and `weight`, then add pages next to it.

## Preview locally

```bash
hugo server        # then open http://localhost:1313/vmgiang-bioinfo.github.io/
```

## Math

Inline: $E[x_{ig}] = \mu$. Display:

$$
\operatorname{Var}(x) = \mu + \frac{\mu^2}{\theta}
$$

Formulas are rendered to HTML when the site is built, so a typo in LaTeX stops the build with an error message pointing at the page.

## Figures and callouts

Put images in `assets/images/<section>/` and insert them with the figure shortcode:

```text
{{</* figure src="images/sc-spatial/visium.jpg" caption="**Figure 12.** Visium." */>}}
```

Callouts use GitHub alert syntax:

```markdown
> [!NOTE] Worked example: size factors
>
> Two cells have 2,000 and 8,000 total UMIs ...
```

`[!NOTE]`, `[!TIP]`, `[!WARNING]`, `[!IMPORTANT]` and `[!CAUTION]` are available.
