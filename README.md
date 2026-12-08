# Minh Giang — Notes

Book-style notes site built with [Hugo](https://gohugo.io/) and the [Hextra](https://github.com/imfing/hextra) theme (MIT, vendored in `themes/hextra`), deployed to GitHub Pages by GitHub Actions on every push to `main`.

```bash
hugo server     # preview at http://localhost:1313/vmgiang-bioinfo.github.io/
```

- Each folder in `content/` is a section of the left sidebar; each Markdown file is a page. Order: `weight` in front matter.
- Images: `assets/images/<section>/`, inserted with the `figure` shortcode.
- Math: `$...$` inline, `$$...$$` display; rendered at build time.

See `content/how-to-write.md` for details.
