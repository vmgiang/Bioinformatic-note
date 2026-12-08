---
title: "Bài đầu tiên: cách viết và đăng bài trên blog này"
date: 2026-12-08
tags: ["ghi chú"]
summary: "Cách thêm bài mới, chèn công thức, code và hình."
---

Mỗi bài là một file Markdown trong thư mục `content/posts/`. Đẩy lên nhánh `main`, GitHub Actions sẽ tự build và đăng.

## Tạo bài mới

```bash
hugo new posts/ten-bai-viet.md
hugo server -D   # xem thử tại http://localhost:1313
```

Đặt `draft: false` khi bài sẵn sàng đăng. Bài có `draft: true` chỉ hiện khi chạy `hugo server -D`.

## Công thức

Inline: $E[x_{ig}] = \mu$. Dạng khối (negative binomial):

$$
\mathrm{Var}(x) = \mu + \frac{\mu^2}{\theta}
$$

## Code

```python
import numpy as np

counts = np.random.poisson(lam=5, size=1000)
print(counts.mean(), counts.var())
```

## Hình

Đặt file ảnh vào `static/images/` rồi chèn bằng `![mô tả](/images/ten-anh.png)`.
