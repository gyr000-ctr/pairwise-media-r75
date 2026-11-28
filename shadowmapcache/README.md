# shadowmapcache

## 题面（可直接粘贴）

阴影贴图缓存（脏区重渲染）。约束：脏区并集必须覆盖所有变化光源影响区域（漏渲染为 0，可测）；缓存命中时不得重复渲染（渲染次数可测且单调）；脏区合并后面积不超过逐光源面积和的 1.2 倍；清空后全量重渲染；1 万次更新不超过 500 ms；非法脏区可区分报错。 工作目录为仓库内的 shadowmapcache/。 验收：cd shadowmapcache && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd shadowmapcache && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
