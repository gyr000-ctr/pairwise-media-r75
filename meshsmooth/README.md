# meshsmooth

## 题面（可直接粘贴）

网格平滑（拉普拉斯 + 体积保持）。约束：拉普拉斯平滑与逐顶点邻域平均 ≤1e-12；体积保持用体积补偿因子且补偿后体积变化 ≤1%；边界顶点按规则固定；迭代次数增加时表面粗糙度单调下降；1 万顶点不超过 700 ms；非法迭代数可区分报错。 工作目录为仓库内的 meshsmooth/。 验收：cd meshsmooth && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd meshsmooth && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
