# curvereparam

## 题面（可直接粘贴）

曲线弧长重参数化。约束：重参数化后弧长参数与实际弧长一致（≤1e-6）；参数映射单调且为双射（≤1e-12）；曲线端点参数为 0/1；数值积分步数可配且误差随步数下降（单调）；1 万次求值不超过 400 ms；非法曲线可区分报错。 工作目录为仓库内的 curvereparam/。 验收：cd curvereparam && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd curvereparam && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
