# texstress

## 题面（可直接粘贴）

纹理压力测试（mip 级联缓存 + 带宽模型）。约束：必须模拟 mip 级联的 LRU 缓存并统计缺失率，与解析命中率模型的差 ≤2%；带宽估算含各向异性放大因子，与解析式 ≤1e-9；必须给出每 mip 级的命中分布直方图且和为 1（≤1e-6）；缓存命中率随重复率单调不减；统计为确定性；1 万次采样不超过 500 ms；非法采样数可区分报错。 工作目录为仓库内的 texstress/。 验收：cd texstress && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd texstress && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
