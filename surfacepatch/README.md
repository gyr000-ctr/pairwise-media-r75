# surfacepatch

## 题面（可直接粘贴）

曲面片（有理 Bezier 求值 + 曲率）。约束：曲面片通过四个角点（≤1e-9）；必须支持 NURBS 权重（有理曲面），权重全 1 时与 Bezier 结果一致（≤1e-12）；法线由偏导叉积给出并与有限差分 ≤1e-6，退化点（偏导平行）用极限曲面法线而不报错；Gauss 曲率与平均曲率与解析式 ≤1e-6；边界曲线与四条边界一致（≤1e-9）；参数域外钳制；1 万次求值不超过 600 ms；非法控制网与非法权重可区分报错。 工作目录为仓库内的 surfacepatch/。 验收：cd surfacepatch && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd surfacepatch && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
