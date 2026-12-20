# Optimal_interpolation

<!-- local-audit:2026-12-20:start -->

## 仓库说明与审计记录

### 用途

Fortran 最优插值模块，包含主实现、对照实现及示例程序。

### 主要入口

- `optimal_interpolation.F90`、`example_optiminterp.F90`、`oi_test.f90`。
- Fortran 与 LAPACK；小型示例和依赖外部二进制数据的测试驱动应分开。

### 已核对的范围

- 基准提交：`c30e6d571b33`。Fortran 2008 解析尝试 5 个文件。 另有 1 个 Fortran 文件含预处理或 include，未做单文件解析。
- 执行的是只读静态检查，不是集成测试；未执行此仓库的脚本、联网下载或科研计算。

### 发现与限制

**已确认**
- `optimal_interpolation.F90:287`：DSYEV 的 INFO 在求伪逆时未检查就使用特征值；工作区查询处也未检查 INFO。

### 建议的下一步

优先用 `example_optiminterp.F90` 对照期望值，再测试重复点、空邻域和不可分解矩阵。

<!-- local-audit:2026-12-20:end -->
