# 相同填充下的两种热迹 {#guide-thermal-1}

在两个 k 点上，能量为 $\epsilon$ 的平带为每种自旋提供两个轨道。若**整个超胞**内固定上下自旋各一个电子，配分函数为 $Z_{1,1}=4e^{-2\beta\epsilon}$。将 $-\log Z_{1,1}/\beta$ 除以原胞数 2，得到 $F_{\rm cell}=\epsilon-\log(2)/\beta$。

若允许交换粒子，固定**每个原胞**平均一个电子，则在 $\mu=\epsilon$ 时，四个自旋轨道的平均占据数都是二分之一，故 $\Xi=2^4$。勒让德变换给出 $F_{\rm cell}=\mu-\log(\Xi)/(2\beta)=\epsilon-2\log(2)/\beta$。

<<< ../../../../../shared/periodic/thermal.jl

有限温 HF 返回的 `reference.energy` 是内能 $U$，`free_energy` 是 $U-S/\beta$。该接口允许空带和满带。按平均电子数计算辅助场热迹时，填充数需严格落在两端之间。

## 引入相互作用 {#guide-thermal-2}

| `sampling` | 计算方式 | 收敛检查 |
| --- | --- | --- |
| `:direct` | 在每个时间片上采样辅助场 | 固定 β，将 `P` 加倍，并更换独立种子复算 |
| `:marginal` | 在行列式空间处理强模式，至多采样 `sampled_modes` 个弱模式 | 在小扇区中与积分掉全部模式的结果比较 |
| `:spa_marginal` | 对静态坐标求积，保留动态涨落 | 分别改变 `n_quad`、`static_modes` 和 `P` |

若有 $r$ 个静态坐标，张量积求积的节点数是 `n_quad` 的 $r$ 次方。行列式路线最多支持整个网格合计 12 个空间轨道。超过 6 个轨道时，程序在动量守恒条件允许时分块。维数超过 256 的块采用 24 个随机迹探针与 20 步 Lanczos 迭代，单块维数上限为 20,000。

## 读取误差与诊断量 {#guide-thermal-3}

`free_energy_se` 衡量每胞采样误差。时间离散、求积和 Krylov 截断误差需分别检查。`observations` 记录进入统计的列数，也涵盖无剩余场时采用 24 个探针的情形。应同时看 `average_phase`、`magnitude_ess` 和 `nonpositive_sectors`。相位抵消严重时，即使路径很多，估计仍可能不可靠。配分函数估计非正或粒子数鞍点不唯一时可能返回 `NaN`，比较多次计算时应保留这些失败记录。
