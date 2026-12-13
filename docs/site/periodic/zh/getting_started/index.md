# Γ 点上的两个轨道 {#getting_started-1}

大小为 $(1,1,1)$ 的网格只有 Γ 点。Opath.jl 哈密顿量中的每个实对称通道占据同一动量转移块的一个切片。相互作用的两个权重为 $1.3$ 和 $-0.7$，若再用这些权重缩放因子，就会重复计权。

## 准备环境 {#getting_started-2}

将独立版 Opath.jl 0.1 和 OpathPeriodic.jl 放在同一父目录下。使用 Julia 1.10 或更新版本，在周期包目录运行以下命令。

```sh
julia --project=. scripts/setup.jl ../Opath.jl
julia --project=. examples/gamma.jl
```

## 分别核对能量和自由能 {#getting_started-3}

<<< ../../../../shared/periodic/gamma.jl

一条占据带容纳两个电子。两种 HF 求解器都得到 −1.758968599741 Ha，已计入 0.15 Ha 的常数项。在 $\beta=3$ Ha$^{-1}$ 时，固定上下自旋各一个电子，扇区含四个行列式。把全部辅助场纳入这个小扇区的确定性计算，得到自由能 −1.767907741268 Ha，与有限温 FCI 一致。

Γ 点转换保留给定的有限体系哈密顿量。要引入色散和胞间动量转移，需另行[构造网格](../guide/mesh/)。
